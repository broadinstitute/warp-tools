"""Every SCANVI probability for a chosen cohort of cells, as Parquet.

The annotated h5ads keep each level's call and, optionally, its maximum probability; neither
shows which other labels the model supported. Given a cohort, label_transfer() also writes the
full probability vector each level's model gives those cells. The cohort picks which rows are
written; it does not change the fit, the calls or the h5ads.

Cohort: a TSV with the columns input_id, modality ('gex' or 'atac') and cell_id, the cell's
obs_names value in that sample's input h5ad of that modality. validate_inputs.py rejects, before
any sample runs, an empty cohort, a repeated row, an unknown sample or modality, and a cell_id
that is not in its input file. An export always needs a cohort: none never means every cell.

Output: one row per (input_id, modality, cell_id, level). `probabilities` lists a
(label_id, probability) pair for every label that level's model scores, in the model's order and
at its precision (float32), without truncation. Levels are separate models, so the vectors of
two levels are not a joint distribution. A cohort cell that preprocessing removed (not a STARsolo
cell call, under 3 counts, or no GEX/ATAC partner) has no rows; it is listed under its sample's
`unscored` in the file metadata. The metadata key `scanvi_probabilities` holds JSON: the format
and one record per sample (the h5ad's uns provenance plus the model archive's sha256, each level's
mode, the run settings and the cohort accounting).

  python3 probability_export.py combine --cohort cohort.tsv --out annotation_probabilities.parquet \\
      sample_1.parquet sample_2.parquet ...
"""
import argparse
import json
import os
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

FORMAT = "warp-scanvi-probabilities/1"
METADATA_KEY = b"scanvi_probabilities"
COHORT_COLUMNS = ["input_id", "modality", "cell_id"]
SCHEMA = pa.schema([
    ("input_id", pa.string()), ("modality", pa.string()), ("cell_id", pa.string()), ("level", pa.string()),
    ("probabilities", pa.list_(pa.struct([("label_id", pa.string()), ("probability", pa.float32())]))),
])


def read_cohort(path):
    """The cohort's three columns, as strings."""
    cohort = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [c for c in COHORT_COLUMNS if c not in cohort.columns]
    if missing:
        raise ValueError(f"the probability export cohort {os.path.basename(path)} has no column(s) "
                         f"{missing}; its header must name {COHORT_COLUMNS}")
    return cohort[COHORT_COLUMNS]


def read_obs(path):
    """An h5ad's obs, without reading its matrix."""
    with h5py.File(path, "r") as f:
        return ad.io.read_elem(f["obs"])


def cohort_problems(path, input_ids, gex_paths, atac_paths):
    """Every reason the cohort cannot be exported for these inputs (empty when it can)."""
    try:
        cohort = read_cohort(path)
    except (OSError, ValueError) as e:
        return [f"cannot read the probability export cohort: {e}"]
    problems = []
    if cohort.empty:
        problems.append("the probability export cohort has no cells")
    repeated = cohort[cohort.duplicated()]
    if len(repeated):
        problems.append(f"the probability export cohort repeats {len(repeated)} row(s), "
                        f"e.g. {tuple(repeated.iloc[0])}")
    files = {"gex": dict(zip(input_ids, gex_paths)), "atac": dict(zip(input_ids, atac_paths))}
    for (input_id, modality), rows in cohort.groupby(["input_id", "modality"], sort=False):
        if modality not in files:
            problems.append(f"the probability export cohort has modality '{modality}'; use 'gex' or 'atac'")
        elif input_id not in files[modality]:
            problems.append(f"the probability export cohort names {modality} cells of '{input_id}', "
                            f"which is not an input id" + (" with an ATAC file" if modality == "atac" else ""))
        else:
            path = files[modality][input_id]
            unmatched = rows["cell_id"][~rows["cell_id"].isin(read_obs(path).index)]
            if len(unmatched):
                problems.append(f"{input_id}: {len(unmatched)} probability export cohort {modality} "
                                f"cell_id(s) are not obs_names of {os.path.basename(path)}, "
                                f"e.g. {list(unmatched[:3])}")
    return problems


def sample_cohort(path, input_id, atac_path=None):
    """This sample's cohort rows, plus obs_name: each cell's name in the preprocessed matrices.
    preprocess_query() names ATAC cells by their obs['gex_barcodes'] when the input has it."""
    cohort = read_cohort(path)
    cohort = cohort[cohort["input_id"] == input_id].copy()
    cohort["obs_name"] = cohort["cell_id"]
    atac = cohort["modality"] == "atac"
    if atac.any():
        obs = read_obs(atac_path)
        if "gex_barcodes" in obs:
            barcodes = obs["gex_barcodes"].astype(str)
            cohort.loc[atac, "obs_name"] = barcodes.reindex(cohort.loc[atac, "cell_id"]).to_numpy()
    return cohort


def level_table(input_id, level, cells, vectors):
    """One level's rows. vectors: the model's probabilities, one row per scored cell, one column
    per label it scores. cells: the cohort rows, indexed by the same names as vectors' rows."""
    values = vectors.to_numpy()
    if values.dtype != np.float32:   # the schema keeps the model's precision; never round silently
        raise TypeError(f"level '{level}' probabilities are {values.dtype}, not float32")
    n, k = values.shape
    pairs = pa.StructArray.from_arrays(
        [pa.array(np.tile(vectors.columns.astype(str).to_numpy(), n), pa.string()), pa.array(values.ravel())],
        fields=list(SCHEMA.field("probabilities").type.value_type))
    rows = cells.loc[vectors.index]
    return pa.Table.from_arrays([
        pa.array([input_id] * n, pa.string()), pa.array(rows["modality"], pa.string()),
        pa.array(rows["cell_id"], pa.string()), pa.array([level] * n, pa.string()),
        pa.ListArray.from_arrays(pa.array(np.arange(0, n * k + 1, k), pa.int32()), pairs)], schema=SCHEMA)


def _write(table, records, path):
    metadata = {METADATA_KEY: json.dumps({"format": FORMAT, "samples": records})}
    pq.write_table(table.replace_schema_metadata(metadata), path)


def write_sample(path, tables, record):
    """Write one sample's level tables, with its record in the metadata."""
    _write(pa.concat_tables(tables) if tables else SCHEMA.empty_table(), [record], path)


def combine(fragments, cohort_path, out):
    """Concatenate the samples' files into out, after checking that every level of every sample
    has exactly its scored cohort cells, once each."""
    tables = [pq.read_table(f) for f in fragments]
    records = [r for t in tables for r in json.loads(t.schema.metadata[METADATA_KEY])["samples"]]
    table = pa.concat_tables([t.replace_schema_metadata(None) for t in tables])
    levels = {r["scanvi_input_id"]: r["scanvi_levels"] for r in records}
    unscored = {(r["scanvi_input_id"], m, c) for r in records for m, c in r["unscored"]}
    cohort = read_cohort(cohort_path)
    missing = sorted(set(cohort["input_id"]) - set(levels))
    expected = {(*cell, level) for cell in map(tuple, cohort.to_numpy())
                if cell not in unscored for level in levels.get(cell[0], [])}
    got = list(zip(*(table.column(c).to_pylist() for c in COHORT_COLUMNS + ["level"])))
    problems = [f"no output for sample(s) {missing}"] if missing else []
    if len(got) != len(set(got)):
        problems.append(f"{len(got) - len(set(got))} repeated (input_id, modality, cell_id, level) row(s)")
    if set(got) != expected:
        problems.append(f"{len(expected - set(got))} expected row(s) missing, e.g. {sorted(expected - set(got))[:3]}; "
                        f"{len(set(got) - expected)} unexpected, e.g. {sorted(set(got) - expected)[:3]}")
    if problems:
        raise SystemExit("ERROR: the annotation probabilities do not match the cohort: " + "; ".join(problems))
    _write(table, records, out)
    print(f"Wrote {table.num_rows} rows ({len(cohort) - len(unscored)} of {len(cohort)} cohort cells "
          f"scored, {len(records)} sample(s)) to {out}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    c = sub.add_parser("combine", help="Combine the samples' files into one, checked against the cohort.")
    c.add_argument("--cohort", required=True, help="The cohort TSV the samples were exported with.")
    c.add_argument("--out", required=True, help="Parquet file to write.")
    c.add_argument("fragments", nargs="+", help="Each sample's Parquet file, in sample order.")
    a = p.parse_args()
    combine(a.fragments, a.cohort, a.out)
    sys.exit(0)
