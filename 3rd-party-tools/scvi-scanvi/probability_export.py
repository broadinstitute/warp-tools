"""Every SCANVI probability of a sample's cells, as Parquet.

The annotated h5ads keep each level's call and, optionally, its maximum probability; neither
shows which other labels the model supported. label_transfer() can also write the full
probability vector each level's model gives the sample's cells: every cell that preprocessing
kept, or only those of a cohort. The export does not change the fit, the calls or the h5ads.

Cohort (optional): a TSV with the columns input_id, modality ('gex' or 'atac') and cell_id, the
cell's obs_names value in that sample's input h5ad of that modality. validate_inputs.py rejects,
before any sample runs, an empty cohort, a repeated row, an unknown sample or modality, and a
cell_id that is not in its input file.

Output: one row per (input_id, modality, cell_id, level). `probabilities` lists a
(label_id, probability) pair for every label that level's model scores, in the model's order and
at its precision (float32), without truncation, so a file of every cell holds cells x labels
values per level. Levels are separate models, so the vectors of two levels are not a joint
distribution. A cohort cell that preprocessing removed (not a STARsolo cell call, under 3 counts,
or no GEX/ATAC partner) has no rows; it is listed under its sample's `unscored` in the file
metadata. The metadata key `scanvi_probabilities` holds JSON: the format, the cohort's file name
(null for every cell) and one record per sample (the h5ad's uns provenance plus the model
archive's sha256, each level's mode, the run settings and the cell accounting).

  python3 probability_export.py combine [--cohort cohort.tsv] --out annotation_probabilities.parquet \\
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
CHUNK_VALUES = 1 << 24   # probabilities per written table: bounds memory at any number of labels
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


def all_cells(input_id, gex, atac_activity=None, atac_path=None):
    """Every cell preprocessing kept, as sample_cohort() rows. ATAC cells get back their input
    file's names, which preprocess_query() replaced with their obs['gex_barcodes']."""
    gex_names = gex.obs_names.astype(str).to_numpy()
    cells = [pd.DataFrame({"modality": "gex", "cell_id": gex_names, "obs_name": gex_names})]
    if atac_activity is not None:
        names = atac_activity.obs_names.astype(str)
        obs = read_obs(atac_path)
        input_names = names
        if "gex_barcodes" in obs:
            input_names = pd.Series(obs.index.astype(str), index=obs["gex_barcodes"].astype(str)).reindex(names)
        cells.append(pd.DataFrame({"modality": "atac", "cell_id": input_names.to_numpy(),
                                   "obs_name": names.to_numpy()}))
    return pd.concat(cells, ignore_index=True).assign(input_id=input_id)


def level_tables(input_id, level, cells, vectors, chunk_values=CHUNK_VALUES):
    """One level's rows, as tables of about chunk_values probabilities each. vectors: the model's
    probabilities, one row per scored cell, one column per label it scores. cells: the
    sample_cohort() or all_cells() rows, indexed by the same names as vectors' rows."""
    values = vectors.to_numpy()
    if values.dtype != np.float32:   # the schema keeps the model's precision; never round silently
        raise TypeError(f"level '{level}' probabilities are {values.dtype}, not float32")
    n, k = values.shape
    labels = pa.array(vectors.columns.astype(str).to_numpy(), pa.string())
    rows = cells.loc[vectors.index]
    step = max(1, chunk_values // k)
    for start in range(0, n, step):
        m = min(step, n - start)
        pairs = pa.StructArray.from_arrays(
            [labels.take(np.tile(np.arange(k, dtype=np.int32), m)), pa.array(values[start:start + m].ravel())],
            fields=list(SCHEMA.field("probabilities").type.value_type))
        yield pa.Table.from_arrays([
            pa.array([input_id] * m, pa.string()), pa.array(rows["modality"].iloc[start:start + m], pa.string()),
            pa.array(rows["cell_id"].iloc[start:start + m], pa.string()), pa.array([level] * m, pa.string()),
            pa.ListArray.from_arrays(pa.array(np.arange(0, m * k + 1, k), pa.int32()), pairs)], schema=SCHEMA)


def _writer(path, cohort, records):
    metadata = {METADATA_KEY: json.dumps({"format": FORMAT, "cohort": cohort, "samples": records})}
    return pq.ParquetWriter(path, SCHEMA.with_metadata(metadata))


def write_sample(path, tables, record):
    """Write one sample's tables (level_tables() of each level), with its record in the metadata."""
    with _writer(path, None, [record]) as writer:
        for table in tables:
            writer.write_table(table)


def sample_problems(path, record, cohort=None):
    """What is wrong with one sample's file: a level whose cells differ from the others' (or,
    with the cohort, from the sample's cohort cells that preprocessing kept), or a repeated row."""
    keys = pq.read_table(path, columns=["modality", "cell_id", "level"]).to_pandas()
    input_id = record["scanvi_input_id"]
    problems = []
    if cohort is None:
        cells = set(zip(keys["modality"], keys["cell_id"]))   # each cell must be in every level
        if len(cells) != record["requested"]:
            problems.append(f"{input_id}: {len(cells)} cells have rows, of {record['requested']} labelled")
    else:
        unscored = set(map(tuple, record["unscored"]))
        rows = cohort[cohort["input_id"] == input_id]
        cells = set(zip(rows["modality"], rows["cell_id"])) - unscored
    extra = sorted(set(keys["level"]) - set(record["scanvi_levels"]))
    if extra:
        problems.append(f"{input_id}: rows of level(s) {extra} it was not labelled at")
    for level in record["scanvi_levels"]:
        at = keys[keys["level"] == level]
        got = set(zip(at["modality"], at["cell_id"]))
        if len(at) != len(got):
            problems.append(f"{input_id}, level '{level}': {len(at) - len(got)} repeated cell(s)")
        if got != cells:
            problems.append(f"{input_id}, level '{level}': {len(cells - got)} cell(s) missing, e.g. "
                            f"{sorted(cells - got)[:3]}; {len(got - cells)} unexpected, e.g. {sorted(got - cells)[:3]}")
    return problems


def combine(fragments, out, cohort_path=None):
    """Join the samples' files (write_sample()) into out, one after another, after checking each
    with sample_problems() and, with a cohort, that every cohort sample has a file."""
    records = [json.loads(pq.read_schema(f).metadata[METADATA_KEY])["samples"][0] for f in fragments]
    cohort = read_cohort(cohort_path) if cohort_path else None
    problems = []
    if cohort is not None:
        missing = sorted(set(cohort["input_id"]) - {r["scanvi_input_id"] for r in records})
        problems += [f"no output for cohort sample(s) {missing}"] if missing else []
    for f, record in zip(fragments, records):
        problems += sample_problems(f, record, cohort)
    if problems:
        raise SystemExit("ERROR: the annotation probabilities are incomplete: " + "; ".join(problems))
    rows = 0
    with _writer(out, os.path.basename(cohort_path) if cohort_path else None, records) as writer:
        for f in fragments:
            for batch in pq.ParquetFile(f).iter_batches():
                writer.write_table(pa.Table.from_batches([batch], schema=SCHEMA))
                rows += batch.num_rows
    scope = f"cohort {os.path.basename(cohort_path)}" if cohort_path else "every cell"
    print(f"Wrote {rows} rows ({scope}, {len(records)} sample(s)) to {out}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    c = sub.add_parser("combine", help="Join the samples' files into one, after checking each.")
    c.add_argument("--cohort", default=None, help="The cohort TSV the samples were exported with, if any.")
    c.add_argument("--out", required=True, help="Parquet file to write.")
    c.add_argument("fragments", nargs="+", help="Each sample's Parquet file, in sample order.")
    a = p.parse_args()
    combine(a.fragments, a.out, a.cohort)
    sys.exit(0)
