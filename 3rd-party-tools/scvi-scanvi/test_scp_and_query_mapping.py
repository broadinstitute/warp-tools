"""CI check: SCP-ready outputs, run provenance, query mapping at two levels, and the input check.

Builds a small synthetic reference with two label levels and an Optimus-like sample on CPU, trains
a reference-only model archive the way warp-scanvi-training does (make_reference_only_model.py),
labels the sample with scanvi_sample.py, and checks the outputs. Then the same with a model whose
genes are Ensembl IDs, matched through the sample's ensembl_ids column. Each run also exports full
probabilities (probability_export.py): of a cohort's cells for the first run and a run that
trains, of every cell for the Ensembl-ID run; the combined files are checked against the h5ads'
calls and maxima. Then checks that validate_inputs.py rejects a missing file, a duplicate id, two
inputs with the same file name and a bad cohort.
CI runs it inside the built image before pushing.

    python3 test_scp_and_query_mapping.py
"""
import hashlib
import json
import os
import subprocess
import sys
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scanpy.neighbors._common import _ind_dist_shortcut
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp

from make_reference_only_model import restore_raw_counts, train_reference_only_model
from probability_export import cohort_problems, level_tables, sample_cohort
from scp_output import make_scp_ready

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(0)
genes = [f"g{j}" for j in range(500)]
profiles = rng.gamma(1.0, 1.0, (3, len(genes)))
failures = []


def synthetic_counts(n):
    types = rng.integers(3, size=n)
    return types, sp.csr_matrix(rng.poisson(profiles[types] * 3).astype(np.float32))


def check(ok, what):
    print(("ok    " if ok else "FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    types, X = synthetic_counts(400)
    ref = ad.AnnData(X, var=pd.DataFrame(index=genes), obs=pd.DataFrame(
        {"donor_id": rng.choice(["d1", "d2"], 400), "class": [f"class{min(t, 1)}" for t in types],
         "subclass": [f"type{t}" for t in types]},
        index=[f"r{i}" for i in range(400)]))
    train_reference_only_model(ref, "donor_id", ["class", "subclass"], epochs=2, seed=0,
                               out_tar="ref_only.tar.gz", reference="synthetic_reference-0123abcd")

    _, X = synthetic_counts(300)
    X.data[X.indptr[299]:] = 0   # BC299, the last row, has no counts: preprocessing removes it
    X.eliminate_zeros()
    ensembl = [f"ENSMUSG{j:011d}" for j in range(len(genes))]
    ad.AnnData(X, var=pd.DataFrame({"ensembl_ids": ensembl}, index=genes), obs=pd.DataFrame(
        {"star_IsCell": True}, index=[f"BC{i}" for i in range(300)])).write_h5ad("sample.h5ad")
    # Cells whose full probabilities to export from runs s1 and s3 below; s2 exports every cell.
    pd.DataFrame([("s1", "gex", c) for c in ("BC0", "BC7", "BC42", "BC299")] + [("s3", "gex", "BC5")],
                 columns=["input_id", "modality", "cell_id"]).to_csv("cohort.tsv", sep="\t", index=False)
    subprocess.run([sys.executable, os.path.join(HERE, "scanvi_sample.py"), "--input-id", "s1",
                    "--gex", os.path.abspath("sample.h5ad"), "--gex-out", "sample_annotated.h5ad",
                    "--scanvi-model", "ref_only.tar.gz", "--query-max-epochs", "2", "--seed", "0",
                    "--output-max-probability", "--probability-cohort", "cohort.tsv",
                    "--probabilities-out", "s1.parquet"], check=True)

    gex = ad.read_h5ad("sample_annotated.h5ad")
    x = gex.X[:50].toarray()
    raw = gex.raw.X[:50].toarray() if gex.raw is not None else None
    check(raw is not None and np.allclose(raw, np.round(raw)), ".raw holds integer counts")
    check(not np.allclose(x, np.round(x)), ".X is normalized, not counts")
    check("counts" not in gex.layers, "no duplicate counts layer")
    cpm = raw / raw.sum(axis=1, keepdims=True) * 1e6
    check(np.allclose(x, np.log2(1 + cpm), atol=1e-4), ".X is log2(CPM + 1)")
    check(gex.uns.get("log1p", {}).get("base") == 2, "uns records log base 2")
    check(list(gex.uns.get("scanvi_levels", [])) == ["class", "subclass"], "uns lists the levels in order")
    for level in ("class", "subclass"):
        check(gex.obsm[f"X_umap_{level}"].shape == (gex.n_obs, 2), f"X_umap_{level} has 2 columns, one row per cell")
        check(gex.obsm[f"X_scVI_{level}"].shape == (gex.n_obs, 30), f"X_scVI_{level} is the 30-dimensional latent")
        check(gex.obs[f"{level}_max_probability"].between(0, 1).all(), f"{level}_max_probability is a probability")
    check(np.array_equal(gex.obsm["X_umap"], gex.obsm["X_umap_class"]), "X_umap is the first level's layout")
    check(set(gex.obs["class"].astype(str)) <= {"class0", "class1"}, "class labels come from the class model")
    check(set(gex.obs["subclass"].astype(str)) <= {"type0", "type1", "type2"},
          "subclass labels come from the subclass model")
    check("final_annotation" not in gex.obs, "no placeholder label column")
    check(gex.uns.get("scanvi_input_id") == "s1", "uns records the input id")
    check(gex.uns.get("scanvi_input_file") == "sample.h5ad", "uns records the input file name")
    check(gex.uns.get("scanvi_model") == "synthetic_reference-0123abcd", "uns names the model by its reference")

    # A model trained on Ensembl IDs: the sample's symbols are looked up in its ensembl_ids column.
    ref_ensembl = ad.AnnData(ref.X, obs=ref.obs, var=pd.DataFrame(index=ensembl))
    train_reference_only_model(ref_ensembl, "donor_id", ["subclass"], epochs=2, seed=0,
                               out_tar="ref_ensembl.tar.gz", reference="synthetic_ensembl-0123abcd")
    os.makedirs("ensembl", exist_ok=True)
    run = subprocess.run([sys.executable, os.path.join(HERE, "scanvi_sample.py"), "--input-id", "s2",
                          "--gex", os.path.abspath("sample.h5ad"), "--gex-out", "ensembl/sample_annotated.h5ad",
                          "--scanvi-model", "ref_ensembl.tar.gz", "--query-max-epochs", "2", "--seed", "0",
                          "--probabilities-out", "s2.parquet"],
                         check=True, capture_output=True, text=True)
    check("500 of the model's 500 genes" in run.stdout, "an Ensembl-ID model finds every gene of the sample")
    mapped = ad.read_h5ad("ensembl/sample_annotated.h5ad")
    check(list(mapped.var_names[:2]) == ["g0", "g1"], "the annotated output keeps the sample's gene names")
    check(set(mapped.obs["subclass"].astype(str)) <= {"type0", "type1", "type2"}, "the Ensembl-ID model labels the sample")

    # A run that trains on the reference plus the sample (the form PreprocessReference writes).
    trained_ref = ref.copy()
    trained_ref.obs["batch"] = trained_ref.obs["donor_id"]
    trained_ref.uns.update(scanvi_levels=["subclass"], scanvi_reference="synthetic_reference-0123abcd")
    trained_ref.write_h5ad("preprocessed_ref.h5ad")
    os.makedirs("trained", exist_ok=True)
    subprocess.run([sys.executable, os.path.join(HERE, "scanvi_sample.py"), "--input-id", "s3",
                    "--gex", os.path.abspath("sample.h5ad"), "--gex-out", "trained/sample_annotated.h5ad",
                    "--ref", "preprocessed_ref.h5ad", "--max-epochs", "2", "--seed", "0",
                    "--probability-cohort", "cohort.tsv", "--probabilities-out", "s3.parquet"], check=True)
    trained = ad.read_h5ad("trained/sample_annotated.h5ad")

    # The full probabilities: combined, then checked against each run's h5ad.
    combine = [sys.executable, os.path.join(HERE, "probability_export.py"), "combine", "--cohort", "cohort.tsv",
               "--out", "annotation_probabilities.parquet", "s1.parquet", "s3.parquet"]
    subprocess.run(combine, check=True)
    table = pq.read_table("annotation_probabilities.parquet")
    metadata = json.loads(table.schema.metadata[b"scanvi_probabilities"])
    records = {r["scanvi_input_id"]: r for r in metadata["samples"]}
    rows = table.to_pylist()
    check(sorted((r["input_id"], r["cell_id"], r["level"]) for r in rows)
          == sorted([("s1", c, lv) for c in ("BC0", "BC7", "BC42") for lv in ("class", "subclass")]
                    + [("s3", "BC5", "subclass")]) and metadata["cohort"] == "cohort.tsv",
          "the cohort export has one row per scored cohort cell and level, and none for a removed cell")
    subprocess.run([*combine[:3], "--out", "every_cell.parquet", "s2.parquet"], check=True)
    every = pq.read_table("every_cell.parquet")
    metadata = json.loads(every.schema.metadata[b"scanvi_probabilities"])
    cells = every.column("cell_id").to_pylist()
    top = [max(v, key=lambda p: p["probability"])["label_id"] for v in every.column("probabilities").to_pylist()]
    check(sorted(cells) == sorted(mapped.obs_names) and top == list(mapped.obs.loc[cells, "subclass"])
          and metadata["cohort"] is None and metadata["samples"][0]["unscored"] == [],
          "without a cohort, every cell preprocessing kept has a row, whose top label is its call")
    check(str(table.schema.field("probabilities").type.value_type.field("probability").type) == "float"
          and all(abs(sum(p["probability"] for p in r["probabilities"]) - 1) < 1e-5 for r in rows),
          "each row is a float32 probability vector summing to 1")
    vocabulary = {"class": {"class0", "class1"}, "subclass": {"type0", "type1", "type2"}}
    check(all({p["label_id"] for p in r["probabilities"]} == vocabulary[r["level"]] for r in rows),
          "each row lists every label its level's model scores")
    h5ads = {"s1": gex, "s3": trained}
    winners = [(r, max(r["probabilities"], key=lambda p: p["probability"])) for r in rows]
    check(all(h5ads[r["input_id"]].obs.loc[r["cell_id"], r["level"]] == w["label_id"] for r, w in winners),
          "each vector's top label is the h5ad's call (supplied model and training)")
    check(all(gex.obs.loc[r["cell_id"], f"{r['level']}_max_probability"] == w["probability"]
              for r, w in winners if r["input_id"] == "s1"), "each vector's maximum is the h5ad's max probability")
    with open("ref_only.tar.gz", "rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    check(records["s1"]["unscored"] == [["gex", "BC299"]] and records["s1"]["requested"] == 4,
          "the metadata lists the cohort cell preprocessing removed")
    check(records["s1"]["scanvi_model_sha256"] == digest and records["s3"]["scanvi_model_sha256"] is None,
          "the metadata records the supplied model archive's sha256")
    check(records["s1"]["scanvi_modes"] == {"class": "scArches", "subclass": "scArches"}
          and records["s3"]["scanvi_modes"] == {"subclass": "reference_plus_query"},
          "the metadata records how each level's model was fitted")
    pd.DataFrame([("s1", "gex", "BC3")], columns=["input_id", "modality", "cell_id"]).to_csv(
        "bigger_cohort.tsv", sep="\t", index=False)
    with open("bigger_cohort.tsv", "a") as f:
        f.write(open("cohort.tsv").read().split("\n", 1)[1])
    result = subprocess.run([*combine[:4], "bigger_cohort.tsv", *combine[5:]], capture_output=True, text=True)
    check(result.returncode == 1 and "missing" in result.stderr, "combining fails when a cohort cell has no rows")
    vectors = pd.DataFrame(np.eye(5, 3, dtype=np.float32), index=list("abcde"), columns=["x", "y", "z"])
    tables = list(level_tables("t", "lv", pd.DataFrame({"modality": "gex", "cell_id": list("ABCDE")},
                                                       index=list("abcde")), vectors, chunk_values=6))
    chunked = pa.concat_tables(tables).to_pylist()
    check([t.num_rows for t in tables] == [2, 2, 1] and [r["cell_id"] for r in chunked] == list("ABCDE")
          and [[p["probability"] for p in r["probabilities"]] for r in chunked] == np.eye(5, 3).tolist(),
          "level_tables writes a level in bounded tables, in cell order")

    result = subprocess.run([sys.executable, os.path.join(HERE, "validate_inputs.py"),
                             "--input-ids", "a", "a", "--gex", "sample.h5ad", "missing.h5ad",
                             "--outputs", "sample_annotated.h5ad", "sample_annotated.h5ad"],
                            capture_output=True, text=True)
    check(result.returncode == 1 and "missing.h5ad" in result.stderr and "unique" in result.stderr
          and "distinct names" in result.stderr,
          "validate_inputs.py reports a missing file, a duplicate id and a duplicate file name")
    pd.DataFrame([("a", "gex", "BC0"), ("a", "gex", "BC0"), ("a", "gex", "nope"), ("a", "atac", "BC1")],
                 columns=["input_id", "modality", "cell_id"]).to_csv("bad_cohort.tsv", sep="\t", index=False)
    result = subprocess.run([sys.executable, os.path.join(HERE, "validate_inputs.py"), "--input-ids", "a",
                             "--gex", "sample.h5ad", "--outputs", "sample_annotated.h5ad",
                             "--probability-cohort", "bad_cohort.tsv"], capture_output=True, text=True)
    check(result.returncode == 1 and "repeats 1 row" in result.stderr and "['nope']" in result.stderr
          and "with an ATAC file" in result.stderr,
          "validate_inputs.py reports a repeated cohort row, an unknown cell and ATAC cells of a GEX-only sample")
    # preprocess_query() renames ATAC cells to their obs['gex_barcodes']; the cohort names them as input.
    ad.AnnData(sp.csr_matrix((2, 1), dtype=np.float32),
               obs=pd.DataFrame({"gex_barcodes": ["BC0", "BC1"]}, index=["AT0", "AT1"])).write_h5ad("atac.h5ad")
    pd.DataFrame([("a", "atac", "AT1"), ("a", "gex", "BC0")], columns=["input_id", "modality", "cell_id"]).to_csv(
        "multiome_cohort.tsv", sep="\t", index=False)
    check(cohort_problems("multiome_cohort.tsv", ["a"], ["sample.h5ad"], ["atac.h5ad"]) == []
          and list(sample_cohort("multiome_cohort.tsv", "a", "atac.h5ad")["obs_name"]) == ["BC1", "BC0"],
          "a multiome cohort's ATAC cells are found by input name and labelled through their GEX barcode")
    check(_ind_dist_shortcut(sp.csr_array(np.ones((4, 3), dtype=np.float32))) is not None,
          "scanpy neighbors accepts pynndescent csr_array graphs (n_obs >= 8192)")
    # Exercise the real n_obs >= 8,192 pynndescent -> fuzzy_simplicial_set -> UMAP path end to end:
    # scanpy slices a non-C-contiguous knn_dists view there, which umap-learn 0.6.0 rejected in numba.
    big = ad.AnnData(sp.csr_matrix(np.ones((8200, 4), dtype=np.float32)),
                     obs=pd.DataFrame(index=[f"c{i}" for i in range(8200)]),
                     var=pd.DataFrame(index=[f"g{j}" for j in range(4)]))
    big = make_scp_ready(big, {"class": rng.standard_normal((8200, 30), dtype=np.float32)},
                         {"scanvi_input_id": "big"})
    check(big.obsm["X_umap"].shape == (8200, 2) and np.isfinite(big.obsm["X_umap"]).all(),
          "make_scp_ready embeds >= 8192 cells end to end through pynndescent and UMAP")

    # Allen AIT .raw restoration under both subsetting and same-count gene reordering:
    # Allen AIT files reset .raw.var.index to '0'..'N-1' and store symbols in .raw.var['gene'].
    ait = ad.AnnData(X=ref.X.copy(), obs=ref.obs.copy(), var=pd.DataFrame({"gene": genes}, index=genes))
    ait.raw = ad.AnnData(X=ref.X.copy(), obs=ref.obs.copy(),
                         var=pd.DataFrame({"gene": genes}, index=[str(j) for j in range(len(genes))]))
    reordered = ait[:, list(reversed(range(len(genes))))].copy()
    reordered.X = None
    restored = restore_raw_counts(reordered)
    check(list(restored.var_names) == genes and np.array_equal(restored.X.toarray(), ref.X.toarray()),
          "restore_raw_counts recovers Allen AIT .raw.var['gene'] symbols aligned to .raw.X after reorder")
    subsetted = ait[:, :50].copy()
    subsetted.X = None
    restored_sub = restore_raw_counts(subsetted)
    check(list(restored_sub.var_names) == genes and restored_sub.shape == ref.shape,
          "restore_raw_counts recovers full Allen AIT .raw counts and gene symbols after subset")

print("PASSED" if not failures else f"FAILED: {failures}", flush=True)
sys.exit(1 if failures else 0)
