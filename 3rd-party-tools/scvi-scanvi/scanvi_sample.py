"""Label one query sample end to end: preprocess, transfer labels, write outputs.

scANVI.wdl's label-transfer task runs this once per sample, each in its own process and working
directory, so memory is freed between samples. Outputs are those of
label_transfer_from_preprocessed.label_transfer(), written to the paths given.

  python3 scanvi_sample.py --input-id ID --gex g.h5ad --gex-out g_annotated.h5ad \
      [--atac a.h5ad --atac-out a_annotated.h5ad] [--genome hg38] \
      (--scanvi-model m.tar.gz | --ref preprocessed_ref.h5ad [--model-out m.tar.gz]) [--max-epochs N] \
      [--query-max-epochs N] [--batch-size N] [--seed N] [--output-max-probability] \
      [--probabilities-out s.parquet [--probability-cohort cohort.tsv]]

With --probabilities-out, the full probabilities of every cell preprocessing kept, or of the
cohort's cells only, are written there (probability_export.py); the WDL combines the samples'
files into one.
"""
import argparse
import os

import scanpy as sc

from label_transfer_from_preprocessed import add_label_transfer_args, label_transfer
from preprocess_query import preprocess_query
from probability_export import all_cells, sample_cohort

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gex", required=True, help="The sample's GEX h5ad (Optimus output).")
    p.add_argument("--atac", default=None, help="The sample's ATAC cell-by-bin h5ad (multiome mode).")
    p.add_argument("--genome", default="hg38", help="Genome for the ATAC gene-activity conversion.")
    add_label_transfer_args(p)
    p.add_argument("--probabilities-out", default=None,
                   help="Parquet file for the full probabilities of every cell preprocessing kept.")
    p.add_argument("--probability-cohort", default=None,
                   help="With --probabilities-out: a TSV of cells (input_id, modality, cell_id) to write "
                        "instead of every cell.")
    a = p.parse_args()
    if a.probability_cohort and not a.probabilities_out:
        p.error("--probability-cohort needs --probabilities-out")

    print(f"=== {a.input_id}: preprocessing ===", flush=True)
    gex, atac_activity = preprocess_query(a.gex, a.atac, a.genome)
    export_cells = None
    if a.probabilities_out:
        export_cells = (sample_cohort(a.probability_cohort, a.input_id, a.atac) if a.probability_cohort
                        else all_cells(a.input_id, gex, atac_activity, a.atac))
    ref = sc.read_h5ad(a.ref) if a.ref and not a.scanvi_model else None
    print(f"=== {a.input_id}: label transfer ===", flush=True)
    label_transfer(gex, a.input_id, a.gex_out, ref=ref, atac_activity=atac_activity,
                   atac_out=a.atac_out, scanvi_model_tar=a.scanvi_model, model_out=a.model_out,
                   max_epochs=a.max_epochs,
                   query_max_epochs=a.query_max_epochs, batch_size=a.batch_size,
                   output_max_probability=a.output_max_probability, seed=a.seed,
                   input_file=os.path.basename(a.gex),
                   atac_input_file=os.path.basename(a.atac) if a.atac else None,
                   export_cells=export_cells, probabilities_out=a.probabilities_out)
