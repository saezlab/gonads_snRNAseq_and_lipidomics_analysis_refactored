#!/usr/bin/env python
# Workflow 00D, upstream step 00 (reference code, not run by this repository).
# Author: Jusung Lee. Original: scirnaseq3_gem_processing/_archive/1_load_starsolo.py
# Original SHA-256: 3e384ce6720aff6603f3d008d3d2ff9e1ab342e9f593ff299942b0aad5fd4bb5
# Only this header was added. Paths are those of the original cluster.
# See docs/workflow_plans/00d_wdsd_zonation_preprocessing.md
#
"""
Load STARsolo raw output for csb153b cf453 into AnnData.
Uses barcodes_converted.tsv (well-position IDs) instead of raw nucleotide barcodes.

Dataset:
  cf453 — Mouse Liver B6 × CAST F1 (csb153b), 28 samples, sequenced across 2 runs:
          40064_csb153b (run 1) and 43035_csb153b (run 2)

  Strain background: B6 × CAST_EiJ F1 hybrid
  Design: 2 sexes × 2 diets (sd=standard diet, wd=Western diet), 7 samples per group

Strategy:
  - Raw matrices contain millions of empty barcodes. To save memory,
    non-zero barcodes are selected immediately after loading the sparse matrix,
    *before* building the AnnData object.
  - Barcodes are prefixed with {experiment}_{sample}_ for cross-run uniqueness.
  - Sample metadata (group, sex, diet) loaded from csb153_sample_metadata.tsv.
  - QC filtering is performed per-sample inside the loop:
      1. Drop genes not expressed in any cell.
      2. Calculate QC metrics (mitochondrial genes, prefix "mt-").
      3. Keep cells with total_counts > 500, n_genes_by_counts >= 200,
         and pct_counts_mt < 5.
  - Filtered per-sample AnnDatas are saved separately per experiment.
"""

import argparse
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy.io import mmread
from pathlib import Path

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT = Path("/omics/odcf/analysis/OE0538_projects/DO-0012/rna_paper")
ALIGNMENT = PROJECT / "snrnaseq/data/scirnaseq3_preprocessing/6_alignment"
OUT_DIR = PROJECT / "snrnaseq/dataanalysis/csb153b_cf453"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Sample metadata ──────────────────────────────────────────────────────────
# Load group info from metadata TSV (only sequencing_name and group columns used)
METADATA_TSV = OUT_DIR / "csb153b_cf453_sample_metadata.tsv"
_meta = pd.read_csv(METADATA_TSV, sep="\t", usecols=["sequencing_name", "group"])
_meta = _meta.set_index("sequencing_name")["group"].to_dict()
# e.g. {"csb153_1": "female_sd", "csb153_4": "male_wd", ...}

def _parse_group(group: str) -> tuple[str, str]:
    """Split group string into (sex, diet)."""
    sex_code, diet = group.split("_", 1)
    sex = "female" if sex_code == "female" else "male"
    return sex, diet

# ── Experiments & samples ────────────────────────────────────────────────────
# cf453: samples from metadata TSV, sequenced in 2 runs (same samples in both)
CF453_SAMPLES = list(_meta.keys())

ALL_EXPERIMENTS = {
    "40064_csb153b": CF453_SAMPLES,    # cf453 run 1
    "43035_csb153b": CF453_SAMPLES,    # cf453 run 2
}

# ── CLI ──────────────────────────────────────────────────────────────────────
parser = argparse.ArgumentParser(description="Load STARsolo output for csb153b cf453")
parser.add_argument(
    "--experiment", "-e",
    nargs="+",
    choices=list(ALL_EXPERIMENTS.keys()),
    default=list(ALL_EXPERIMENTS.keys()),
    help="Experiment(s) to process (default: all)",
)
args = parser.parse_args()

EXPERIMENTS = {k: ALL_EXPERIMENTS[k] for k in args.experiment}
print(f"Processing experiments: {list(EXPERIMENTS.keys())}")

# ── Load, filter per sample, collect ─────────────────────────────────────────
all_adatas = {}

for experiment, samples in EXPERIMENTS.items():
    for sample in samples:
        raw_dir = (ALIGNMENT / experiment / sample / "Forward"
                   / f"{sample}_Solo.out" / "GeneFull_Ex50pAS" / "raw")

        if not raw_dir.exists():
            print(f"  SKIP {experiment}/{sample}: {raw_dir} not found")
            continue

        # ---- read sparse matrix, barcodes, features ----
        X = mmread(str(raw_dir / "matrix.mtx")).T.tocsr()          # barcodes × genes
        barcodes = pd.read_csv(raw_dir / "barcodes_converted.tsv", header=None)[0].values
        features = pd.read_csv(raw_dir / "features.tsv", sep="\t", header=None,
                               names=["gene_id", "gene_name", "feature_type"])

        # ---- drop empty barcodes immediately (saves memory) ----
        nonzero_mask = np.diff(X.indptr) > 0            # rows with ≥1 entry
        X = X[nonzero_mask]
        barcodes = barcodes[nonzero_mask]

        # ---- prefix barcodes for cross-run uniqueness ----
        barcodes = np.array([f"{experiment}_{sample}_{bc}" for bc in barcodes])

        # ---- build AnnData with metadata ----
        group = _meta[sample]
        sex, diet = _parse_group(group)

        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame({
                "sample": sample,
                "experiment": experiment,
                "group": group,              # e.g. female_sd, male_wd
                "sex": sex,                  # female / male
                "diet": diet,                # sd (standard) / wd (Western)
                "strain1": "B6",
                "strain2": "CAST_EiJ",
            }, index=barcodes),
            var=features.set_index("gene_id"),
        )

        # ---- 1. filter genes not expressed in any cell ----
        sc.pp.filter_genes(adata, min_cells=1)

        # ---- 2. QC metrics (mitochondrial genes) ----
        adata.var["mt"] = adata.var["gene_name"].str.startswith("mt-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)

        # ---- 3. filter cells ----
        adata = adata[
            (adata.obs["total_counts"] >= 500)
            & (adata.obs["n_genes_by_counts"] >= 200)
            & (adata.obs["pct_counts_mt"] < 5)
        ].copy()

        # ---- 4. doublet detection (scrublet via scanpy) ----
        # do it later
        # sc.pp.scrublet(adata, expected_doublet_rate=0.1, random_state=42)

        all_adatas[f"{experiment}_{sample}"] = adata
        print(f"  {experiment}/{sample} ({group}): {adata.n_obs:,} cells, {adata.n_vars:,} genes")

# ── Save separately per experiment ───────────────────────────────────────────
for experiment in EXPERIMENTS:
    subset = {k: v for k, v in all_adatas.items() if k.startswith(experiment)}
    if not subset:
        print(f"\n  {experiment}: no samples loaded, skipping")
        continue

    adata = ad.concat(subset, join="inner")
    print(f"\n{experiment}: {adata.n_obs:,} cells, {adata.n_vars:,} genes")

    out_path = OUT_DIR / f"adata_{experiment}"
    adata.write_h5ad(f"{out_path}.h5ad")
    adata.write_zarr(f"{out_path}.zarr")
    print(f"  Saved: {out_path}.h5ad / .zarr")
