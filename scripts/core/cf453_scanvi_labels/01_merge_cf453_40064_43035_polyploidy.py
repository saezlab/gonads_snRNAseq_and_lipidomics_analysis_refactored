# Workflow 00D, upstream step 01 (reference code, not run by this repository).
# Author: Jusung Lee. Original: scirnaseq3_gem_processing/_archive/merge_cf453/01_merge_cf453_40064_43035_polyploidy.py
# Original SHA-256: 35928164ac49b0cdbba85e1558305262a342d74ecec6b5f2fd2a86b74c6880cd
# Only this header was added. Paths are those of the original cluster.
# See docs/workflow_plans/00d_wdsd_zonation_preprocessing.md
#
import os
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.signal import argrelextrema
from scipy.stats import gaussian_kde
import diptest

# ── Paths ─────────────────────────────────────────────────────────────
basedir = "/g/stegle/jusung/project/mouse_liver/tmp/data"
outdir = os.path.join(basedir, "csb153b_cf453_merged")
figdir = "/g/stegle/jusung/project/mouse_liver/tmp/figures/cf453_mt_score_snrna_polyploidy_comparison"
os.makedirs(outdir, exist_ok=True)
os.makedirs(figdir, exist_ok=True)

# ── Load two sequencing runs ─────────────────────────────────────────
OBS_KEEP_SNRNA = ["sample", "experiment", "group", "sex", "diet", "strain1", "strain2"]
OBS_KEEP_POLY = ["sample", "mouse_id", "ploidy", "dataset"]

adata_40064 = ad.io.read_zarr(os.path.join(basedir, "csb153b_cf453_40064/adata_40064_csb153b.zarr"))
adata_40064.var_names_make_unique()

adata_43035 = ad.io.read_zarr(os.path.join(basedir, "csb153b_cf453_43035/adata_43035_csb153b.zarr"))
adata_43035.var_names_make_unique()
print(f"40064: {adata_40064.shape}, 43035: {adata_43035.shape}")

# ── Check for obs_name overlap between runs ──────────────────────────
obs_overlap = set(adata_40064.obs_names) & set(adata_43035.obs_names)
print(f"Obs name overlap between 40064 and 43035: {len(obs_overlap):,}")
assert len(obs_overlap) == 0, f"Duplicate obs_names found between runs: {len(obs_overlap):,} shared barcodes"

# ── Add source label ─────────────────────────────────────────────────
adata_40064.obs["source"] = "csb153b-40064"
adata_43035.obs["source"] = "csb153b-43035"

# ── Strip to essentials (X + obs metadata only) ─────────────────────
def _strip_adata(adata, obs_cols):
    """Return a minimal AnnData keeping only X and selected obs columns."""
    return ad.AnnData(
        X=adata.X,
        obs=adata.obs[obs_cols].copy(),
        var=pd.DataFrame(index=adata.var_names),
    )

adata_40064 = _strip_adata(adata_40064, OBS_KEEP_SNRNA + ["source"])
adata_43035 = _strip_adata(adata_43035, OBS_KEEP_SNRNA + ["source"])

# ── Merge (inner join keeps only overlapping genes) ──────────────────
adata = ad.concat([adata_40064, adata_43035], join="inner")
adata.var_names_make_unique()
print(f"Merged: {adata.shape}")

del adata_40064, adata_43035

# ── Load polyploidy data (sorted hepatocytes, fewer genes) ───────────
adata_poly = sc.read_h5ad(os.path.join(basedir, "csb153b_cf453_polyploidy/polyploidy_merged_filtered.h5ad"))
adata_poly.var_names_make_unique()

print(f"Polyploidy: {adata_poly.shape}")

# Strip polyploidy to essentials (different obs columns)
adata_poly.obs["source"] = "polyploidy"
adata_poly = _strip_adata(adata_poly, OBS_KEEP_POLY + ["source"])


# ── Merge with inner join (polyploidy has fewer genes) ───────────────
# Non-shared obs columns will be filled with NaN automatically by concat
adata = ad.concat([adata, adata_poly], join="inner")
adata.var_names_make_unique()
print(f"Merged with polyploidy (inner): {adata.shape}")

del adata_poly

# ── Query BioMart for gene annotations ───────────────────────────────
annot = sc.queries.biomart_annotations(
    "mmusculus",
    ["ensembl_gene_id", "external_gene_name", "start_position", "end_position", "chromosome_name"],
)
annot = annot.dropna(subset=["ensembl_gene_id", "external_gene_name"])
annot = annot[annot["external_gene_name"] != ""]

# Build strictly 1:1 mapping between gene symbol and Ensembl gene ID
pairs = annot[["ensembl_gene_id", "external_gene_name"]].drop_duplicates()

ens_counts = pairs["ensembl_gene_id"].value_counts()
sym_counts = pairs["external_gene_name"].value_counts()
pairs_1to1 = pairs[
    pairs["ensembl_gene_id"].isin(ens_counts[ens_counts == 1].index)
    & pairs["external_gene_name"].isin(sym_counts[sym_counts == 1].index)
]
assert pairs_1to1["ensembl_gene_id"].is_unique, "Ensembl IDs not unique after 1:1 filtering"
assert pairs_1to1["external_gene_name"].is_unique, "Gene symbols not unique after 1:1 filtering"

# Join positional annotations back, one row per gene, indexed by Ensembl ID
ens_to_annot = (
    annot[annot["ensembl_gene_id"].isin(pairs_1to1["ensembl_gene_id"])]
    .drop_duplicates(subset="ensembl_gene_id")
    .set_index("ensembl_gene_id")
)

print(f"BioMart unique pairs: {len(pairs)}, 1:1 mapped: {len(pairs_1to1)}")

# ── Annotate adata.var with gene symbols and chromosome ──────────────
adata.var["gene_symbol"] = ens_to_annot.reindex(adata.var_names)["external_gene_name"]
adata.var["chromosome_name"] = ens_to_annot.reindex(adata.var_names)["chromosome_name"]

# ── Identify mitochondrial genes via chromosome annotation ───────────
mt_mask = adata.var["chromosome_name"] == "MT"
mt_genes = adata.var_names[mt_mask].tolist()
print(f"Mitochondrial genes found: {len(mt_genes)} — {adata.var.loc[mt_genes, 'gene_symbol'].tolist()}")

adata.layers["counts"] = adata.X.copy()

# ── Normalize & log-transform for gene scoring ──────────────────────
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# ── Compute mitochondrial gene score ─────────────────────────────────
sc.tl.score_genes(
    adata,
    gene_list=mt_genes,
    score_name="mt_gene_score",
    use_raw=False,
)
print(adata.obs["mt_gene_score"].describe())

adata.write_zarr(os.path.join(outdir, "01_merge", "adata_cf453_40064_43035_polyploidy_merged.zarr"))

# ── Plot: full histogram ─────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 4))
sns.histplot(adata.obs["mt_gene_score"].dropna(), bins=100, kde=True, ax=ax)
ax.set(xlabel="mt_gene_score", title="Mitochondrial gene score distribution (all sources)")
fig.tight_layout()
fig.savefig(os.path.join(figdir, "mt_gene_score_hist_with_polyploidy.png"), dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"Figure saved: {os.path.join(figdir, 'mt_gene_score_hist_with_polyploidy.png')}")

# ── Plot: per-source histogram ────────────────────────────────────────
SOURCE_COLORS = {"csb153b-40064": "#1f77b4", "csb153b-43035": "#ff7f0e", "polyploidy": "#2ca02c"}

fig, ax = plt.subplots(figsize=(8, 4))
for src, color in SOURCE_COLORS.items():
    vals = adata.obs.loc[adata.obs["source"] == src, "mt_gene_score"].dropna()
    ax.hist(vals, bins=100, alpha=0.5, label=f"{src} (n={len(vals):,})", color=color)
ax.set(xlabel="mt_gene_score", ylabel="Count", title="Mitochondrial gene score by source")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(figdir, "mt_gene_score_hist_by_source.png"), dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"Figure saved: {os.path.join(figdir, 'mt_gene_score_hist_by_source.png')}")

# ── Bimodality detection on polyploidy mt_gene_score ──────────────────
poly_scores = adata.obs.loc[adata.obs["source"] == "polyploidy", "mt_gene_score"].dropna().values

# Hartigan's dip test for unimodality
dip_stat, dip_pval = diptest.diptest(poly_scores)
print(f"Hartigan's dip test: dip={dip_stat:.4f}, p={dip_pval:.2e}")
if dip_pval < 0.05:
    print("  → Significant bimodality detected")
else:
    print("  → No significant bimodality (p >= 0.05)")

# KDE-based local minimum detection
x_grid = np.linspace(poly_scores.min(), poly_scores.max(), 5000)
kde = gaussian_kde(poly_scores, bw_method=0.1)
y_kde = kde(x_grid)

local_min_idx = argrelextrema(y_kde, np.less, order=50)[0]
local_max_idx = argrelextrema(y_kde, np.greater, order=50)[0]

print(f"KDE local maxima (peaks) at: {x_grid[local_max_idx]}")
print(f"KDE local minima (valleys) at: {x_grid[local_min_idx]}")

if len(local_min_idx) > 0:
    if len(local_max_idx) >= 2:
        peak_heights = y_kde[local_max_idx]
        top2_peaks = local_max_idx[np.argsort(peak_heights)[-2:]]
        left_peak, right_peak = sorted(top2_peaks)
        between_mask = (local_min_idx > left_peak) & (local_min_idx < right_peak)
        if between_mask.any():
            candidates = local_min_idx[between_mask]
            best_min = candidates[np.argmin(y_kde[candidates])]
        else:
            best_min = local_min_idx[np.argmin(y_kde[local_min_idx])]
    else:
        best_min = local_min_idx[np.argmin(y_kde[local_min_idx])]
    threshold = x_grid[best_min]
    print(f"Bimodality threshold (KDE local minimum): {threshold:.4f}")
    n_below = (poly_scores < threshold).sum()
    n_above = (poly_scores >= threshold).sum()
    print(f"  Polyploidy cells below threshold: {n_below:,}")
    print(f"  Polyploidy cells above threshold: {n_above:,}")
else:
    threshold = None
    print("No local minimum found in KDE — distribution may be unimodal.")

# ── Plot: polyploidy bimodality ───────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 4))
ax.hist(poly_scores, bins=1000, density=True, alpha=0.5, color="#2ca02c", label="polyploidy")
ax.plot(x_grid, y_kde, color="black", lw=1.5, label="KDE")
ax.scatter(x_grid[local_max_idx], y_kde[local_max_idx], color="blue", zorder=5, label="peaks")
ax.scatter(x_grid[local_min_idx], y_kde[local_min_idx], color="red", zorder=5, label="valleys")
if threshold is not None:
    ax.axvline(threshold, color="red", ls="--", lw=1.5, label=f"threshold={threshold:.3f}")
ax.set(xlabel="mt_gene_score", ylabel="Density", title=f"Polyploidy bimodality (dip p={dip_pval:.2e})")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(figdir, "mt_gene_score_polyploidy_bimodality.png"), dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"Figure saved: {os.path.join(figdir, 'mt_gene_score_polyploidy_bimodality.png')}")

# ── Build mask of cells to remove (mt_gene_score > 0, from 40064/43035 only) ──
snrna_mask = adata.obs["source"].isin(["csb153b-40064", "csb153b-43035"])
mt_fail = (adata.obs["mt_gene_score"] > 0) & snrna_mask
cells_to_remove = set(adata.obs_names[mt_fail])
print(f"\nCells to remove (mt_gene_score > 0 in 40064+43035): {len(cells_to_remove):,}")

del adata

# ══════════════════════════════════════════════════════════════════════
# Part 2: Reload 40064 + 43035, apply mt filter, Scrublet
# ══════════════════════════════════════════════════════════════════════

# ── Reload raw counts for 40064 and 43035 ────────────────────────────
adata_40064 = ad.io.read_zarr(os.path.join(basedir, "csb153b_cf453_40064/adata_40064_csb153b.zarr"))
adata_40064.var_names_make_unique()
adata_43035 = ad.io.read_zarr(os.path.join(basedir, "csb153b_cf453_43035/adata_43035_csb153b.zarr"))
adata_43035.var_names_make_unique()

adata_40064 = _strip_adata(adata_40064, OBS_KEEP_SNRNA)
adata_43035 = _strip_adata(adata_43035, OBS_KEEP_SNRNA)

adata = ad.concat([adata_40064, adata_43035], join="inner")
adata.var_names_make_unique()
print(f"\nMerged 40064 + 43035 (inner join): {adata.shape}")

del adata_40064, adata_43035

# ── Apply mt_gene_score filter ───────────────────────────────────────
keep_mask = ~adata.obs_names.isin(cells_to_remove)
n_before = adata.n_obs
adata = adata[keep_mask].copy()
print(f"After mt filter: {n_before:,} → {adata.n_obs:,} ({n_before - adata.n_obs:,} removed)")

# ── Create batch key (sample overlaps between runs, so combine with experiment) ──
adata.obs["batch_key"] = adata.obs["experiment"].astype(str) + "_" + adata.obs["sample"].astype(str)

# ── Per-batch scrublet doublet detection ─────────────────────────────
batches = adata.obs["batch_key"].unique()
print(f"\nRunning scrublet per batch ({len(batches)} batches, expected_doublet_rate=0.1)...")

doublet_scores = []
predicted_doublets = []

for batch in batches:
    idx = adata.obs["batch_key"] == batch
    adata_b = adata[idx].copy()
    print(f"  Batch {batch}: {adata_b.n_obs:,} cells", end=" → ")

    sc.pp.scrublet(adata_b, expected_doublet_rate=0.1, random_state=42)

    print(f"doublets: {adata_b.obs['predicted_doublet'].sum():,} "
          f"({adata_b.obs['predicted_doublet'].mean():.1%})")

    doublet_scores.append(adata_b.obs["doublet_score"])
    predicted_doublets.append(adata_b.obs["predicted_doublet"])

adata.obs["doublet_score"] = pd.concat(doublet_scores).reindex(adata.obs_names)
adata.obs["predicted_doublet"] = pd.concat(predicted_doublets).reindex(adata.obs_names)

n_doublets = adata.obs["predicted_doublet"].sum()
print(f"\nTotal doublets: {n_doublets:,} / {adata.n_obs:,} ({n_doublets/adata.n_obs:.1%})")


# ── Save before doublet removal ──────────────────────────────────────
adata.write_zarr(os.path.join(outdir, "01_merge", "adata_cf453_40064_43035_before_doublet_removal.zarr"))
print(f"Saved (before removal): {os.path.join(outdir, '01_merge', 'adata_cf453_40064_43035_before_doublet_removal.zarr')}")
print(f"Shape before doublet removal: {adata.shape}")
