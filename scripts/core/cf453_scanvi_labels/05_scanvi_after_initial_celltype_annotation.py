# Workflow 00D, upstream step 05 (reference code, not run by this repository).
# Author: Jusung Lee. Original: scirnaseq3_gem_processing/_archive/merge_cf453/05_scanvi_after_initial_celltype_annotation.py
# Original SHA-256: b6d009c10289ce4d954a75161402ee0f3c1c368e437d11396d5792fc4f9868f6
# Only this header was added. Paths are those of the original cluster.
# See docs/workflow_plans/00d_wdsd_zonation_preprocessing.md
#
import os
import gc
import scanpy as sc
import anndata as ad
import scvi
import torch
import matplotlib.pyplot as plt
from scipy import sparse

# ── Paths ─────────────────────────────────────────────────────────────
basedir = "/g/stegle/jusung/project/mouse_liver/tmp"
datadir = os.path.join(basedir, "data", "csb153b_cf453_merged")
modeldir = os.path.join(datadir, "04_scvi_param_sweep", "scvi_models")

figdir_annot = os.path.join(basedir, "figures", "cf453_merged_cell_type_annotation")
figdir_scanvi = os.path.join(basedir, "figures", "cf453_merged_scanvi")
os.makedirs(figdir_annot, exist_ok=True)
os.makedirs(figdir_scanvi, exist_ok=True)

# ── Parameters ────────────────────────────────────────────────────────
TAG = "hvg2000_lat10_nn15"            # best config from 04_scvi_param_sweep
BATCH_KEY = "batch_key"
LABELS_KEY = "cell_type"
UNLABELED_CATEGORY = "Unknown"
RANDOM_SEED = 42
CLUSTERING_RESOLUTION_ANNOT = 2.0     # resolution for initial cell-type annotation
SCANVI_RESOLUTION_LIST = [1.0, 2.0, 3.0]  # post-scANVI Leiden resolutions
N_NEIGHBORS = 15

# scVI / scANVI model paths
SCVI_MODEL_PATH = os.path.join(modeldir, f"scvi_{TAG}")
SCANVI_MODEL_PATH = os.path.join(datadir, "05_scanvi", "scvi_models", f"scanvi_{TAG}")

# Keys derived from param-sweep best config
neighbors_key = f"nn_{TAG}"
umap_key = f"X_umap_{TAG}"

# =======================================================================
# Part 1 — Initial cell-type annotation
# =======================================================================

# ── Load data (output of 04_scvi_param_sweep) ────────────────────────
adata = ad.io.read_zarr(
    os.path.join(datadir, "04_scvi_param_sweep", f"adata_cf453_param_sweep_{TAG}.zarr")
)
print(f"Loaded: {adata.shape}")

# ── Use existing Leiden clustering from param sweep ──────────────────
leiden_key_annot = f"leiden_{TAG}_res{CLUSTERING_RESOLUTION_ANNOT}"
assert leiden_key_annot in adata.obs.columns, f"'{leiden_key_annot}' not found in adata.obs"
n_clusters = adata.obs[leiden_key_annot].nunique()
print(f"Leiden (res={CLUSTERING_RESOLUTION_ANNOT}): {n_clusters} clusters (loaded from param sweep)")

# ── Cell-type annotation (based on marker gene expression) ───────────
# Cluster → cell type mapping for leiden_{TAG}_res{CLUSTERING_RESOLUTION_ANNOT}
#   0: HSC  |  1: SMC  |  28: BEC  |  29,30,31: EC  |  32: KC
#   34: B   |  35: Myeloid  |  37: T  |  38: MC  |  Others: Hep
cluster_to_celltype = {
    "0": "HSC",
    "1": "SMC",
    "28": "BEC",
    "29": "EC",
    "30": "EC",
    "31": "EC",
    "32": "KC",
    "34": "B",
    "35": "Myeloid",
    "37": "T",
    "38": "MC",
}

adata.obs[LABELS_KEY] = (
    adata.obs[leiden_key_annot]
    .astype(str)
    .map(cluster_to_celltype)
    .fillna("Hep")
    .astype("category")
)

print("\nCell-type composition:")
print(adata.obs[LABELS_KEY].value_counts().to_string())

# ── UMAP visualisation (annotation) ──────────────────────────────────
# Leiden clusters
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis=umap_key, color=leiden_key_annot, ax=ax, show=False,
                title=f"Leiden (res={CLUSTERING_RESOLUTION_ANNOT})")
fig.savefig(os.path.join(figdir_annot, f"umap_leiden_res{CLUSTERING_RESOLUTION_ANNOT}.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

# Cell-type annotation
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis=umap_key, color=LABELS_KEY, ax=ax, show=False,
                title="Cell-type annotation")
fig.savefig(os.path.join(figdir_annot, "umap_cell_type.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

# Batch overlay
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis=umap_key, color=BATCH_KEY, ax=ax, show=False,
                title="Batch")
fig.savefig(os.path.join(figdir_annot, "umap_batch.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

print(f"Annotation figures saved to: {figdir_annot}")

# ── Save annotated data ──────────────────────────────────────────────
os.makedirs(os.path.join(datadir, "05_scanvi"), exist_ok=True)
annot_path = os.path.join(datadir, "05_scanvi", f"adata_cf453_{TAG}_annotated.zarr")
adata.write_zarr(annot_path)
print(f"Saved annotated data: {annot_path}")

# =======================================================================
# Part 2 — scANVI semi-supervised integration
# =======================================================================

# ── Ensure counts layer exists and is CSR ─────────────────────────────
if "counts" not in adata.layers:
    raise ValueError("'counts' layer not found in annotated data")
if sparse.issparse(adata.layers["counts"]) and not isinstance(
    adata.layers["counts"], sparse.csr_matrix
):
    adata.layers["counts"] = adata.layers["counts"].tocsr()

# ── Subset to HVGs used by scVI ──────────────────────────────────────
hvg_col = "hvg_pr_2000"
if hvg_col not in adata.var.columns:
    raise ValueError(f"'{hvg_col}' column not found in var")

adata_hvg = adata[:, adata.var[hvg_col]].copy()
print(f"\nSubset to HVGs ({hvg_col}): {adata_hvg.shape}")

# ── Load pretrained scVI model ────────────────────────────────────────
scvi.model.SCVI.setup_anndata(adata_hvg, layer="counts", batch_key=BATCH_KEY)
scvi_model = scvi.model.SCVI.load(SCVI_MODEL_PATH, adata=adata_hvg)
print(f"Loaded scVI model from: {SCVI_MODEL_PATH}")

# ── Initialise scANVI from pretrained scVI ────────────────────────────
scanvi_model = scvi.model.SCANVI.from_scvi_model(
    scvi_model,
    unlabeled_category=UNLABELED_CATEGORY,
    labels_key=LABELS_KEY,
    adata=adata_hvg,
)
print(f"Initialised scANVI model")
print(f"  n_latent:           {scanvi_model.module.n_latent}")
print(f"  unlabeled_category: {UNLABELED_CATEGORY}")
print(f"  labels_key:         {LABELS_KEY}")

# ── Train scANVI ──────────────────────────────────────────────────────
scanvi_model.train(max_epochs=20)
print("scANVI training complete")

# ── Loss plot ─────────────────────────────────────────────────────────
history = scanvi_model.history
fig, axes = plt.subplots(1, 2, figsize=(12, 4))

for ax, split in zip(axes, ["train", "validation"]):
    for key in history:
        if split in key and ("loss" in key.lower() or "elbo" in key.lower()):
            df = history[key]
            ax.plot(df.index, df.values.flatten(), label=key)
    ax.set(xlabel="Epoch", ylabel="Loss", title=f"scANVI {split} loss")
    ax.legend(fontsize=8)

fig.tight_layout()
loss_path = os.path.join(figdir_scanvi, "scanvi_loss.png")
fig.savefig(loss_path, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"Loss plot: {loss_path}")

# ── Latent representation ─────────────────────────────────────────────
latent_key = f"X_scANVI_{TAG}"
adata.obsm[latent_key] = scanvi_model.get_latent_representation()

# ── Predicted labels ──────────────────────────────────────────────────
adata.obs["cell_type_scanvi"] = scanvi_model.predict()
print(f"\nscANVI predicted cell-type composition:")
print(adata.obs["cell_type_scanvi"].value_counts().to_string())

# ── Save model ────────────────────────────────────────────────────────
scanvi_model.save(SCANVI_MODEL_PATH, overwrite=True, save_anndata=True)
print(f"Model saved: {SCANVI_MODEL_PATH}")

del scvi_model, scanvi_model, adata_hvg
torch.cuda.empty_cache()
gc.collect()

# ── Neighbors & UMAP on scANVI latent ────────────────────────────────
neighbor_key_scanvi = f"nn_scanvi_{TAG}"
sc.pp.neighbors(
    adata, n_neighbors=N_NEIGHBORS, use_rep=latent_key,
    random_state=RANDOM_SEED, key_added=neighbor_key_scanvi,
)

umap_key_scanvi = f"X_umap_scanvi_{TAG}"
sc.tl.umap(adata, random_state=RANDOM_SEED, neighbors_key=neighbor_key_scanvi)
adata.obsm[umap_key_scanvi] = adata.obsm.pop("X_umap")

# ── Leiden clustering at multiple resolutions ────────────────────────
for res in SCANVI_RESOLUTION_LIST:
    leiden_key_scanvi = f"leiden_scanvi_{TAG}_res{res}"
    sc.tl.leiden(
        adata, resolution=res, random_state=RANDOM_SEED,
        flavor="igraph", n_iterations=2, directed=False,
        neighbors_key=neighbor_key_scanvi, key_added=leiden_key_scanvi,
    )
    n_clusters = adata.obs[leiden_key_scanvi].nunique()
    print(f"Leiden on scANVI (res={res}): {n_clusters} clusters")

# ── UMAP figures (scANVI) ────────────────────────────────────────────
# Cell-type (original annotation)
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis=umap_key_scanvi, color=LABELS_KEY, ax=ax, show=False,
                title="scANVI UMAP — Cell type (original)")
fig.savefig(os.path.join(figdir_scanvi, "umap_cell_type_original.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

# Cell-type (scANVI predicted)
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis=umap_key_scanvi, color="cell_type_scanvi", ax=ax,
                show=False, title="scANVI UMAP — Cell type (predicted)")
fig.savefig(os.path.join(figdir_scanvi, "umap_cell_type_scanvi.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

# Leiden clusters (one figure per resolution)
for res in SCANVI_RESOLUTION_LIST:
    leiden_key_scanvi = f"leiden_scanvi_{TAG}_res{res}"
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.embedding(adata, basis=umap_key_scanvi, color=leiden_key_scanvi, ax=ax,
                    show=False,
                    title=f"scANVI UMAP — Leiden (res={res})")
    fig.savefig(os.path.join(figdir_scanvi, f"umap_leiden_res{res}.png"),
                dpi=150, bbox_inches="tight")
    plt.close(fig)

# Batch
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis=umap_key_scanvi, color=BATCH_KEY, ax=ax, show=False,
                title="scANVI UMAP — Batch")
fig.savefig(os.path.join(figdir_scanvi, "umap_batch.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

print(f"scANVI figures saved to: {figdir_scanvi}")

# ── Save final AnnData ────────────────────────────────────────────────
out_path = os.path.join(datadir, "05_scanvi", f"adata_cf453_scanvi_{TAG}_nn{N_NEIGHBORS}.zarr")
adata.write_zarr(out_path)
print(f"Saved: {out_path}")
