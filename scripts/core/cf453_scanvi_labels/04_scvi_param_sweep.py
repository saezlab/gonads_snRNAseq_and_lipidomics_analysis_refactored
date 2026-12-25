# Workflow 00D, upstream step 04 (reference code, not run by this repository).
# Author: Jusung Lee. Original: scirnaseq3_gem_processing/_archive/merge_cf453/04_scvi_param_sweep.py
# Original SHA-256: bb72da971f7f53e0ef91c84392aa691e735c072b2461688bf893baca7ff771db
# Only this header was added. Paths are those of the original cluster.
# See docs/workflow_plans/00d_wdsd_zonation_preprocessing.md
#
import os
import gc
import itertools
import scanpy as sc
import anndata as ad
import scvi
import torch
import matplotlib.pyplot as plt
from scipy import sparse

# ── Paths ─────────────────────────────────────────────────────────────
basedir = "/g/stegle/jusung/project/mouse_liver/tmp"
datadir = os.path.join(basedir, "data", "csb153b_cf453_merged")
figdir_base = os.path.join(basedir, "figures", "cf453_merged_scvi_param_sweep")
modeldir_base = os.path.join(basedir, "data", "csb153b_cf453_merged", "04_scvi_param_sweep", "scvi_models")
os.makedirs(figdir_base, exist_ok=True)
os.makedirs(modeldir_base, exist_ok=True)

# ── Fixed parameters ─────────────────────────────────────────────────
SCVI_N_LAYERS = 2
GENE_LIKELIHOOD = "nb"
BATCH_KEY = "batch_key"
RESOLUTION_LIST = [1.0, 2.0, 3.0]
RANDOM_SEED = 42

# ── Parameter grid ───────────────────────────────────────────────────
N_TOP_GENES_LIST = [1000, 2000]
N_LATENT_LIST = [10]
N_NEIGHBORS_LIST = [15, 30]

# ── Clusters to remove (based on leiden_pearson_residuals from 03) ───
CLUSTERS_TO_REMOVE = ["12"]
CLUSTER_COL = "leiden_pearson_residuals"

# ── Load scVI-integrated data (output of 03) ─────────────────────────
adata_full = ad.io.read_zarr(os.path.join(datadir, "03_scvi_after_cluster_removal", "adata_cf453_40064_43035_scvi_after_cluster_removal.zarr"))
print(f"Loaded: {adata_full.shape}")
print(f"Batch keys: {adata_full.obs[BATCH_KEY].value_counts().to_dict()}")

# ── Remove doublet clusters ──────────────────────────────────────────
assert CLUSTER_COL in adata_full.obs.columns, f"'{CLUSTER_COL}' not found"

adata_full.obs[CLUSTER_COL] = adata_full.obs[CLUSTER_COL].astype(str)
keep_mask = ~adata_full.obs[CLUSTER_COL].isin(CLUSTERS_TO_REMOVE)
n_before = adata_full.n_obs
n_removed = int((~keep_mask).sum())

adata_full.obs = adata_full.obs.drop(columns=[c for c in adata_full.obs.columns if "leiden" in c])
adata_full.raw = None
adata_full.obsm = {}
adata_full.obsp = {}
adata_full.uns = {}
adata_full.layers = {}
gc.collect()

adata_full = adata_full[keep_mask].copy()
del keep_mask
gc.collect()
print(f"After removing clusters {CLUSTERS_TO_REMOVE} from '{CLUSTER_COL}': "
      f"{n_before:,} → {adata_full.n_obs:,} ({n_removed:,} removed)")

if sparse.issparse(adata_full.X) and not isinstance(adata_full.X, sparse.csr_matrix):
    adata_full.X = adata_full.X.tocsr()

adata_full.layers["counts"] = adata_full.X

# ── Parameter sweep ──────────────────────────────────────────────────
combos = list(itertools.product(N_TOP_GENES_LIST, N_LATENT_LIST, N_NEIGHBORS_LIST))
print(f"\nTotal configurations: {len(combos)} (x {len(RESOLUTION_LIST)} resolutions each)")
print(f"  n_top_genes:  {N_TOP_GENES_LIST}")
print(f"  n_latent:     {N_LATENT_LIST}")
print(f"  n_neighbors:  {N_NEIGHBORS_LIST}")
print(f"  resolutions:  {RESOLUTION_LIST}")

for i, (n_top, n_lat, n_neigh) in enumerate(combos):
    tag = f"hvg{n_top}_lat{n_lat}_nn{n_neigh}"
    print(f"\n{'#'*70}")
    print(f"  [{i+1}/{len(combos)}] {tag}")
    print(f"{'#'*70}")

    figdir = os.path.join(figdir_base, tag)
    os.makedirs(figdir, exist_ok=True)

    # ── Work on a copy so adata_full stays clean ─────────────────────
    adata = adata_full.copy()

    # ── HVG selection (pearson_residuals only) ───────────────────────
    sc.experimental.pp.highly_variable_genes(
        adata, flavor="pearson_residuals",
        n_top_genes=n_top, layer="counts", batch_key=BATCH_KEY,
    )
    adata.var[f"hvg_pr_{n_top}"] = adata.var["highly_variable"].copy()

    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    print(f"  HVGs: {adata_hvg.n_vars}")

    # ── scVI training ────────────────────────────────────────────────
    scvi.model.SCVI.setup_anndata(adata_hvg, layer="counts", batch_key=BATCH_KEY)
    model = scvi.model.SCVI(
        adata_hvg,
        n_layers=SCVI_N_LAYERS,
        n_latent=n_lat,
        gene_likelihood=GENE_LIKELIHOOD,
    )
    model.train()
    print(f"  scVI training complete (n_latent={n_lat})")

    # ── Loss plot ────────────────────────────────────────────────────
    history = model.history
    fig, ax = plt.subplots(figsize=(6, 4))
    for key in history:
        if "loss" in key.lower() or "elbo" in key.lower():
            df = history[key]
            ax.plot(df.index, df.values.flatten(), label=key)
    ax.set(xlabel="Epoch", ylabel="Loss", title=f"scVI loss — {tag}")
    ax.legend()
    loss_path = os.path.join(figdir, "scvi_loss.png")
    fig.savefig(loss_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Loss plot: {loss_path}")

    # ── Latent representation ────────────────────────────────────────
    latent_key = f"X_scVI_{tag}"
    adata.obsm[latent_key] = model.get_latent_representation()

    # ── Save model ───────────────────────────────────────────────────
    model_path = os.path.join(modeldir_base, f"scvi_{tag}")
    model.save(model_path, overwrite=True, save_anndata=True)
    print(f"  Model saved: {model_path}")

    del model, adata_hvg
    torch.cuda.empty_cache()
    gc.collect()

    # ── Neighbors ────────────────────────────────────────────────────
    neighbor_key = f"nn_{tag}"
    sc.pp.neighbors(adata, n_neighbors=n_neigh, use_rep=latent_key,
                    random_state=RANDOM_SEED, key_added=neighbor_key)

    # ── UMAP (one per neighbor graph) ─────────────────────────────
    umap_key = f"X_umap_{tag}"
    sc.tl.umap(adata, random_state=RANDOM_SEED, neighbors_key=neighbor_key)
    adata.obsm[umap_key] = adata.obsm.pop("X_umap")

    # ── Leiden at multiple resolutions ───────────────────────────────
    for res in RESOLUTION_LIST:
        leiden_key = f"leiden_{tag}_res{res}"
        sc.tl.leiden(adata, resolution=res, random_state=RANDOM_SEED,
                     flavor="igraph", n_iterations=2, directed=False,
                     neighbors_key=neighbor_key, key_added=leiden_key)

        n_clusters = adata.obs[leiden_key].nunique()
        print(f"  Leiden res={res}: {n_clusters} clusters")

        # ── UMAP figure per resolution ───────────────────────────────
        fig, ax = plt.subplots(figsize=(8, 6))
        sc.pl.embedding(adata, basis=umap_key, color=leiden_key, ax=ax, show=False,
                        title=f"Leiden (res={res}) — {tag}")
        umap_path = os.path.join(figdir, f"umap_res{res}.png")
        fig.savefig(umap_path, dpi=150, bbox_inches="tight")
        plt.close(fig)

    # ── Save per-config AnnData ──────────────────────────────────────
    # Keep only this config's results to avoid bloat
    adata_save = adata.copy()
    # Clean up var
    _hvg_tmp = ["highly_variable", "highly_variable_nbatches", "highly_variable_intersection",
                "means", "variances", "variances_norm", "residual_variances"]
    _to_drop = [c for c in _hvg_tmp if c in adata_save.var.columns]
    if _to_drop:
        adata_save.var.drop(columns=_to_drop, inplace=True)

    zarr_path = os.path.join(datadir, "04_scvi_param_sweep", f"adata_cf453_param_sweep_{tag}.zarr")
    adata_save.write_zarr(zarr_path)
    print(f"  Saved: {zarr_path}")

    del adata, adata_save
    gc.collect()

print(f"\n{'='*70}")
print(f"Parameter sweep complete — {len(combos)} configurations.")
print(f"Figures:  {figdir_base}/")
print(f"Models:   {modeldir_base}/")
print(f"Data:     {datadir}/04_scvi_param_sweep/adata_cf453_param_sweep_*.zarr")
print(f"{'='*70}")
