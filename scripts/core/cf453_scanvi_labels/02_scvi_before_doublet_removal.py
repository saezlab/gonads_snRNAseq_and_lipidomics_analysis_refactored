# Workflow 00D, upstream step 02 (reference code, not run by this repository).
# Author: Jusung Lee. Original: scirnaseq3_gem_processing/_archive/merge_cf453/02_scvi_before_doublet_removal.py
# Original SHA-256: 2999d035c796cb571e350edc723e50b7a2089465120a3fd004ce80f045f736b9
# Only this header was added. Paths are those of the original cluster.
# See docs/workflow_plans/00d_wdsd_zonation_preprocessing.md
#
import os
import numpy as np
import scipy.sparse as sp
import scanpy as sc
import anndata as ad
import scvi
import torch
import matplotlib.pyplot as plt

# ── Paths ─────────────────────────────────────────────────────────────
basedir = "/g/stegle/jusung/project/mouse_liver/tmp"
datadir = os.path.join(basedir, "data", "csb153b_cf453_merged")
figdir = os.path.join(basedir, "figures", "cf453_merged_scvi_before_doublet")
os.makedirs(figdir, exist_ok=True)

# ── Parameters ────────────────────────────────────────────────────────
N_TOP_GENES = 2000
SCVI_N_LAYERS = 2
SCVI_N_LATENT = 10
GENE_LIKELIHOOD = "nb"
BATCH_KEY = "batch_key"
N_NEIGHBORS = 15
CLUSTERING_RESOLUTION = 1.0
RANDOM_SEED = 42

# ── Load merged 40064 + 43035 (before doublet removal) ───────────────
adata = ad.io.read_zarr(os.path.join(datadir, "01_merge", "adata_cf453_40064_43035_before_doublet_removal.zarr"))
print(f"Loaded: {adata.shape}")
print(f"Batch keys: {adata.obs[BATCH_KEY].value_counts().to_dict()}")

# ── Prepare counts layer & raw ───────────────────────────────────────
# Sanity check: X should be integer raw counts (no normalization/log applied)
_X = adata.X
if sp.issparse(_X):
    _data = _X.data
else:
    _data = _X.ravel()
assert np.all(_data >= 0), "Negative values found in adata.X — not raw counts"
assert np.allclose(_data, np.round(_data)), "Non-integer values found in adata.X — not raw counts"
print(f"Raw count sanity check passed: min={_data.min():.0f}, max={_data.max():.0f}, "
      f"all non-negative integers ✓")
del _data

adata.layers["counts"] = adata.X.copy()
adata.raw = adata.copy()

# ── HVG flavors to iterate ───────────────────────────────────────────
hvg_flavors = {
    "pearson_residuals": {"func": sc.experimental.pp.highly_variable_genes,
                          "kwargs": dict(flavor="pearson_residuals", n_top_genes=N_TOP_GENES, layer="counts", batch_key=BATCH_KEY)},
}

for flavor_name, hvg_cfg in hvg_flavors.items():
    print(f"\n{'='*60}")
    print(f"  HVG flavor: {flavor_name}")
    print(f"{'='*60}")

    # --- HVG selection on full adata ---
    hvg_cfg["func"](adata, **hvg_cfg["kwargs"])
    hvg_col = f"hvg_{flavor_name}"
    adata.var[hvg_col] = adata.var["highly_variable"].copy()

    # --- Subset to HVGs for scVI training ---
    adata_hvg = adata[:, adata.var[hvg_col]].copy()
    print(f"  Subset to {adata_hvg.n_vars} HVGs")

    # --- Setup & train scVI ---
    scvi.model.SCVI.setup_anndata(adata_hvg, layer="counts", batch_key=BATCH_KEY)
    model = scvi.model.SCVI(
        adata_hvg,
        n_layers=SCVI_N_LAYERS,
        n_latent=SCVI_N_LATENT,
        gene_likelihood=GENE_LIKELIHOOD,
    )
    model.train()
    print(f"  scVI training complete")

    # --- Loss plot ---
    history = model.history
    fig, ax = plt.subplots(figsize=(6, 4))
    for key in history:
        if "loss" in key.lower() or "elbo" in key.lower():
            df = history[key]
            ax.plot(df.index, df.values.flatten(), label=key)
    ax.set(xlabel="Epoch", ylabel="Loss", title=f"scVI loss ({flavor_name})")
    ax.legend()
    loss_path = os.path.join(figdir, f"scvi_loss_{flavor_name}.png")
    fig.savefig(loss_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Loss plot saved: {loss_path}")

    # --- Store latent representation back into main adata ---
    latent_key = f"X_scVI_{flavor_name}"
    adata.obsm[latent_key] = model.get_latent_representation()
    del model
    torch.cuda.empty_cache()

    # --- Neighbors ---
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, use_rep=latent_key,
                    random_state=RANDOM_SEED, key_added=flavor_name)

    # --- Leiden ---
    leiden_key = f"leiden_{flavor_name}"
    sc.tl.leiden(adata, resolution=CLUSTERING_RESOLUTION, random_state=RANDOM_SEED,
                 flavor="igraph", n_iterations=2, directed=False,
                 neighbors_key=flavor_name, key_added=leiden_key)

    # --- UMAP ---
    umap_key = f"X_umap_{flavor_name}"
    sc.tl.umap(adata, random_state=RANDOM_SEED, neighbors_key=flavor_name)
    adata.obsm[umap_key] = adata.obsm["X_umap"].copy()

    # --- UMAP figure ---
    fig, ax = plt.subplots(figsize=(8, 6))
    sc.pl.embedding(adata, basis=umap_key, color=leiden_key, ax=ax, show=False,
                    title=f"Leiden (res={CLUSTERING_RESOLUTION}) — {flavor_name}")
    umap_path = os.path.join(figdir, f"umap_{flavor_name}.png")
    fig.savefig(umap_path, dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"  Stored: obsm['{latent_key}'], obsm['{umap_key}'], obs['{leiden_key}']")

# ── Cleanup temporary columns ────────────────────────────────────────
_hvg_tmp_cols = ["highly_variable", "highly_variable_nbatches", "highly_variable_intersection",
                 "means", "variances", "variances_norm", "residual_variances"]
_to_drop = [col for col in _hvg_tmp_cols if col in adata.var.columns]
if _to_drop:
    adata.var.drop(columns=_to_drop, inplace=True)
if "X_umap" in adata.obsm:
    del adata.obsm["X_umap"]

print(f"\nFinal adata: {adata}")
print(f"obsm keys: {list(adata.obsm.keys())}")
print(f"obs leiden columns: {[c for c in adata.obs.columns if 'leiden' in c]}")

# ── Save ──────────────────────────────────────────────────────────────
adata.write_zarr(os.path.join(datadir, "02_scvi_before_doublet_removal", "adata_cf453_40064_43035_scvi_before_doublet_removal.zarr"))
print("Saved scVI zarr (before doublet removal).")
