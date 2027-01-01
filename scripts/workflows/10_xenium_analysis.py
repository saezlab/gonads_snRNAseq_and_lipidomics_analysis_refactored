#!/usr/bin/env python3
"""Workflow 10: Xenium spatial transcriptomics of wild-type female and male liver.

One run on a tissue microarray of ten liver cores (five female, five male), deposited at
BioImage Archive S-BIAD3448. This script replaces the collaborator's four notebook-style
scripts (00_infer_doublets.py ... 03_DGE_analysis.py) and reproduces their tables from the
public data. It
  1. keeps cells with at least 10 counts on the cell-type marker genes (genes detected in
     at least 5 cells), as the collaborator did;
  2. finds pairs of touching nuclei from the nucleus boundaries (1 um buffer; nuclei whose
     minimum rotated rectangle is more than 10 times longer than wide are segmentation
     artefacts and are left out);
  3. applies the frozen per-cell annotation. Cell types came from the collaborator's manual
     mapping of Leiden clusters, which does not reproduce across library versions, so the
     annotation is an input, not a step;
  4. sums each pair of touching nuclei of the same hepatocyte type into one cell
     (binucleated hepatocytes). The annotation says which pairs were merged; the script
     checks that every merged cell is a hepatocyte whose partner is a touching nucleus,
     that no touching same-type hepatocyte pair was left unmerged, and that every cell is
     accounted for;
  5. assigns each cell to its core and sex from the microarray grid. The collaborator's
     labels had the two columns of cores swapped. Xist, which only female cells express,
     sets them right here, and the script stops unless every female core expresses more
     Xist than every male core;
  6. runs the Wilcoxon contrasts (Scanpy defaults) behind Table S13, Table S25 and
     Figures 2D and 4A, plus portal-versus-central contrasts within each sex;
  7. writes them as the collaborator's four workbooks, same sheets, columns and signs, in a
     manuscript-shaped tree under --output, and stops unless every sheet matches the
     retained workbook within the tolerances of compare_workbooks();
  8. writes Table S13: female versus male in all hepatocytes and in each cell type, with
     the panel reason of every gene, so the count of significant gonad-biased genes in
     the Results can be read from the table;
  9. repeats the female-versus-male comparison in all hepatocytes with the tissue core as the
     replicate (five against five; one core per mouse), as a control on the cell-level tests.

Figures 2D and 4A are then drawn from the rerun by the saved-panel renderer, which reads the
same workbooks:
  Rscript scripts/reports/render_saved_manuscript_panels.R --input-root=OUTPUT --panels=2D,xenium_sex_against_zonation --output=FRESH_DIR

In the long table every contrast is named for its direction: female_vs_male has positive log
fold changes for female-biased genes. The workbooks keep the collaborator's signs.

Usage, from the repository root, with the environment of scripts/core/xenium/environment.yml:
  python -s scripts/workflows/10_xenium_analysis.py --fetch=DIR
  python -s scripts/workflows/10_xenium_analysis.py --bundle=DIR --output=results/runs/FRESH_DIR
  python -s scripts/workflows/10_xenium_analysis.py --bundle=DIR --validate-only

--fetch downloads the six files of S-BIAD3448 that the analysis reads (50 MB) into DIR,
resuming partial files, and checks each against the sizes and SHA-256 in
docs/provenance/xenium_s_biad3448_snapshot.json.
Plan: docs/workflow_plans/10_xenium_analysis.md
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ACCESSION = "S-BIAD3448"
BIA_ROOT = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/448/S-BIAD3448/Files/xenium/"
SNAPSHOT = Path("docs/provenance/xenium_s_biad3448_snapshot.json")
PANEL = Path("support/FCGL_Xenium_Panel.csv")
XENIUM_RESULTS = Path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium")
ANNOTATION = XENIUM_RESULTS / "cell_type_annotations.csv"
RETAINED = XENIUM_RESULTS / "liver4g_Xenium_DGE_results_2024_08_06"
MANUSCRIPT_INDEX = Path("docs/manuscript_index.json")
WORKBOOK_DIR = "xenium/liver4g_Xenium_DGE_results_2024_08_06"   # under the section 02 folder

ANALYSIS_FILES = ["experiment.xenium", "gene_panel.json", "metrics_summary.csv",
                  "cell_feature_matrix.h5", "cells.csv.gz", "nucleus_boundaries.csv.gz"]

HEPATOCYTES = ["Central", "MidLobular", "Portal", "Other_hep"]
CELL_TYPES = ["Central", "Cholangiocyte", "Endothelial", "Immune", "Kuppfer", "MidLobular",
              "Other_hep", "Portal", "Stellate"]
ZONE_PAIRS = [("Central", "MidLobular"), ("MidLobular", "Portal"), ("Portal", "Central")]
# Microarray grid (um): two columns of five cores. Column 1 holds the male cores.
X_LINES = [0, 5000, 11000]
Y_LINES = [0, 3500, 6500, 11000, 16000, 21000]
SEX_OF_COLUMN = {1: "male", 2: "female"}
NUCLEUS_BUFFER_UM = 1.0
MAX_NUCLEUS_ASPECT = 10.0
MIN_MARKER_COUNTS = 10
MIN_MARKER_CELLS = 5
DISPLAY_LOGFC = 0.5     # Figures 2D and 4A
ALPHA = 0.05


def fail(message: str) -> None:
    sys.exit(f"Workflow 10: {message}")


# ---------------------------------------------------------------- fetch and input checks
def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    return digest.hexdigest()


def snapshot_files() -> dict:
    return json.loads(SNAPSHOT.read_text())["files"]


def download(name: str, target: Path, size: int, attempts: int = 12) -> None:
    for attempt in range(1, attempts + 1):
        have = target.stat().st_size if target.exists() else 0
        if have == size:
            return
        if have > size:
            target.unlink()
            have = 0
        request = urllib.request.Request(BIA_ROOT + name, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(request, timeout=120) as response, open(target, "ab" if have else "wb") as out:
                if have and response.status != 206:
                    out.truncate(0)
                while block := response.read(1 << 22):
                    out.write(block)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            print(f"  {name}: attempt {attempt} interrupted ({error}); resuming", flush=True)
            time.sleep(min(60, 5 * attempt))
    if not target.exists() or target.stat().st_size != size:
        fail(f"could not download {name} from {BIA_ROOT}")


def fetch(dest: Path) -> None:
    files = snapshot_files()
    dest.mkdir(parents=True, exist_ok=True)
    for name in ANALYSIS_FILES:
        record, target = files[name], dest / name
        download(name, target, record["size"])
        digest = sha256(target)
        if digest != record["sha256"]:
            fail(f"{name}: SHA-256 {digest} differs from {SNAPSHOT}")
        print(f"ok {name} ({record['size']:,} bytes)", flush=True)


def check_bundle(bundle: Path, names: list[str], hash_files: bool) -> dict:
    files, digests = snapshot_files(), {}
    for name in names:
        path = bundle / name
        if not path.is_file():
            fail(f"{path} is missing; run --fetch={bundle}")
        if path.stat().st_size != files[name]["size"]:
            fail(f"{path} has {path.stat().st_size:,} bytes, not {files[name]['size']:,} ({SNAPSHOT})")
        if hash_files:
            digests[name] = sha256(path)
            if digests[name] != files[name]["sha256"]:
                fail(f"{path}: SHA-256 differs from {SNAPSHOT}")
    return digests


def check_environment() -> None:
    """Every package must come from the active environment, not from a user site-packages folder."""
    import importlib
    prefix = Path(sys.prefix).resolve()
    for module in ["numpy", "scipy", "pandas", "anndata", "scanpy", "shapely", "statsmodels", "openpyxl", "h5py"]:
        where = Path(importlib.import_module(module).__file__).resolve()
        if prefix not in where.parents:
            fail(f"{module} is imported from {where}, outside the environment {prefix}; run python -s")


def check_repository_inputs() -> None:
    for path in [SNAPSHOT, PANEL, ANNOTATION, RETAINED, MANUSCRIPT_INDEX]:
        if not path.exists():
            fail(f"{path} is missing; run from the repository root")


# ---------------------------------------------------------------- cells, nuclei, annotation
def load_counts(bundle: Path):
    import scanpy as sc
    adata = sc.read_10x_h5(bundle / "cell_feature_matrix.h5")   # gene-expression features only
    cells = pd.read_csv(bundle / "cells.csv.gz", index_col="cell_id")
    if not adata.obs_names.equals(cells.index):
        fail("cells.csv.gz and cell_feature_matrix.h5 list different cells")
    if not adata.var_names.is_unique:
        fail("duplicate gene names in cell_feature_matrix.h5")
    adata.obs = cells
    return adata


def marker_genes(panel: pd.DataFrame) -> list[str]:
    """Cell-type markers plus Ar: every panel gene that is neither gonad-dependent nor X-inactivation."""
    return panel.loc[~panel["Reason"].isin(["gdg", "xci"]), "Gene"].tolist()


def marker_filtered_cells(adata, markers: list[str]) -> pd.Index:
    import scanpy as sc
    sub = adata[:, markers].copy()
    sc.pp.filter_genes(sub, min_cells=MIN_MARKER_CELLS)
    sc.pp.filter_cells(sub, min_counts=MIN_MARKER_COUNTS)
    return sub.obs_names


def touching_nucleus_pairs(bundle: Path) -> tuple[pd.DataFrame, dict]:
    """Components of exactly two nuclei whose 1 um-buffered boundaries touch (collaborator rule)."""
    import shapely
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    b = pd.read_csv(bundle / "nucleus_boundaries.csv.gz", usecols=["cell_id", "vertex_x", "vertex_y"])
    ids, code = np.unique(b["cell_id"].to_numpy(), return_inverse=True)
    order = np.argsort(code, kind="stable")
    rings = shapely.linearrings(b["vertex_x"].to_numpy()[order], b["vertex_y"].to_numpy()[order],
                                indices=code[order])
    polygons = shapely.polygons(rings)
    rect = shapely.minimum_rotated_rectangle(polygons)
    xy, owner = shapely.get_coordinates(rect, return_index=True)
    if not (np.bincount(owner, minlength=len(ids)) == 5).all():
        fail("a nucleus outline has a degenerate minimum rotated rectangle")
    sides = np.hypot(*np.diff(xy.reshape(-1, 5, 2), axis=1).transpose(2, 0, 1))
    if (sides.min(axis=1) <= 0).any():
        fail("a nucleus outline has zero width")
    artefact = sides.max(axis=1) / sides.min(axis=1) > MAX_NUCLEUS_ASPECT
    keep = ~artefact
    poly, cell = polygons[keep], ids[keep]
    ext = shapely.buffer(poly, NUCLEUS_BUFFER_UM, quad_segs=16)   # Polygon.buffer default
    i, j = shapely.STRtree(ext).query(ext, predicate="intersects")
    ok = i != j
    i, j = i[ok], j[ok]
    ok = shapely.intersects(poly[i], ext[j]) & shapely.intersects(ext[i], poly[j])
    i, j = i[ok], j[ok]
    graph = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(cell), len(cell)))
    _, component = connected_components(graph, directed=False)
    size = np.bincount(component)
    in_pair = size[component] == 2
    members = pd.DataFrame({"component": component[in_pair], "cell_id": cell[in_pair]}).sort_values(["component", "cell_id"])
    pairs = pd.DataFrame(members["cell_id"].to_numpy().reshape(-1, 2), columns=["cell_a", "cell_b"])
    stats = {"nuclei": len(ids), "artefact_nuclei": int(artefact.sum()), "touching_links": int(len(i) // 2),
             "components_of_two": len(pairs)}
    return pairs, stats


def merge_plan(kept: pd.Index, pairs: pd.DataFrame, annotation: pd.Series) -> tuple[pd.DataFrame, dict]:
    """Which touching pairs the frozen annotation merged; checks that the accounting closes."""
    kept_set, annotated = set(kept), set(annotation.index)
    if not annotated <= kept_set:
        fail(f"{len(annotated - kept_set)} annotated cells fail the marker-count filter")
    absorbed = kept_set - annotated
    both_kept = pairs[pairs["cell_a"].isin(kept_set) & pairs["cell_b"].isin(kept_set)]
    in_a, in_b = both_kept["cell_a"].isin(annotated), both_kept["cell_b"].isin(annotated)
    if (~in_a & ~in_b).any():
        fail("a touching pair has neither nucleus in the annotation")
    merged = both_kept[in_a ^ in_b]
    plan = pd.DataFrame({"cell_id": np.where(in_a[in_a ^ in_b], merged["cell_a"], merged["cell_b"]),
                         "partner_cell_id": np.where(in_a[in_a ^ in_b], merged["cell_b"], merged["cell_a"])})
    if set(plan["partner_cell_id"]) != absorbed or plan["partner_cell_id"].duplicated().any():
        fail("the cells missing from the annotation are not exactly the partners of merged pairs")
    types = annotation.loc[plan["cell_id"]]
    if not types.isin(HEPATOCYTES).all():
        fail("a merged pair is not a hepatocyte pair")
    unmerged = both_kept[in_a & in_b]
    same = annotation.loc[unmerged["cell_a"]].to_numpy() == annotation.loc[unmerged["cell_b"]].to_numpy()
    same_hep = int((same & annotation.loc[unmerged["cell_a"]].isin(HEPATOCYTES).to_numpy()).sum())
    if same_hep:
        fail(f"{same_hep} touching same-type hepatocyte pairs were not merged; the nucleus pairs differ "
             "from the collaborator's")
    return plan, {"pairs_with_both_nuclei_kept": len(both_kept), "merged_pairs": len(plan),
                  "unmerged_pairs_different_types": len(unmerged)}


def build_cells(adata, kept: pd.Index, plan: pd.DataFrame, annotation: pd.Series):
    """Merged-pair cells first, then single cells; counts of a pair are summed."""
    import anndata as ad
    import scanpy as sc
    from scipy import sparse
    counts = adata[kept].copy()
    position = pd.Series(np.arange(counts.n_obs), index=counts.obs_names)
    X = sparse.csr_matrix(counts.X, dtype=np.float32)
    merged = X[position[plan["cell_id"]].to_numpy()] + X[position[plan["partner_cell_id"]].to_numpy()]
    single = ~counts.obs_names.isin(np.concatenate([plan["cell_id"], plan["partner_cell_id"]]))
    obs = pd.concat([counts.obs.loc[plan["cell_id"]].assign(partner_cell_id=plan["partner_cell_id"].to_numpy()),
                     counts.obs.loc[single].assign(partner_cell_id="")])
    obs["is_doublet"] = obs["partner_cell_id"] != ""
    obs["cell_type"] = annotation.loc[obs.index].to_numpy()
    cells = ad.AnnData(X=np.vstack([merged.toarray(), X[single].toarray()]), obs=obs,
                       var=pd.DataFrame(index=counts.var_names))
    if cells.n_obs != len(annotation) or not cells.obs_names.is_unique:
        fail("the merged object does not hold one row per annotated cell")
    cells.obs["merged_counts"] = cells.X.sum(axis=1)
    cells.layers["counts"] = cells.X.copy()
    assign_cores(cells.obs)
    sc.pp.normalize_total(cells)
    sc.pp.log1p(cells)
    return cells


def assign_cores(obs: pd.DataFrame) -> None:
    obs["core"], obs["sex"] = "", ""
    core = 1
    for column in range(1, len(X_LINES)):
        for row in range(1, len(Y_LINES)):
            inside = ((obs["x_centroid"] > X_LINES[column - 1]) & (obs["x_centroid"] < X_LINES[column])
                      & (obs["y_centroid"] > Y_LINES[row - 1]) & (obs["y_centroid"] < Y_LINES[row]))
            obs.loc[inside, "core"] = str(core)
            obs.loc[inside, "sex"] = SEX_OF_COLUMN[column]
            core += 1
    if (obs["core"] == "").any():
        fail(f"{(obs['core'] == '').sum()} cells fall outside the microarray grid")


def check_sex(cells) -> pd.DataFrame:
    xist = np.asarray(cells[:, "Xist"].X).ravel()
    hep = cells.obs["cell_type"].isin(HEPATOCYTES).to_numpy()
    table = (pd.DataFrame({"core": cells.obs["core"], "sex": cells.obs["sex"], "xist": xist, "detected": xist > 0})[hep]
             .groupby(["core", "sex"], observed=True)
             .agg(hepatocytes=("xist", "size"), xist_mean_log_norm=("xist", "mean"), xist_detected=("detected", "mean"))
             .reset_index())
    female, male = table[table["sex"] == "female"], table[table["sex"] == "male"]
    if len(female) != 5 or len(male) != 5 or female["xist_detected"].min() <= male["xist_detected"].max():
        fail("Xist does not separate the female cores from the male cores:\n" + table.to_string())
    return table


# ---------------------------------------------------------------- differential expression
def wilcoxon(cells, mask, groupby: str, group: str, reference: str) -> pd.DataFrame:
    import scanpy as sc
    sub = cells[np.asarray(mask)].copy()
    sub.obs[groupby] = pd.Categorical(sub.obs[groupby].astype(str))
    n = sub.obs[groupby].value_counts()
    if n.get(group, 0) == 0 or n.get(reference, 0) == 0:
        fail(f"{group} vs {reference}: a group is empty")
    sc.tl.rank_genes_groups(sub, groupby, groups=[group], reference=reference, method="wilcoxon")
    table = sc.get.rank_genes_groups_df(sub, group=group)
    return table.rename(columns={"names": "gene", "logfoldchanges": "logfc", "pvals": "p", "pvals_adj": "p_adj"}).assign(
        n_group=int(n[group]), n_reference=int(n[reference]))


def run_contrasts(cells) -> pd.DataFrame:
    obs = cells.obs
    hep = obs["cell_type"].isin(HEPATOCYTES)
    obs["doublet_state"] = np.where(obs["is_doublet"], "doublet", "singlet")
    jobs = []
    for subset in CELL_TYPES + ["all_hepatocytes"]:
        mask = hep if subset == "all_hepatocytes" else obs["cell_type"] == subset
        jobs.append(("sex", subset, "female_vs_male", mask, "sex", "female", "male"))
    for a, b in ZONE_PAIRS:
        jobs.append(("zonation", "hepatocytes", f"{a}_vs_{b}", obs["cell_type"].isin([a, b]), "cell_type", a, b))
    for sex in ["female", "male"]:
        jobs.append(("zonation_within_sex", sex, "Portal_vs_Central",
                     obs["cell_type"].isin(["Portal", "Central"]) & (obs["sex"] == sex), "cell_type", "Portal", "Central"))
    for subset in ["Central", "MidLobular", "Portal", "Other_hep", "all_hepatocytes", "all_cells"]:
        mask = {"all_hepatocytes": hep, "all_cells": pd.Series(True, index=obs.index)}.get(subset, obs["cell_type"] == subset)
        jobs.append(("merged_pair", subset, "doublet_vs_singlet", mask, "doublet_state", "doublet", "singlet"))
    out = []
    for analysis, subset, contrast, mask, groupby, group, reference in jobs:
        print(f"  {analysis}: {subset} {contrast}", flush=True)
        out.append(wilcoxon(cells, mask, groupby, group, reference).assign(analysis=analysis, subset=subset, contrast=contrast))
    columns = ["analysis", "subset", "contrast", "n_group", "n_reference", "gene", "scores", "logfc", "p", "p_adj"]
    return pd.concat(out, ignore_index=True)[columns]


# The collaborator's four workbooks, sheet by sheet in their order: (sheet, analysis, subset,
# contrast, sign of the sheet relative to that contrast). The collaborator's sex labels were
# swapped, so a sheet written for their "male" group is female_vs_male, and the "*_Sex" sheets
# (first category, their "female") are male_vs_female. The "*_Doublets" sheets of the combined workbook compare
# singlets against merged pairs. Only hepatocytes have merged pairs: the other cell types'
# "*_Doublets" sheets are placeholders (score 0, p = 1), and analysis None writes the same.
def workbook_sheets() -> dict[str, list[tuple]]:
    combined = []
    for subset in CELL_TYPES:
        combined.append((f"{subset}_Doublets", "merged_pair", subset, "doublet_vs_singlet", -1) if subset in HEPATOCYTES
                        else (f"{subset}_Doublets", None, subset, None, 1))
        combined.append((f"{subset}_Sex", "sex", subset, "female_vs_male", -1))
    combined += [("All_Hepatocytes_Doublets", "merged_pair", "all_hepatocytes", "doublet_vs_singlet", -1),
                 ("All_Hepatocytes_Sex", "sex", "all_hepatocytes", "female_vs_male", -1)]
    per_type = ["Central", "Other_hep", "Portal", "MidLobular", "Endothelial", "Stellate", "Immune", "Cholangiocyte", "Kuppfer"]
    return {
        "DGE_sex_per_celltype_results.xlsx": [(t, "sex", t, "female_vs_male", 1) for t in per_type],
        "Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx": combined,
        "DGE_hepatocytes_results.xlsx": [(f"{a}_vs_{b}", "zonation", "hepatocytes", f"{a}_vs_{b}", 1) for a, b in ZONE_PAIRS],
        "DGE_Doublets_results.xlsx": [(f"{t}_Doublets", "merged_pair", t, "doublet_vs_singlet", 1)
                                      for t in ["Central", "MidLobular", "Portal"]]
                                     + [("All_Cells_Doublets", "merged_pair", "all_cells", "doublet_vs_singlet", 1)],
    }


def section_folder(out: Path) -> Path:
    sections = json.loads(MANUSCRIPT_INDEX.read_text())["sections"]
    return out / next(s["folder"] for s in sections if s["id"] == "02")


def workbook_tree(out: Path) -> Path:
    return section_folder(out) / WORKBOOK_DIR


def sheet_table(de: pd.DataFrame, genes: list[str], analysis, subset, contrast, sign: int) -> pd.DataFrame:
    if analysis is None:
        t = pd.DataFrame({"names": genes, "scores": 0.0, "logfoldchanges": np.nan, "pvals": 1.0, "pvals_adj": 1.0})
    else:
        d = de.query("analysis == @analysis and subset == @subset and contrast == @contrast")
        t = pd.DataFrame({"names": d["gene"].to_numpy(), "scores": sign * d["scores"].to_numpy(),
                          "logfoldchanges": sign * d["logfc"].to_numpy(), "pvals": d["p"].to_numpy(),
                          "pvals_adj": d["p_adj"].to_numpy()})
        t = t.sort_values("scores", ascending=False, kind="stable")   # Scanpy's order for that comparison
    q = t["pvals_adj"]
    # As in the retained sheets: adjusted p values of 0 take 1e-10 times the smallest non-zero one.
    floor = q[q > 0].min() * 1e-10
    t["-log10(pvals_adj)"] = -np.log10(q.where(q > 0, floor))
    return t


def write_workbooks(de: pd.DataFrame, genes: list[str], tree: Path) -> None:
    tree.mkdir(parents=True, exist_ok=True)
    for workbook, sheets in workbook_sheets().items():
        with pd.ExcelWriter(tree / workbook, engine="openpyxl") as writer:
            for sheet, analysis, subset, contrast, sign in sheets:
                sheet_table(de, genes, analysis, subset, contrast, sign).to_excel(writer, sheet_name=sheet, index=False)


TABLE_S13 = "xenium/TableS13_xenium_sex_by_cell_type.xlsx"   # under the section 02 folder
TABLE_S13_SHEETS = [("All_hepatocytes", "all_hepatocytes")] + [
    (t, t) for t in ["Central", "MidLobular", "Portal", "Other_hep", "Endothelial", "Stellate", "Immune", "Cholangiocyte"]
] + [("Kupffer", "Kuppfer")]


def write_table_s13(de: pd.DataFrame, panel: pd.DataFrame, out: Path) -> tuple[Path, int, int]:
    """Table S13: female versus male in all hepatocytes and in each cell type, with the panel reason of each gene."""
    reason = panel.set_index("Gene")["Reason"]
    sheets, sizes = {}, []
    for sheet, subset in TABLE_S13_SHEETS:
        d = de.query("analysis == 'sex' and subset == @subset and contrast == 'female_vs_male'")
        if len(d) != len(reason):
            fail(f"Table S13 {sheet}: {len(d)} genes, not {len(reason)}")
        t = pd.DataFrame({"gene": d["gene"].to_numpy(), "panel_reason": reason.reindex(d["gene"]).to_numpy(),
                          "log2FC_female_vs_male": d["logfc"].to_numpy(), "wilcoxon_score": d["scores"].to_numpy(),
                          "p": d["p"].to_numpy(), "adjusted_p": d["p_adj"].to_numpy()})
        t["gonad_biased_panel_gene"] = t["panel_reason"] == "gdg"
        t["significant_adjusted_p_005"] = t["adjusted_p"] < ALPHA
        sheets[sheet] = t.sort_values("wilcoxon_score", ascending=False, kind="stable")
        sizes.append((sheet, int(d["n_group"].iloc[0]), int(d["n_reference"].iloc[0])))
    hep = sheets["All_hepatocytes"]
    gdg = hep[hep["gonad_biased_panel_gene"]]
    n_gdg, n_sig = len(gdg), int(gdg["significant_adjusted_p_005"].sum())
    readme = pd.DataFrame({"Table S13": [
        "Xenium spatial transcriptomics of wild-type liver: female versus male cells, in all hepatocytes and in each cell type.",
        "Data: BioImage Archive S-BIAD3448 (five female and five male cores on one tissue microarray). Produced by "
        "scripts/workflows/10_xenium_analysis.py.",
        "Test: two-sided Wilcoxon rank-sum test per gene on normalised, log-transformed counts (Scanpy 1.9.8), "
        "Benjamini-Hochberg adjustment within each sheet. Merged binucleated hepatocytes count as one cell.",
        "log2FC_female_vs_male > 0: higher in female cells. wilcoxon_score: Scanpy's z score, same sign.",
        "panel_reason: why the gene is on the panel (gdg = gonad-biased in FCG sci-RNA-seq; xci = X inactivation; "
        "otherwise a cell-type marker). gonad_biased_panel_gene marks the gdg genes.",
        f"All_hepatocytes: {n_sig} of {n_gdg} gonad-biased panel genes have adjusted p < 0.05.",
    ] + [f"{sheet}: {f:,} female and {m:,} male cells" for sheet, f, m in sizes]})
    path = section_folder(out) / TABLE_S13
    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        readme.to_excel(writer, sheet_name="README", index=False)
        for sheet, table in sheets.items():
            table.to_excel(writer, sheet_name=sheet, index=False)
    return path, n_gdg, n_sig


def compare_workbooks(tree: Path) -> pd.DataFrame:
    """Every rerun sheet against the retained sheet of the same name."""
    import openpyxl
    report = []
    for workbook, sheets in workbook_sheets().items():
        retained_names = openpyxl.load_workbook(RETAINED / workbook, read_only=True).sheetnames
        if retained_names != [s[0] for s in sheets]:
            fail(f"{workbook}: the retained sheets are not {[s[0] for s in sheets]}")
        for sheet, analysis, subset, contrast, sign in sheets:
            old = pd.read_excel(RETAINED / workbook, sheet_name=sheet).set_index("names")
            new = pd.read_excel(tree / workbook, sheet_name=sheet).set_index("names")
            row = {"workbook": workbook, "sheet": sheet, "analysis": analysis or "placeholder", "subset": subset,
                   "contrast": contrast or "", "sheet_sign": sign, "genes_retained": len(old), "genes_rerun": len(new),
                   "genes_shared": int(old.index.isin(new.index).sum())}
            joined = old.join(new, rsuffix="_rerun", how="outer")
            for column in ["scores", "logfoldchanges", "pvals", "pvals_adj", "-log10(pvals_adj)"]:
                a, b = joined[column], joined[f"{column}_rerun"]
                same_missing = a.isna() == b.isna()
                diff = (a - b).abs().where(~(a.isna() & b.isna()), 0.0)
                row[f"max_abs_diff_{column}"] = float(diff.max()) if same_missing.all() else float("inf")
            row["same_calls_padj_005"] = bool(((joined["pvals_adj"] < ALPHA) == (joined["pvals_adj_rerun"] < ALPHA)).all())
            # Informational: one retained sheet (Kuppfer, per-cell-type workbook) was re-sorted after export,
            # and ties (placeholder sheets) have no defined order.
            row["same_gene_order"] = bool(list(old.index) == list(new.index))
            # Tolerances: the scores were stored in single precision, and summing in a different cell
            # order moves tied ranks by about 1e-4.
            row["status"] = ("reproduced" if row["genes_shared"] == len(old) == len(new) and row["same_calls_padj_005"]
                             and row["max_abs_diff_scores"] < 1e-2 and row["max_abs_diff_logfoldchanges"] < 1e-5
                             and row["max_abs_diff_pvals_adj"] < 1e-3 and row["max_abs_diff_-log10(pvals_adj)"] < 0.1
                             else "DIFFERS")
            report.append(row)
    return pd.DataFrame(report)


def manuscript_statistics(cells, de: pd.DataFrame, panel: pd.DataFrame, pairs_stats: dict, merge_stats: dict) -> pd.DataFrame:
    gdg = set(panel.loc[panel["Reason"] == "gdg", "Gene"])
    sex = de.query("analysis == 'sex' and subset == 'all_hepatocytes'").set_index("gene").loc[sorted(gdg)]
    zone = de.query("analysis == 'zonation' and contrast == 'Portal_vs_Central'").set_index("gene").loc[sorted(gdg)]
    sig = sex["p_adj"] < ALPHA
    shown = sig & (sex["logfc"].abs() > DISPLAY_LOGFC)
    both = (sex["logfc"].abs() > DISPLAY_LOGFC) & (zone["logfc"].abs() > DISPLAY_LOGFC)
    obs = cells.obs
    rows = [("cells", "cells after merging nucleus pairs", obs.shape[0], ""),
            ("cells", "merged hepatocyte nucleus pairs", int(obs["is_doublet"].sum()), ""),
            ("cells", "female cells", int((obs["sex"] == "female").sum()), ""),
            ("cells", "male cells", int((obs["sex"] == "male").sum()), ""),
            ("cells", "hepatocytes", int(obs["cell_type"].isin(HEPATOCYTES).sum()), "")]
    rows += [("nuclei", k, v, "") for k, v in {**pairs_stats, **merge_stats}.items()]
    rows += [("Figure 2D", "gonad-biased panel genes", len(gdg), ""),
             ("Figure 2D", "sex-biased in hepatocytes, adjusted p < 0.05", int(sig.sum()),
              "not significant: " + ", ".join(sorted(sex.index[~sig]))),
             ("Figure 2D", "also |logFC| > 0.5 (highlighted)", int(shown.sum()), ""),
             ("Figure 2D", "female-biased among highlighted", int((shown & (sex["logfc"] > 0)).sum()), ""),
             ("Figure 2D", "male-biased among highlighted", int((shown & (sex["logfc"] < 0)).sum()), ""),
             ("Figure 4A", "|logFC| > 0.5 for both sex and portal vs central", int(both.sum()), "")]
    for gene in ["Aox3", "Cyp2c38", "C9"]:
        for subset in ["female", "male"]:
            r = de.query("analysis == 'zonation_within_sex' and subset == @subset and gene == @gene").iloc[0]
            rows.append(("Figure 4E" if gene == "Aox3" else "Figure S13F" if gene == "Cyp2c38" else "Figure S13E", f"{gene} portal vs central, {subset}",
                         round(float(r["logfc"]), 3), f"adjusted p = {r['p_adj']:.3g}"))
    return pd.DataFrame(rows, columns=["item", "statistic", "value", "note"])


def core_level_control(cells, de: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    """Female versus male hepatocytes with the core as the replicate.

    Counts are summed over the hepatocytes of each core and expressed as log2(per 10,000 panel counts + 0.1).
    Two-sided Welch t-test, five female against five male cores; Benjamini-Hochberg over all panel genes.
    """
    from scipy.stats import ttest_ind
    from statsmodels.stats.multitest import multipletests
    hep = cells.obs["cell_type"].isin(HEPATOCYTES).to_numpy()
    counts = pd.DataFrame(np.asarray(cells.layers["counts"][hep], dtype=np.float64), columns=cells.var_names)
    core = cells.obs["core"].to_numpy()[hep]
    sums = counts.groupby(core).sum()
    sex = cells.obs.groupby("core", observed=True)["sex"].first().loc[sums.index]
    level = np.log2(sums.div(sums.sum(axis=1), axis=0) * 1e4 + 0.1)
    female, male = level[sex == "female"], level[sex == "male"]
    if len(female) != 5 or len(male) != 5:
        fail(f"the core-level control needs five cores per sex, not {len(female)} and {len(male)}")
    cell_level = de.query("analysis == 'sex' and subset == 'all_hepatocytes'").set_index("gene").loc[level.columns]
    p = ttest_ind(female, male, equal_var=False).pvalue
    table = pd.DataFrame({
        "gene": level.columns, "panel_reason": panel.set_index("Gene")["Reason"].reindex(level.columns).to_numpy(),
        "female_cores": len(female), "male_cores": len(male),
        "mean_log2_female": female.mean().to_numpy(), "mean_log2_male": male.mean().to_numpy(),
        "log2FC_female_vs_male_cores": (female.mean() - male.mean()).to_numpy(), "p_cores": p,
        "adjusted_p_cores": multipletests(p, method="fdr_bh")[1],
        "no_overlap_between_sexes": ((female.min() > male.max()) | (female.max() < male.min())).to_numpy(),
        "log2FC_female_vs_male_cells": cell_level["logfc"].to_numpy(), "adjusted_p_cells": cell_level["p_adj"].to_numpy()})
    table["same_direction"] = np.sign(table["log2FC_female_vs_male_cores"]) == np.sign(table["log2FC_female_vs_male_cells"])
    return table.sort_values("gene", kind="stable")


# ---------------------------------------------------------------- main
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--fetch", type=Path)
    parser.add_argument("--bundle", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    if not SNAPSHOT.exists():
        fail("run from the repository root")
    if args.fetch:
        fetch(args.fetch)
        return
    if not args.bundle:
        parser.error("--bundle (or --fetch) is required")
    check_repository_inputs()
    if args.validate_only:
        check_bundle(args.bundle, ANALYSIS_FILES, hash_files=False)
        check_environment()
        print("Workflow 10: inputs and environment are in place (nothing written)")
        return
    if not args.output:
        parser.error("--output is required")
    if args.output.exists() and any(args.output.iterdir()):
        fail(f"{args.output} is not empty; give a fresh directory")
    check_environment()
    started = time.time()
    digests = check_bundle(args.bundle, ANALYSIS_FILES, hash_files=True)
    out = args.output
    (out / "checks").mkdir(parents=True, exist_ok=True)

    panel = pd.read_csv(PANEL)
    annotation = pd.read_csv(ANNOTATION, index_col="cell_id")["group"]
    print("loading counts", flush=True)
    adata = load_counts(args.bundle)
    kept = marker_filtered_cells(adata, marker_genes(panel))
    print(f"{adata.n_obs:,} cells, {len(kept):,} with >= {MIN_MARKER_COUNTS} marker counts; finding touching nuclei", flush=True)
    pairs, pair_stats = touching_nucleus_pairs(args.bundle)
    plan, merge_stats = merge_plan(kept, pairs, annotation)
    cells = build_cells(adata, kept, plan, annotation)
    pair_stats = {"cells_in_bundle": adata.n_obs, "cells_with_marker_counts": len(kept), **pair_stats}
    sex_check = check_sex(cells)
    sex_check.to_csv(out / "checks" / "sex_by_core_xist.csv", index=False)

    obs = cells.obs
    obs[["partner_cell_id", "is_doublet", "cell_type", "core", "sex", "x_centroid", "y_centroid", "merged_counts"]] \
        .rename_axis("cell_id").to_csv(out / "xenium_cells.csv.gz")
    print("running contrasts", flush=True)
    de = run_contrasts(cells)
    de.to_csv(out / "xenium_differential_expression.csv.gz", index=False)
    tree = workbook_tree(out)
    write_workbooks(de, list(cells.var_names), tree)
    check = compare_workbooks(tree)
    check.to_csv(out / "checks" / "retained_workbooks_vs_rerun.csv", index=False)
    stats = manuscript_statistics(cells, de, panel, pair_stats, merge_stats)
    stats.to_csv(out / "xenium_manuscript_statistics.csv", index=False)
    table_s13, n_gdg, n_sig = write_table_s13(de, panel, out)
    expected = stats.set_index("statistic")["value"]
    if (n_gdg, n_sig) != (expected["gonad-biased panel genes"], expected["sex-biased in hepatocytes, adjusted p < 0.05"]):
        fail(f"{table_s13}: {n_sig} of {n_gdg} gdg genes significant, which disagrees with the statistics")
    control = core_level_control(cells, de, panel)
    control.to_csv(out / "checks" / "sex_by_core_level_control.csv", index=False)
    gdg = control[control["panel_reason"] == "gdg"]
    by_cell = gdg["adjusted_p_cells"] < ALPHA
    print(f"core-level control: {(gdg['adjusted_p_cores'] < ALPHA).sum()} of {len(gdg)} gdg genes have adjusted p < {ALPHA} with the "
          f"core as the replicate; {gdg.loc[by_cell, 'same_direction'].sum()} of the {by_cell.sum()} cell-level genes keep their direction")

    import resource
    import scanpy, anndata, shapely, scipy, statsmodels
    (out / "run_info.json").write_text(json.dumps({
        "workflow": "10", "accession": ACCESSION, "inputs_sha256": digests,
        "annotation_sha256": sha256(ANNOTATION), "panel_sha256": sha256(PANEL),
        "seconds": round(time.time() - started), "peak_memory_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20, 1),
        "versions": {"python": sys.version.split()[0], "scanpy": scanpy.__version__, "anndata": anndata.__version__,
                     "shapely": shapely.__version__, "geos": shapely.geos_version_string, "scipy": scipy.__version__,
                     "statsmodels": statsmodels.__version__, "numpy": np.__version__, "pandas": pd.__version__}}, indent=2) + "\n")
    print(stats.to_string(index=False))
    print(check[["workbook", "sheet", "status"]].to_string(index=False))
    if (check["status"] != "reproduced").any():
        fail("some retained sheets differ from the rerun; see checks/retained_workbooks_vs_rerun.csv")
    print(f"Workflow 10: done, {out}")
    print(f"Figures 2D and 4A: Rscript scripts/reports/render_saved_manuscript_panels.R --input-root={out} "
          f"--panels=2D,xenium_sex_against_zonation --output=FRESH_DIR")


if __name__ == "__main__":
    main()
