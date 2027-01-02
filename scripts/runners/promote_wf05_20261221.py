#!/usr/bin/env python3
"""21 Dec 2026, task 30: promote a Workflow 05 run directory into results/current/05_....

Workflow 05 writes a fresh run (fcg05/, comparisons/, inputs/, runtime/) but the release keeps
renamed copies the workflow does not write itself:
  fcg05/panel_source_data/Fig5C_*.csv          <- the run's Fig5C_*_old_vs_new.csv
  supplementary_tables/TableS13_selected_zonation_genes.csv <- fcg05/sex_specific_zonation_genes_summary.csv
  supplementary_tables/TableS13_all_gene_t_statistics.csv   <- fcg05/t_table_zonation.csv
  supplementary_tables/TableS14_cormat_*_full_{ATT,SIF}.csv <- fcg05/networks/cormat_*_full_*.csv
  supplementary_tables/TableS14_current_thresholded_zonal_network.csv
      <- the four thresholded fcg05/networks/cormat_*_SIF.csv in long form, node types from *_ATT.csv
Every other file the run and the release have in common is copied over. Release files the run
does not have (fcg07/, hormone_zonation/, sorted_zone_association/: other workflows) are untouched.

Usage: promote_wf05_20261221.py RUN_DIR [--release DIR] [--check-s14-only]
  --check-s14-only  rebuild Table S14 from the release's own networks and compare with the
                    release's Table S14, writing nothing (validates the builder).
"""
import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RELEASE = Path("results/current/05_sex_polarised_zonation_gene_lipid_interactions")
# order as in the published Table S14
NETWORKS = [
    ("F_PC", "OPC", "Female", "Ovaries", "Pericentral", "PC", "cormat_ova_central"),
    ("F_PP", "OPP", "Female", "Ovaries", "Periportal", "PP", "cormat_Ovaries_portal"),
    ("M_PC", "TPC", "Male", "Testes", "Pericentral", "PC", "cormat_testes_central"),
    ("M_PP", "TPP", "Male", "Testes", "Periportal", "PP", "cormat_testes_portal"),
]


def build_s14(net_dir: Path) -> pd.DataFrame:
    parts = []
    for perm, cat, sex, gonad, zone, za, stem in NETWORKS:
        sif = pd.read_csv(net_dir / f"{stem}_SIF.csv")
        att = pd.read_csv(net_dir / f"{stem}_ATT.csv")
        types = dict(zip(att.iloc[:, 0], att["type"]))
        # the published testes-central ATT lacks 46 of its SIF lipids; lipid names carry a
        # bracket, gene and TF symbols never do
        for node in set(sif["node1"]) | set(sif["node2"]):
            if node not in types and "(" in node:
                types[node] = "lipid"
        d = pd.DataFrame({
            "permutation": perm, "category": cat, "sex": sex, "gonad": gonad, "zone": zone,
            "zone_abbrev": za, "network_version": "standard_zonal_network",
            "source_sif_file": f"{stem}_SIF.csv",
            "node1": sif["node1"], "node1_type": sif["node1"].map(types),
            "node2": sif["node2"], "node2_type": sif["node2"].map(types)})
        if d[["node1_type", "node2_type"]].isna().any().any():
            sys.exit(f"{stem}: SIF nodes missing from ATT")
        # the published table has two edge classes only: an edge to a lipid is gene_lipid (its
        # gene end typed gene even when that gene is a TF), every other edge is TF_gene (TF-TF
        # edges included)
        to_lipid = d["node2_type"].eq("lipid")
        d["node1_type"] = np.where(to_lipid, "gene", "TF")
        d["node2_type"] = np.where(to_lipid, "lipid", "gene")
        d["edge_type"] = d["node1_type"] + "_" + d["node2_type"]
        d["edge_direction_type"] = d["node1_type"] + "_to_" + d["node2_type"]
        d["correlation"] = sif["weight"]
        d["abs_correlation"] = sif["weight"].abs()
        d["correlation_sign"] = np.where(sif["weight"] > 0, "positive", "negative")
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--release", type=Path, default=RELEASE)
    ap.add_argument("--check-s14-only", action="store_true")
    a = ap.parse_args()
    rel, run = a.release, a.run_dir
    sup = rel / "supplementary_tables"

    if a.check_s14_only:
        ref = pd.read_csv(sup / "TableS14_current_thresholded_zonal_network.csv")
        new = build_s14(rel / "fcg05/networks")
        same_shape = ref.shape == new.shape and list(ref.columns) == list(new.columns)
        txt = [c for c in ref.columns if ref[c].dtype == object]
        ok = same_shape and ref[txt].equals(new[txt]) and np.allclose(
            ref["correlation"], new["correlation"], atol=1e-12)
        print(f"rebuild {new.shape} vs release {ref.shape}: {'IDENTICAL' if ok else 'DIFFERENT'}")
        sys.exit(0 if ok else 1)

    n = 0
    for f in sorted(p for p in run.rglob("*") if p.is_file()):
        r = f.relative_to(run)
        if (rel / r).is_file():
            shutil.copy2(f, rel / r)
            n += 1
    if n == 0:
        sys.exit(f"nothing promoted: no file in {run} matches {rel}")
    print(f"copied {n} files present in both trees")
    psd = run / "fcg05/panel_source_data"
    for stem in ("Fig5C_faithful_butterfly_proportions", "Fig5C_lipid_species_membership"):
        shutil.copy2(psd / f"{stem}_old_vs_new.csv", rel / "fcg05/panel_source_data" / f"{stem}.csv")
    shutil.copy2(run / "fcg05/sex_specific_zonation_genes_summary.csv",
                 sup / "TableS13_selected_zonation_genes.csv")
    shutil.copy2(run / "fcg05/t_table_zonation.csv", sup / "TableS13_all_gene_t_statistics.csv")
    for stem in [s[-1] for s in NETWORKS]:
        name = stem.replace("cormat_", "")
        for kind in ("ATT", "SIF"):
            shutil.copy2(run / f"fcg05/networks/{stem}_full_{kind}.csv",
                         sup / f"TableS14_cormat_{name}_full_{kind}.csv")
    s14 = build_s14(run / "fcg05/networks")
    s14.to_csv(sup / "TableS14_current_thresholded_zonal_network.csv", index=False)
    print(f"Table S13 genes: {len(pd.read_csv(sup / 'TableS13_selected_zonation_genes.csv'))}; "
          f"Table S14 edges: {len(s14)}")


if __name__ == "__main__":
    main()
