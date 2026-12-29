"""Aox3 zonation in each Xenium core, for Figure 5D's plot.

Figure 5D shows that Aox3 is pericentral in females and periportal in males. The images show it; this
writes the numbers behind the plot beside them, with the ten cores of the microarray as the replicates:

  results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/aox3_zonation_by_core.csv

  python -s scripts/core/xenium/aox3_zonation_by_core.py --bundle=DIR [--output=FILE]

The cells are built by Workflow 10's own code - the same marker filter, the same touching-nucleus merge,
the same core grid, the same total-count normalisation and log1p - so the per-core means cannot drift from
the published within-sex contrasts. Nothing here re-does the differential expression: the script asserts
that the Wilcoxon Portal vs Central logFC it recomputes within each sex still matches the two values in
xenium_manuscript_statistics.csv (female -1.729, male +0.651), and then writes per-core means.

Environment: scripts/core/xenium/environment.yml. Runtime is a few minutes, almost all of it the
nucleus-pair search; a redraw of the panel does not need this script, only the committed CSV.
"""
import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
GENE = "Aox3"
ZONES = ["Central", "Portal"]
PUBLISHED = REPO / "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/xenium_manuscript_statistics.csv"
OUTPUT = PUBLISHED.parent / "aox3_zonation_by_core.csv"


def workflow10():
    """Workflow 10 as a module, so that this script cannot build the cells differently."""
    path = REPO / "scripts/workflows/10_xenium_analysis.py"
    spec = importlib.util.spec_from_file_location("xenium_workflow10", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    w = workflow10()
    panel = pd.read_csv(REPO / w.PANEL)
    if GENE not in set(panel["Gene"]):
        sys.exit(f"{GENE} is not on the Xenium panel")
    annotation = pd.read_csv(REPO / w.ANNOTATION, index_col="cell_id")["group"]
    adata = w.load_counts(args.bundle)
    kept = w.marker_filtered_cells(adata, w.marker_genes(panel))
    pairs, _ = w.touching_nucleus_pairs(args.bundle)
    plan, _ = w.merge_plan(kept, pairs, annotation)
    cells = w.build_cells(adata, kept, plan, annotation)
    w.check_sex(cells)                       # the Xist separation of the two slide columns

    # The published within-sex contrast, recomputed on these cells: the panel's claim in one number a sex.
    published = pd.read_csv(PUBLISHED)
    published = published[published["statistic"].str.startswith(f"{GENE} portal vs central")]
    recomputed = {}
    for sex in ("female", "male"):
        mask = cells.obs["cell_type"].isin(ZONES) & (cells.obs["sex"] == sex)
        table = w.wilcoxon(cells, mask, "cell_type", "Portal", "Central").set_index("gene")
        recomputed[sex] = float(table.loc[GENE, "logfc"])
        want = float(published.loc[published["statistic"] == f"{GENE} portal vs central, {sex}", "value"].iloc[0])
        assert abs(recomputed[sex] - want) < 5e-4, \
            f"{GENE} portal vs central in {sex}: {recomputed[sex]:.4f}, not the published {want}"
    assert recomputed["female"] < 0 < recomputed["male"], \
        f"{GENE} is no longer pericentral in females and periportal in males: {recomputed}"

    hep = cells.obs["cell_type"].isin(ZONES)
    frame = pd.DataFrame({"core": cells.obs["core"], "sex": cells.obs["sex"],
                          "zone": cells.obs["cell_type"].astype(str),
                          "expression": np.asarray(cells[:, GENE].X).ravel()})[np.asarray(hep)]
    by_core = (frame.groupby(["sex", "core", "zone"], observed=True)["expression"]
               .agg(cells="size", mean_log_normalised="mean").reset_index())
    wide = by_core.pivot(index=["sex", "core"], columns="zone", values="mean_log_normalised")
    wide["portal_minus_central"] = wide["Portal"] - wide["Central"]
    out = by_core.merge(wide["portal_minus_central"].reset_index(), on=["sex", "core"])
    out["gene"] = GENE
    out = out[["gene", "sex", "core", "zone", "cells", "mean_log_normalised", "portal_minus_central"]]
    out = out.sort_values(["sex", "core", "zone"]).reset_index(drop=True)
    assert len(out) == 20 and out["cells"].min() > 100, "the ten cores do not each have both zones"
    difference = wide["portal_minus_central"].reset_index()
    female = difference.loc[difference["sex"] == "female", "portal_minus_central"]
    male = difference.loc[difference["sex"] == "male", "portal_minus_central"]
    assert len(female) == len(male) == 5, "the microarray is not five cores a sex"
    assert female.max() < 0 < male.min(), \
        "Portal minus Central does not separate the five female cores from the five male cores"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    print(out.to_string(index=False))
    print(f"\nWilcoxon Portal vs Central: female {recomputed['female']:.4f}, male {recomputed['male']:.4f}")
    print(f"per-core Portal - Central: female {female.mean():.4f} ({female.min():.4f} to {female.max():.4f}), "
          f"male {male.mean():.4f} ({male.min():.4f} to {male.max():.4f})")
    print(f"written: {args.output}")


if __name__ == "__main__":
    main()
