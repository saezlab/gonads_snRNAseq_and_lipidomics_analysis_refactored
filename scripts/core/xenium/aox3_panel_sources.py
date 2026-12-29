"""The two sources Figure 5D needs: Aox3 zonation per Xenium core, and the fields its images show.

Figure 5D shows that Aox3 is pericentral in females and periportal in males. This writes both the
numbers behind the plot and the two image fields, neither of them chosen by eye:

  results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/aox3_zonation_by_core.csv
      per core and zone: cells, mean log-normalised Aox3, and Portal minus Central
  data/Xenium/image_panels/panel_data/aox3_fields.csv
      the square field each sex's image is cropped to, picked as the window of the Aox3 density
      export that holds the most of both zones, with the cell counts and means that justify it
  data/Xenium/image_panels/panel_data/aox3_field_cells.csv.gz
      the pericentral and periportal cells inside those two fields, which the panel draws over the
      density so that the reader can see WHICH cells the signal sits on. A 340 um square of a 10 um
      density map is 34 bins across and reads as speckle without them.

  python -s scripts/core/xenium/aox3_panel_sources.py --bundle=DIR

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
PANEL_DATA = REPO / "data/Xenium/image_panels/panel_data"
FIELDS = PANEL_DATA / "aox3_fields.csv"
FIELD_CELLS = PANEL_DATA / "aox3_field_cells.csv.gz"
# The image fields. 340 um square is well inside the 419 x 203 um the Cyp2c38 tiles of Figure 5D showed
# until today (James, 29 December 2026: the Aox3 images are to be "cropped more than current ones"), and
# still wide enough for a central vein and a portal tract of the same lobule to stand in one tile.
FIELD_UM = 340.0
FIELD_STEP_UM = 20.0
MIN_ZONE_CELLS = 40
EXPORTS = {"female": "20260520/female_aox3_viridisdensity", "male": "20260520/male_aox3_viridisdensity"}
# The S17C fields, which are the parts of the two cores the exports show clear of their furniture.
SEARCH = {"male": (2344.0, 1236.0, 1131.0, 1580.0), "female": (8312.0, 1236.0, 1131.0, 1580.0)}


def choose_field(obs, sex, expression):
    """The window of a core holding the most of both zones; the tile is the image's own evidence."""
    x0, y0, w, h = SEARCH[sex]
    here = obs[(obs["sex"] == sex) & obs["cell_type"].isin(ZONES)].copy()
    here["expression"] = expression[here.index]
    starts = lambda a, span: np.arange(a, a + span - FIELD_UM + 1e-9, FIELD_STEP_UM)
    best = None
    for fx in starts(x0, w):
        column = here[here["x_centroid"].between(fx, fx + FIELD_UM)]
        for fy in starts(y0, h):
            window = column[column["y_centroid"].between(fy, fy + FIELD_UM)]
            counts = window["cell_type"].value_counts()
            n_central, n_portal = int(counts.get("Central", 0)), int(counts.get("Portal", 0))
            if min(n_central, n_portal) < MIN_ZONE_CELLS:
                continue
            means = window.groupby("cell_type", observed=True)["expression"].mean()
            difference = float(means["Portal"] - means["Central"])
            if (difference < 0) != (sex == "female"):
                continue                      # the window must show the core's own direction, not against it
            score = min(n_central, n_portal)
            if best is None or score > best["score"]:
                best = {"sex": sex, "export": EXPORTS[sex], "x_um": fx, "y_um": fy, "width_um": FIELD_UM,
                        "height_um": FIELD_UM, "central_cells": n_central, "portal_cells": n_portal,
                        "central_mean_log_normalised": float(means["Central"]),
                        "portal_mean_log_normalised": float(means["Portal"]),
                        "portal_minus_central": difference, "score": score}
    assert best is not None, f"no {sex} window holds {MIN_ZONE_CELLS} cells of both zones in the core's direction"
    return best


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

    expression = pd.Series(np.asarray(cells[:, GENE].X).ravel(), index=cells.obs_names)
    fields = pd.DataFrame([choose_field(cells.obs, sex, expression) for sex in ("female", "male")])
    fields = fields.drop(columns="score")
    assert (fields.loc[fields["sex"] == "female", "portal_minus_central"] < 0).all(), \
        "the female field does not show Aox3 pericentral"
    assert (fields.loc[fields["sex"] == "male", "portal_minus_central"] > 0).all(), \
        "the male field does not show Aox3 periportal"
    FIELDS.parent.mkdir(parents=True, exist_ok=True)
    fields.round(4).to_csv(FIELDS, index=False)
    print("\n" + fields.to_string(index=False))

    inside = []
    for _, r in fields.iterrows():
        cells_here = cells.obs[(cells.obs["sex"] == r["sex"]) & cells.obs["cell_type"].isin(ZONES)]
        cells_here = cells_here[cells_here["x_centroid"].between(r["x_um"], r["x_um"] + r["width_um"])
                                & cells_here["y_centroid"].between(r["y_um"], r["y_um"] + r["height_um"])]
        inside.append(pd.DataFrame({"sex": r["sex"], "zone": cells_here["cell_type"].astype(str),
                                    "x_um": cells_here["x_centroid"].round(2),
                                    "y_um": cells_here["y_centroid"].round(2),
                                    "expression": expression[cells_here.index].round(4)}))
    inside = pd.concat(inside, ignore_index=True)
    counted = inside.groupby(["sex", "zone"], observed=True).size()
    assert (counted == fields.set_index("sex")[["central_cells", "portal_cells"]]
            .rename(columns={"central_cells": "Central", "portal_cells": "Portal"})
            .stack()).all(), "the cells written out are not the cells the field was chosen on"
    inside.to_csv(FIELD_CELLS, index=False)
    print(f"written: {FIELD_CELLS} ({len(inside)} cells)")
    print(f"\nWilcoxon Portal vs Central: female {recomputed['female']:.4f}, male {recomputed['male']:.4f}")
    print(f"per-core Portal - Central: female {female.mean():.4f} ({female.min():.4f} to {female.max():.4f}), "
          f"male {male.mean():.4f} ({male.min():.4f} to {male.max():.4f})")
    print(f"written: {args.output}")


if __name__ == "__main__":
    main()
