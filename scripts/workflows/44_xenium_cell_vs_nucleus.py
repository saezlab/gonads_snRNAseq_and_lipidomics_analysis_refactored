#!/usr/bin/env python3
"""Workflow 44: the pericentral share of Xenium hepatocytes counted as CELLS and as NUCLEI.

Goldfarb et al. 2022 (Endocrinology 163(7):bqac059) report the same direction we do and
offer an alternative reading of it in their Discussion: binucleated hepatocytes are more
prevalent in female liver and "would consequently increase pericentral nuclei counts in
females". The argument only works because single-NUCLEUS counting lets one binucleated cell
contribute two counts. This workflow measures how large that effect actually is, using the
one assay in the paper that resolves cells rather than nuclei.

The Xenium run of Workflow 10 merges touching nuclei of the same hepatocyte type into one
cell, so the same hepatocytes can be counted both ways from one object:
  CELLS   - a binucleated hepatocyte contributes one count;
  NUCLEI  - it contributes two.
The difference between the two is the direct estimate of how much binucleation inflates a
nucleus-based proportion, and in which direction.

Two definitions of a binucleated cell are run side by side, because their agreement is part
of the evidence:
  published  the merge Workflow 10 applies: a candidate pair whose two nuclei carry the
             SAME hepatocyte annotation (14,694 pairs). Under-inclusive - a genuinely
             binucleated cell whose two nuclei were given different zone calls is not
             merged.
  candidate  every component of exactly two touching nuclei with both nuclei annotated
             (38,003 pairs), whatever their cell types. Over-inclusive - neighbouring
             cells of different types are counted in.
A nucleus in a pair carries cell weight 0.5, so a pair is one cell and a mixed-type pair
votes half to each type; the nucleus weighting is 1 throughout.

THE REPLICATE UNIT IS THE MOUSE, never the cell. The microarray carries one liver core per
mouse, so the core is the replicate: five female and five male wild-type C57BL/6J mice.
Treating nuclei as replicates is the flaw this workflow exists to test, so every contrast
is computed per core first and compared across the ten cores.

COHORT. These are 10 wild-type mice, NOT the 43 Four Core Genotypes mice of Figure S14G, and
sex here confounds gonadal with chromosomal sex. Nothing here is a re-analysis of Figure S14G.

Second step, written to the same place: an audit of the genes the Xenium zonation call
rests on. The call is a Leiden clustering of the panel genes that are neither gonad-biased
(gdg) nor X-inactivation (xci), hand-mapped to cell types - a panel-design category filter,
never a test of whether the retained markers are themselves sex-biased. The audit tests
them against the Workflow 02 hepatocyte Testes-vs-Ovaries fit, the criterion Workflow 29
used, and reports which of them are among the markers that compromised the snRNA-seq
zonation score.

Run from the repository root, in the environment of scripts/core/xenium/environment.yml:
  python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=DIR --validate-only
  python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=DIR --output=results/runs/workflow44_DATE
  python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=DIR --output=DIR2 --promote

--bundle is the S-BIAD3448 bundle Workflow 10 reads; fetch it with
  python -s scripts/workflows/10_xenium_analysis.py --fetch=DIR
--promote copies the tables into
results/current/04_pericentral_and_periportal_hepatocyte_bias/xenium_cell_vs_nucleus/.

The geometry is not reimplemented here: touching_nucleus_pairs() and merge_plan() are
imported from Workflow 10 so that the two workflows cannot drift apart.

Plan: docs/workflow_plans/44_xenium_cell_vs_nucleus.md
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

WF10_PATH = Path("scripts/workflows/10_xenium_analysis.py")
WF02_TTOP = Path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv")
WF29_MARKERS = Path("results/current/04_pericentral_and_periportal_hepatocyte_bias/"
                    "zonation_sex_neutral_markers/tables/marker_sets.csv")
PUBLISHED = Path("results/current/04_pericentral_and_periportal_hepatocyte_bias/xenium_cell_vs_nucleus")

HEPATOCYTES = ["Central", "MidLobular", "Portal", "Other_hep"]
PERICENTRAL = "Central"
PERIPORTAL = "Portal"
ALPHA = 0.05
POWER = 0.80
ZONATION_LOGFC = 0.5        # marker audit: Portal minus Central, mean log1p normalised counts
ZONATION_EXPRESSION = 0.5   # marker audit: the higher of the two zone means
EXPECTED_ZONATION_MARKERS = ["Cyp2e1", "Cyp2f2", "Gls2", "Glul", "Hal", "Igfbp2", "Sds"]

# Counts of the published Workflow 10 run. A data or rule change must fail here, loudly,
# rather than move a number the manuscript quotes.
EXPECTED_COUNTS = {
    "nuclei": 253169,
    "artefact_nuclei": 2,
    "touching_links": 83575,
    "components_of_two": 38160,
    "cells_in_bundle": 253169,
    "cells_with_marker_counts": 252071,
    "pairs_with_both_nuclei_kept": 38003,
    "merged_pairs": 14694,
    "unmerged_pairs_different_types": 23309,
    "annotated_cells": 237377,
    "hepatocyte_cells": 138665,
    "female_cells": 129741,
    "male_cells": 107636,
}

# The values the manuscript and the reviewer letter quote, in percentage points, to 2 dp.
EXPECTED_CITED = {
    ("published", "pericentral_share_of_hepatocytes", "inflation", "difference"): -0.32,
    ("published", "pericentral_share_of_hepatocytes", "inflation", "ci_low"): -0.53,
    ("published", "pericentral_share_of_hepatocytes", "inflation", "ci_high"): -0.10,
    ("published", "pericentral_of_assigned", "inflation", "difference"): -0.90,
    ("candidate", "pericentral_share_of_hepatocytes", "inflation", "difference"): -0.12,
    ("published", "pericentral_share_of_hepatocytes", "cells", "difference"): 0.17,
    ("published", "portal_share_of_hepatocytes", "cells", "difference"): -7.42,
}
EXPECTED_ZONAL_BIAS = {"published": -8.47, "candidate": -6.15}   # paired Central - Portal, pp


def fail(message: str) -> None:
    sys.exit(f"Workflow 44: {message}")


def load_workflow_10():
    if not WF10_PATH.exists():
        fail(f"{WF10_PATH} is missing; run from the repository root")
    spec = importlib.util.spec_from_file_location("fcgl_workflow_10", WF10_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ------------------------------------------------------------------ per-nucleus table
def nucleus_table(wf10, bundle: Path) -> tuple[pd.DataFrame, dict]:
    """One row per kept nucleus: cell type, core, sex, and the pair it belongs to."""
    panel = pd.read_csv(wf10.PANEL)
    annotation = pd.read_csv(wf10.ANNOTATION, index_col="cell_id")["group"]
    adata = wf10.load_counts(bundle)
    kept = wf10.marker_filtered_cells(adata, wf10.marker_genes(panel))
    pairs, pair_stats = wf10.touching_nucleus_pairs(bundle)
    plan, merge_stats = wf10.merge_plan(kept, pairs, annotation)
    counts = {"cells_in_bundle": adata.n_obs, "cells_with_marker_counts": len(kept),
              **pair_stats, **merge_stats, "annotated_cells": len(annotation)}

    # Every candidate pair with both nuclei kept, published-merged or not.
    kept_set = set(kept)
    both = pairs[pairs["cell_a"].isin(kept_set) & pairs["cell_b"].isin(kept_set)]
    merged_of = pd.Series(plan["cell_id"].to_numpy(), index=plan["partner_cell_id"].to_numpy())

    # A nucleus is represented by the annotated cell it belongs to: itself, or, for an
    # absorbed partner, the merged cell that carries it.
    nuclei = pd.Index(sorted(kept_set))
    owner = pd.Series(nuclei, index=nuclei)
    owner.loc[merged_of.index] = merged_of.to_numpy()
    if not owner.isin(annotation.index).all():
        fail("a kept nucleus maps to no annotated cell")

    obs = adata.obs.loc[nuclei, ["x_centroid", "y_centroid"]].copy()
    wf10.assign_cores(obs)
    obs["cell_id"] = owner.to_numpy()
    obs["cell_type"] = annotation.reindex(obs["cell_id"]).to_numpy()
    obs["published_merged"] = obs.index.isin(plan["cell_id"]) | obs.index.isin(plan["partner_cell_id"])
    obs["candidate_paired"] = obs.index.isin(both["cell_a"]) | obs.index.isin(both["cell_b"])
    obs = obs.rename_axis("nucleus_id")

    # A pair must not cross the sex boundary, or the contrast itself is unsafe. Adjacent
    # cores of one column do touch across a grid line, so a few pairs straddle two cores of
    # the same sex; each nucleus stays in its own core and the count is recorded.
    if (obs["core"] == "").any():
        fail(f"{(obs['core'] == '').sum()} kept nuclei fall outside the microarray grid")
    sex_a = obs["sex"].reindex(both["cell_a"]).to_numpy()
    sex_b = obs["sex"].reindex(both["cell_b"]).to_numpy()
    if (sex_a != sex_b).any():
        fail(f"{(sex_a != sex_b).sum()} candidate pairs cross the female/male boundary")
    core_a = obs["core"].reindex(both["cell_a"]).to_numpy()
    core_b = obs["core"].reindex(both["cell_b"]).to_numpy()
    straddling = int((core_a != core_b).sum())
    if straddling > 0.005 * len(both):
        fail(f"{straddling} of {len(both)} candidate pairs straddle two cores, more than 0.5%")
    counts["candidate_pairs_straddling_cores"] = straddling
    counts["candidate_paired_nuclei"] = int(obs["candidate_paired"].sum())
    counts["published_merged_nuclei"] = int(obs["published_merged"].sum())

    cells = obs.drop_duplicates("cell_id").set_index("cell_id")
    counts["hepatocyte_cells"] = int(cells["cell_type"].isin(HEPATOCYTES).sum())
    counts["female_cells"] = int((cells["sex"] == "female").sum())
    counts["male_cells"] = int((cells["sex"] == "male").sum())
    for key, expected in EXPECTED_COUNTS.items():
        if counts.get(key) != expected:
            fail(f"{key} is {counts.get(key)}, not the published {expected}; "
                 "the inputs or the merge rule have changed")
    return obs, counts


# ------------------------------------------------------------------ measures
def weights(obs: pd.DataFrame, scheme: str) -> np.ndarray:
    """Nucleus weight 1; cell weight 0.5 for a nucleus in a pair, so a pair is one cell."""
    if scheme == "nuclei":
        return np.ones(len(obs))
    column = {"published": "published_merged", "candidate": "candidate_paired"}[scheme]
    return np.where(obs[column], 0.5, 1.0)


MEASURES = {
    "pericentral_share_of_hepatocytes": lambda w, t: w[t == PERICENTRAL].sum() / w.sum(),
    "portal_share_of_hepatocytes": lambda w, t: w[t == PERIPORTAL].sum() / w.sum(),
    "pericentral_of_assigned": (lambda w, t: w[t == PERICENTRAL].sum()
                                / (w[t == PERICENTRAL].sum() + w[t == PERIPORTAL].sum())),
}


def per_core(obs: pd.DataFrame) -> pd.DataFrame:
    hep = obs[obs["cell_type"].isin(HEPATOCYTES)]
    rows = []
    for (core, sex), g in hep.groupby(["core", "sex"]):
        t = g["cell_type"].to_numpy()
        row = dict(core=int(core), sex=sex,
                   hepatocyte_nuclei=len(g),
                   hepatocyte_cells_published=float(weights(g, "published").sum()),
                   hepatocyte_cells_candidate=float(weights(g, "candidate").sum()),
                   published_merged_pairs=int(g["published_merged"].sum() // 2),
                   candidate_pairs=int(g["candidate_paired"].sum() // 2))
        for scheme in ["nuclei", "published", "candidate"]:
            w = weights(g, scheme)
            for name, f in MEASURES.items():
                row[f"{name}__{scheme}"] = f(w, t)
        for definition in ["published", "candidate"]:
            column = {"published": "published_merged", "candidate": "candidate_paired"}[definition]
            # binucleation rate per zone, as a fraction of that zone's cells
            for zone in HEPATOCYTES:
                s = g[g["cell_type"] == zone]
                paired = int(s[column].sum()) / 2
                row[f"binucleated_rate_{zone}__{definition}"] = paired / weights(s, definition).sum()
            row[f"binucleated_rate_all__{definition}"] = (int(g[column].sum()) / 2) / weights(g, definition).sum()
            for name in MEASURES:
                row[f"{name}__inflation_{definition}"] = row[f"{name}__nuclei"] - row[f"{name}__{definition}"]
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["sex", "core"]).reset_index(drop=True)


# ------------------------------------------------------------------ statistics
def minimum_detectable(sd: float, n: int = 5) -> float:
    from scipy import stats
    from scipy.optimize import brentq
    df, ncp = 2 * n - 2, lambda d: d / (sd * np.sqrt(2 / n))
    crit = stats.t.ppf(1 - ALPHA / 2, df)
    f = lambda d: stats.nct.sf(crit, df, ncp(d)) + stats.nct.cdf(-crit, df, ncp(d)) - POWER
    return brentq(f, 1e-12, 100 * sd)


def welch(female: np.ndarray, male: np.ndarray) -> dict:
    """Female minus male, in percentage points, with a Welch t interval and an exact Wilcoxon."""
    from scipy import stats
    f, m = np.asarray(female, float) * 100, np.asarray(male, float) * 100
    vf, vm, nf, nm = f.var(ddof=1), m.var(ddof=1), len(f), len(m)
    d = f.mean() - m.mean()
    se = np.sqrt(vf / nf + vm / nm)
    df = se ** 4 / (vf ** 2 / (nf ** 2 * (nf - 1)) + vm ** 2 / (nm ** 2 * (nm - 1)))
    crit = stats.t.ppf(1 - ALPHA / 2, df)
    sd = np.sqrt(((nf - 1) * vf + (nm - 1) * vm) / (nf + nm - 2))
    return dict(n_female=nf, n_male=nm, female_mean=f.mean(), male_mean=m.mean(), difference=d,
                ci_low=d - crit * se, ci_high=d + crit * se, std_error=se, welch_df=df,
                p_welch=2 * stats.t.sf(abs(d / se), df),
                p_wilcoxon=stats.mannwhitneyu(f, m, alternative="two-sided", method="exact").pvalue,
                pooled_sd=sd, detectable_at_80pc_power=minimum_detectable(sd, nf))


def paired(values: np.ndarray) -> dict:
    """One-sample interval on a within-core difference, in percentage points."""
    from scipy import stats
    v = np.asarray(values, float) * 100
    lo, hi = stats.t.interval(1 - ALPHA, len(v) - 1, loc=v.mean(), scale=stats.sem(v))
    return dict(n=len(v), mean=v.mean(), ci_low=lo, ci_high=hi,
                p=stats.ttest_1samp(v, 0).pvalue)


def sex_tests(core_table: pd.DataFrame) -> pd.DataFrame:
    female = core_table[core_table["sex"] == "female"]
    male = core_table[core_table["sex"] == "male"]
    rows = []
    for name in MEASURES:
        for definition in ["published", "candidate"]:
            for counting, column in [("cells", f"{name}__{definition}"),
                                     ("nuclei", f"{name}__nuclei"),
                                     ("inflation", f"{name}__inflation_{definition}")]:
                rows.append(dict(definition=definition, measure=name, counting=counting,
                                 **welch(female[column], male[column])))
    for definition in ["published", "candidate"]:
        for zone in HEPATOCYTES + ["all"]:
            column = f"binucleated_rate_{zone}__{definition}"
            rows.append(dict(definition=definition, measure=f"binucleated_rate_{zone}",
                             counting="cells", **welch(female[column], male[column])))
    return pd.DataFrame(rows)


def inflation_table(core_table: pd.DataFrame) -> pd.DataFrame:
    """The headline: how much nucleus counting moves each measure, within core."""
    rows = []
    for definition in ["published", "candidate"]:
        for name in MEASURES:
            column = f"{name}__inflation_{definition}"
            rows.append(dict(definition=definition, measure=name, group="all ten cores",
                             **paired(core_table[column])))
            for sex in ["female", "male"]:
                sub = core_table[core_table["sex"] == sex]
                rows.append(dict(definition=definition, measure=name, group=sex,
                                 **paired(sub[column])))
    return pd.DataFrame(rows)


def zonal_bias(core_table: pd.DataFrame) -> pd.DataFrame:
    """Is binucleation pericentrally or periportally biased? Goldfarb needs pericentrally."""
    rows = []
    for definition in ["published", "candidate"]:
        delta = (core_table[f"binucleated_rate_{PERICENTRAL}__{definition}"]
                 - core_table[f"binucleated_rate_{PERIPORTAL}__{definition}"])
        rows.append(dict(definition=definition, contrast="Central minus Portal",
                         group="all ten cores", **paired(delta)))
        for sex in ["female", "male"]:
            mask = core_table["sex"] == sex
            rows.append(dict(definition=definition, contrast="Central minus Portal",
                             group=sex, **paired(delta[mask])))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ marker audit
def marker_audit(wf10, obs: pd.DataFrame, bundle: Path) -> pd.DataFrame:
    """Are the genes the Xenium zonation call rests on themselves sex-biased?"""
    import scanpy as sc
    panel = pd.read_csv(wf10.PANEL)
    markers = wf10.marker_genes(panel)
    adata = wf10.load_counts(bundle)[obs.index].copy()
    sc.pp.normalize_total(adata)          # on the whole panel, as Workflow 10 normalises
    sc.pp.log1p(adata)
    sub = adata[:, markers]
    x = pd.DataFrame(np.asarray(sub.X.todense() if hasattr(sub.X, "todense") else sub.X),
                     index=obs.index, columns=markers)
    cell_type, sex = obs["cell_type"], obs["sex"]
    central, portal = cell_type == PERICENTRAL, cell_type == PERIPORTAL
    hep = cell_type.isin(HEPATOCYTES)
    out = pd.DataFrame(index=markers)
    out["panel_reason"] = panel.set_index("Gene")["Reason"].reindex(markers)
    out["mean_hepatocyte"] = x[hep].mean()
    out["mean_other_cell_types"] = x[~hep].mean()
    out["mean_central"] = x[central].mean()
    out["mean_portal"] = x[portal].mean()
    out["zone_expression"] = out[["mean_central", "mean_portal"]].max(axis=1)
    out["portal_minus_central"] = out["mean_portal"] - out["mean_central"]
    out["xenium_female_minus_male_hepatocytes"] = x[hep & (sex == "female")].mean() - x[hep & (sex == "male")].mean()

    ttop = pd.read_csv(WF02_TTOP)
    ttop = ttop[(ttop["contrast"] == "Testes vs Ovaries") & (ttop["cell_type"] == "Hepatocytes")].set_index("gene")
    out["wf02_logFC_testes_vs_ovaries"] = ttop["logFC"].reindex(markers)
    out["wf02_fdr"] = ttop["adj.P.Val"].reindex(markers)
    out["sex_biased_wf02"] = out["wf02_fdr"] < ALPHA

    wf29 = pd.read_csv(WF29_MARKERS).set_index("gene")
    out["snrnaseq_zonation_marker"] = out.index.isin(wf29.index)
    out["in_published30_score"] = out.index.map(wf29["in_published30"].to_dict()).fillna(False).astype(bool)
    # A hepatocyte zonation marker: expressed in hepatocytes, and separating Central from
    # Portal. Both gates are 0.5 and both fall in a wide gap: the largest excluded gene
    # reaches 0.494 against 2.442 for the smallest included one, and the largest excluded
    # Central-Portal difference is 0.344 against 0.878. The gates keep out the endothelial
    # and stellate markers, which read as faintly Central-high only because those cells sit
    # around the central veins, and Ar, which barely differs between the zones. Both columns
    # are in the table, so the call can be checked by eye.
    out["zonation_informative"] = ((out["zone_expression"] > ZONATION_EXPRESSION)
                                   & (out["portal_minus_central"].abs() > ZONATION_LOGFC))
    out["zone_in_xenium"] = np.where(out["portal_minus_central"] > 0, "Portal-high", "Central-high")
    out.loc[~out["zonation_informative"], "zone_in_xenium"] = "neither"
    found = sorted(out.index[out["zonation_informative"]])
    if found != EXPECTED_ZONATION_MARKERS:
        fail(f"the zonation markers are {found}, not the published {EXPECTED_ZONATION_MARKERS}")
    return out.rename_axis("gene").reset_index()


# ------------------------------------------------------------------ statistics file
def manuscript_statistics(counts: dict, tests: pd.DataFrame, infl: pd.DataFrame,
                          zonal: pd.DataFrame, audit: pd.DataFrame) -> pd.DataFrame:
    def t(definition, measure, counting):
        r = tests.query("definition == @definition and measure == @measure and counting == @counting")
        if len(r) != 1:
            fail(f"no single row for {definition}/{measure}/{counting}")
        return r.iloc[0]

    rows = [("cohort", "mice (liver cores)", 10, "five female and five male wild-type C57BL/6J; "
             "a different cohort from the 43 Four Core Genotypes mice of Figure S14G"),
            ("cohort", "hepatocyte cells", counts["hepatocyte_cells"], ""),
            ("binucleation", "candidate binucleated cells (components of two touching nuclei)",
             counts["components_of_two"], "38,003 with both nuclei kept"),
            ("binucleation", "pairs merged by Workflow 10 (same hepatocyte type)",
             counts["merged_pairs"], "the published definition"),
            ("binucleation", "touching pairs left unmerged (different cell types)",
             counts["unmerged_pairs_different_types"], "")]
    for definition in ["published", "candidate"]:
        for measure in MEASURES:
            for counting in ["cells", "nuclei", "inflation"]:
                r = t(definition, measure, counting)
                rows.append((f"{definition}: {measure}", f"female minus male, {counting} (pp)",
                             round(r["difference"], 3),
                             f"95% CI {r['ci_low']:.3f} to {r['ci_high']:.3f}; "
                             f"female {r['female_mean']:.3f}, male {r['male_mean']:.3f}; "
                             f"Welch p = {r['p_welch']:.3g}; 80% power at {r['detectable_at_80pc_power']:.2f} pp"))
        p = infl.query("definition == @definition and measure == 'pericentral_share_of_hepatocytes' "
                       "and group == 'all ten cores'").iloc[0]
        rows.append((f"{definition}: pericentral_share_of_hepatocytes",
                     "within-core shift from counting nuclei instead of cells (pp)", round(p["mean"], 3),
                     f"95% CI {p['ci_low']:.3f} to {p['ci_high']:.3f}, both sexes pooled"))
        z = zonal.query("definition == @definition and group == 'all ten cores'").iloc[0]
        rows.append((f"{definition}: binucleation zonal bias",
                     "binucleated rate, Central minus Portal (pp)", round(z["mean"], 3),
                     f"95% CI {z['ci_low']:.3f} to {z['ci_high']:.3f}; negative means periportally enriched, "
                     "which is the opposite of what Goldfarb's explanation requires"))
        b = t(definition, "binucleated_rate_all", "cells")
        rows.append((f"{definition}: binucleated fraction", "female minus male (pp)", round(b["difference"], 3),
                     f"95% CI {b['ci_low']:.3f} to {b['ci_high']:.3f}; female {b['female_mean']:.2f}%, "
                     f"male {b['male_mean']:.2f}%; 80% power at {b['detectable_at_80pc_power']:.2f} pp"))
    zon = audit[audit["zone_in_xenium"] != "neither"]
    biased = zon[zon["sex_biased_wf02"]]
    central = zon[zon["zone_in_xenium"] == "Central-high"]
    rows += [("marker audit", "genes the Xenium cell-type clustering was run on", len(audit),
              "panel genes that are neither gdg nor xci, as Workflow 10 defines them"),
             ("marker audit", "of those, sex-biased in the Workflow 02 hepatocyte fit",
              int(audit["sex_biased_wf02"].sum()), ", ".join(sorted(audit.loc[audit["sex_biased_wf02"], "gene"]))),
             ("marker audit", "of those, hepatocyte zonation markers", len(zon), ", ".join(sorted(zon["gene"]))),
             ("marker audit", "zonation markers that are sex-biased", len(biased),
              ", ".join(sorted(biased["gene"]))),
             ("marker audit", "those also in the published30 snRNA-seq zonation score",
              int(biased["in_published30_score"].sum()),
              ", ".join(sorted(biased.loc[biased["in_published30_score"], "gene"]))
              + " - the same genes that compromised the Figure S14G score, not an analogous fault"),
             ("marker audit", "Central-high zonation markers on the panel", len(central),
              ", ".join(sorted(central["gene"]))),
             ("marker audit", "Central-high zonation markers that are NOT sex-biased",
              int((~central["sex_biased_wf02"]).sum()),
              "when this is 0, a sex-neutral pericentral call cannot be built from this panel, "
              "so the Workflow 29 sensitivity analysis has no Xenium counterpart")]
    return pd.DataFrame(rows, columns=["item", "statistic", "value", "note"])


def check_cited(tests: pd.DataFrame, zonal: pd.DataFrame) -> None:
    for (definition, measure, counting, field), expected in EXPECTED_CITED.items():
        r = tests.query("definition == @definition and measure == @measure and counting == @counting").iloc[0]
        if round(float(r[field]), 2) != expected:
            fail(f"cited value {definition}/{measure}/{counting}/{field} is {r[field]:.4f}, "
                 f"not the quoted {expected}; the manuscript and the letter must be updated")
    for definition, expected in EXPECTED_ZONAL_BIAS.items():
        got = zonal.query("definition == @definition and group == 'all ten cores'").iloc[0]["mean"]
        if expected is None:
            print(f"Workflow 44: zonal bias ({definition}) = {got:.4f} pp, not asserted")
            continue
        if round(float(got), 2) != expected:
            fail(f"cited zonal bias ({definition}) is {got:.4f}, not the quoted {expected}")
    print("Workflow 44: every quoted value reproduces")


# ------------------------------------------------------------------ main
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--promote", action="store_true",
                        help=f"also copy the tables into {PUBLISHED}")
    args = parser.parse_args()

    wf10 = load_workflow_10()
    wf10.check_repository_inputs()
    for path in [WF02_TTOP, WF29_MARKERS]:
        if not path.exists():
            fail(f"{path} is missing; run from the repository root")
    if args.validate_only:
        wf10.check_bundle(args.bundle, ["cell_feature_matrix.h5", "cells.csv.gz",
                                        "nucleus_boundaries.csv.gz"], hash_files=False)
        wf10.check_environment()
        print("Workflow 44: inputs and environment are in place (nothing written)")
        return
    if not args.output:
        parser.error("--output is required")
    if args.output.exists() and any(args.output.iterdir()):
        fail(f"{args.output} is not empty; give a fresh directory")
    wf10.check_environment()
    started = time.time()
    digests = wf10.check_bundle(args.bundle, ["cell_feature_matrix.h5", "cells.csv.gz",
                                              "nucleus_boundaries.csv.gz"], hash_files=True)
    out = args.output
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "checks").mkdir(parents=True, exist_ok=True)

    print("building the per-nucleus table", flush=True)
    obs, counts = nucleus_table(wf10, args.bundle)
    pd.DataFrame(sorted(counts.items()), columns=["statistic", "value"]).to_csv(
        out / "checks" / "pair_accounting.csv", index=False)

    core_table = per_core(obs)
    core_table.to_csv(out / "tables" / "per_core_measures.csv", index=False)
    tests = sex_tests(core_table)
    tests.to_csv(out / "tables" / "sex_tests.csv", index=False)
    infl = inflation_table(core_table)
    infl.to_csv(out / "tables" / "inflation.csv", index=False)
    zonal = zonal_bias(core_table)
    zonal.to_csv(out / "tables" / "binucleation_by_zone.csv", index=False)
    print("auditing the zonation markers", flush=True)
    audit = marker_audit(wf10, obs, args.bundle)
    audit.to_csv(out / "tables" / "zonation_marker_sex_bias.csv", index=False)

    stats = manuscript_statistics(counts, tests, infl, zonal, audit)
    stats.to_csv(out / "xenium_cell_vs_nucleus_statistics.csv", index=False)
    check_cited(tests, zonal)

    import resource
    import anndata, scanpy, scipy, shapely
    (out / "run_info.json").write_text(json.dumps({
        "workflow": "44", "accession": wf10.ACCESSION, "inputs_sha256": digests,
        "annotation_sha256": wf10.sha256(wf10.ANNOTATION), "panel_sha256": wf10.sha256(wf10.PANEL),
        "wf02_ttop_sha256": wf10.sha256(WF02_TTOP), "wf29_markers_sha256": wf10.sha256(WF29_MARKERS),
        "seconds": round(time.time() - started),
        "peak_memory_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20, 1),
        "versions": {"python": sys.version.split()[0], "scanpy": scanpy.__version__,
                     "anndata": anndata.__version__, "shapely": shapely.__version__,
                     "scipy": scipy.__version__, "numpy": np.__version__,
                     "pandas": pd.__version__}}, indent=2) + "\n")

    pd.set_option("display.width", 220, "display.max_columns", 40)
    print(stats.to_string(index=False))
    if args.promote:
        PUBLISHED.mkdir(parents=True, exist_ok=True)
        (PUBLISHED / "tables").mkdir(exist_ok=True)
        (PUBLISHED / "checks").mkdir(exist_ok=True)
        for item in ["xenium_cell_vs_nucleus_statistics.csv", "run_info.json",
                     "tables/per_core_measures.csv", "tables/sex_tests.csv", "tables/inflation.csv",
                     "tables/binucleation_by_zone.csv", "tables/zonation_marker_sex_bias.csv",
                     "checks/pair_accounting.csv"]:
            shutil.copy2(out / item, PUBLISHED / item)
        print(f"Workflow 44: promoted to {PUBLISHED}")
    print(f"Workflow 44: done, {out}")


if __name__ == "__main__":
    main()
