#!/usr/bin/env python3
"""Workflow 50: which lipid in each experiment is the same compound as which FCG liver lipid.

How robust is the species-level matching between experiments? A central concept of the paper is
checking whether lipid species correlate with gene expression in vivo AND respond to knockdown in
vitro -- the same lipid species -- so the matching rule is retention-time-checked.

Why names alone are not enough: MS-DIAL assigns acyl chains per run, so one chromatographic peak
can carry different chain-level names in two experiments (SM 32:1;O2 at ~7.0 min is
SM 18:1;O2/14:0 in the FCG run and SM 16:1;O2/16:0 in the GDX run), and one name can sit on
different peaks (chain isomers). Retention time is the independent check.

Rule, per experiment E against the FCG liver run (fcg_liver_csb126), per ion mode:
  1. RT map: LOWESS (frac 0.3, 3 robustifying iterations) of RT_E - RT_FCG on RT_FCG, over anchor
     ions with the same annotation and adduct, each unique in both runs.
     Class offset (22 Dec 2026): lipid classes sit off that curve by a near-constant amount (SM
     +0.03 to +0.10 min in every run; PI/PS/PG/SM +0.04 to +0.10 in 23 Apr 2025, where 35-52% of
     their same-name anchors failed RT_TOL). The median residual of each class with >= 5 anchors
     in that mode is subtracted from every pair of that class (class of the FCG ion).
  2. Ion pairs: an E ion and an FCG ion pair up when they have the same neutral formula and their
     RT residual after the map is <= 0.10 min (RT_TOL; calibrated 21 Dec 2026 on all 11 runs:
     same-name pairs fall off steadily to 0.10, different-name pairs have their trough at
     0.08-0.12 and rise again from 0.12 where separate isomers begin). Adducts may differ: within
     one mode the adducts of a compound co-elute. Ions of both runs are all features Workflow 49
     kept or folded in as duplicates, so every ion of a deduplicated lipid can carry the match.
  3. Lipid level: an E lipid maps to the FCG lipid its ion pairs point to (the pair through its
     reported ion first, then the most pairs, then the smallest residual). If two E lipids point to
     one FCG lipid, the closer one keeps it and the other is recorded as a conflict, unmatched.
  4. Status:
       rt_matched_same_name  same compound, same name
       rt_matched_renamed    same compound, different name in E (recovered); rename_level says
                             how far: chains, sum_composition (O-/P- ether) or class (PT/PS...)
       name_conflict         the E name exists in FCG but no ion pair confirms it; at least one
                             same-mode same-formula pair sits > 0.10 min away: different peak
       name_untestable       the E name exists in FCG but no same-mode ion of that formula exists
                             in both runs, so RT cannot test it; the name match is kept, flagged
       not_in_fcg            no FCG counterpart; canonical name = the E name
Output (--output; --promote copies lipid_crosswalk.csv to ../misc/data/metabolomics/):
  lipid_crosswalk.csv          experiment, lipid, canonical_lipid (FCG name when matched, else own),
                               canonical_matrix_name (CLASS(chains), as in the FCG matrix), status,
                               fcg_lipid, fcg_in_matrix, n_ion_pairs, rt_residual_min, ...
  lipid_crosswalk_ion_pairs.csv every ion pair within RT_TOL
  lipid_crosswalk_rt_map.csv    the LOWESS map per experiment and mode, on a 0.1 min grid
  lipid_crosswalk_class_offsets.csv  per experiment, mode and class (>= MIN_CLASS_ANCHORS anchors):
                               median anchor residual off the LOWESS map, subtracted before RT_TOL
  lipid_crosswalk_summary.csv   counts per experiment and status
Run from the repository root:
  python3 -I scripts/workflows/50_lipid_crosswalk.py --output=results/runs/lipid_crosswalk_YYYYMMDD [--promote]
"""
import hashlib
import argparse
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd
try:
    from statsmodels.nonparametric.smoothers_lowess import lowess
except ModuleNotFoundError as missing:  # pragma: no cover - environment guard
    raise SystemExit(
        f"{missing.name} is not installed. The lipid crosswalk needs numpy, pandas and "
        "statsmodels: pip install -r envs/python_lipidomics.txt (Workflow 49 needs none of them)."
    ) from missing

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SRC = os.path.join(R, "..", "misc", "data", "metabolomics")
TABLES = os.path.join(R, "data", "metabolomics")
REF = "fcg_liver_csb126"
RT_TOL = 0.10
LOWESS_FRAC, LOWESS_IT = 0.3, 3
MIN_ANCHORS = 30
MIN_CLASS_ANCHORS = 5  # a class needs this many unique same-name anchors for its own offset

P = argparse.ArgumentParser()
P.add_argument("--output", required=True)
P.add_argument("--promote", action="store_true")
A = P.parse_args()
out = os.path.abspath(A.output)
if os.path.exists(out) and os.listdir(out):
    sys.exit("--output must be a fresh (empty or absent) directory")
os.makedirs(out, exist_ok=True)


def matrix_name(lipid):
    """CLASS(chains), the naming of the FCG matrix (Workflow 31 lipid_name)."""
    m = re.match(r"^(\S+) (.+)$", lipid)
    return f"{m.group(1)}({m.group(2)})" if m else lipid


def lipid_class(names):
    """Class token of an MS-DIAL annotation (the text before the first space or bracket)."""
    return pd.Series(names, dtype=str).str.extract(r"^([^ (]+)", expand=False).values


def ions(exp):
    d = pd.read_csv(os.path.join(SRC, exp, f"{exp}_feature_ledger.csv"), dtype={"formula": str})
    d = d[d.fate.str.startswith(("kept", "duplicate"))].copy()
    d["ann"] = d.metabolite_name.astype(str).str.split("|").str[-1].str.strip()
    d["is_reported_ion"] = d.fate.str.startswith("kept")
    return d[["ion_mode", "alignment_id", "ann", "adduct", "rt_min", "formula", "reported_as",
              "is_reported_ion"]].reset_index(drop=True)


experiments = sorted(e for e in os.listdir(SRC)
                     if os.path.isfile(os.path.join(SRC, e, f"{e}_feature_ledger.csv")))
assert REF in experiments, "FCG reference run missing"
ref = ions(REF)
fcg_lipids = pd.read_csv(os.path.join(TABLES, f"{REF}_merged.csv"), usecols=["lipid", "rt_min", "ion_mode"])
matrix = pd.read_csv(os.path.join(SRC, REF, f"{REF}_matrix.csv"), nrows=0).columns[1:]
in_matrix = set(matrix)
fcg_names = set(fcg_lipids.lipid)

rows, pair_tables, maps, summary, class_offsets = [], [], [], [], []
for exp in experiments:
    oth = ions(exp)
    lipids = sorted(set(oth.reported_as))
    if exp == REF:
        for l in lipids:
            rows.append(dict(experiment=exp, lipid=l, canonical_lipid=l, canonical_matrix_name=matrix_name(l),
                             status="reference", fcg_lipid=l, fcg_in_matrix=matrix_name(l) in in_matrix,
                             n_ion_pairs=np.nan, rt_residual_min=0.0, n_fcg_candidates=1))
        continue
    pairs, tested_far = [], set()
    for mode in ("neg", "pos"):
        a, b = ref[ref.ion_mode == mode], oth[oth.ion_mode == mode]
        ua = a.groupby(["ann", "adduct"]).filter(lambda g: len(g) == 1)
        ub = b.groupby(["ann", "adduct"]).filter(lambda g: len(g) == 1)
        anc = ua.merge(ub, on=["ann", "adduct"], suffixes=("_r", "_o"))
        if len(anc) < MIN_ANCHORS:
            sys.exit(f"{exp} {mode}: only {len(anc)} anchors")
        fit = lowess(anc.rt_min_o - anc.rt_min_r, anc.rt_min_r, frac=LOWESS_FRAC, it=LOWESS_IT)
        grid = np.round(np.arange(np.floor(fit[0, 0] * 10) / 10, fit[-1, 0] + 0.1, 0.1), 1)
        maps.append(pd.DataFrame(dict(experiment=exp, ion_mode=mode, rt_fcg=grid,
                                      shift_min=np.interp(grid, fit[:, 0], fit[:, 1]), n_anchors=len(anc))))
        f = a.merge(b, on="formula", suffixes=("_r", "_o"))
        f = f[f.formula.notna() & (f.formula != "nan")]
        # classes elute off the global curve by a small constant (SM late in every run; PI/PS/PG
        # late in 23 Apr 2025): the median anchor residual of each class with enough anchors is
        # taken off before the tolerance, so a class-wide offset does not read as a different peak
        anc["cls"] = lipid_class(anc.ann)
        anc["res"] = anc.rt_min_o - anc.rt_min_r - np.interp(anc.rt_min_r, fit[:, 0], fit[:, 1])
        n_cls = anc.groupby("cls").res.size()
        offset = anc.groupby("cls").res.median()[n_cls >= MIN_CLASS_ANCHORS]
        class_offsets.append(pd.DataFrame(dict(experiment=exp, ion_mode=mode, lipid_class=offset.index,
                                               offset_min=offset.values, n_anchors=n_cls[offset.index].values)))
        f["res"] = (f.rt_min_o - f.rt_min_r - np.interp(f.rt_min_r, fit[:, 0], fit[:, 1])
                    - pd.Series(lipid_class(f.ann_r)).map(offset).fillna(0.0).values)
        tested_far.update(zip(f.reported_as_o[f.res.abs() > RT_TOL], f.reported_as_r[f.res.abs() > RT_TOL]))
        near = f[f.res.abs() <= RT_TOL].assign(experiment=exp, ion_mode=mode)
        pairs.append(near)
    pairs = pd.concat(pairs, ignore_index=True)
    pair_tables.append(pairs[["experiment", "ion_mode", "alignment_id_o", "ann_o", "adduct_o", "rt_min_o",
                              "reported_as_o", "is_reported_ion_o", "alignment_id_r", "ann_r", "adduct_r",
                              "rt_min_r", "reported_as_r", "formula", "res"]])
    # testable same-mode formula overlap per (E lipid, FCG name) for the conflict / untestable split
    shared_formula = set()
    for mode in ("neg", "pos"):
        a, b = ref[ref.ion_mode == mode], oth[oth.ion_mode == mode]
        shared_formula.update(zip(b.reported_as, b.formula.isin(set(a.formula))))
    testable = {l for l, ok in shared_formula if ok}

    choice = {}
    for l, g in pairs.groupby("reported_as_o"):
        score = g.groupby("reported_as_r").agg(via_reported=("is_reported_ion_o", "max"),
                                               n=("res", "size"), best=("res", lambda x: x.abs().min()))
        score = score.sort_values(["via_reported", "n", "best"], ascending=[False, False, True])
        choice[l] = (score.index[0], int(score.n.iloc[0]), float(score.best.iloc[0]), len(score))
    # one FCG lipid per E lipid and vice versa: same name first, then the closer residual
    taken = {}
    for l, (t, n, best, k) in sorted(choice.items(), key=lambda kv: (kv[0] != kv[1][0], kv[1][2])):
        if t not in taken:
            taken[t] = l
    for l in lipids:
        rec = dict(experiment=exp, lipid=l, n_ion_pairs=0, rt_residual_min=np.nan, n_fcg_candidates=0)
        if l in choice and taken.get(choice[l][0]) == l:
            t, n, best, k = choice[l]
            rec.update(canonical_lipid=t, fcg_lipid=t, status="rt_matched_same_name" if t == l else "rt_matched_renamed",
                       n_ion_pairs=n, rt_residual_min=best, n_fcg_candidates=k)
        elif l in choice:
            rec.update(canonical_lipid=l, fcg_lipid=None, status="conflict_target_taken",
                       n_fcg_candidates=choice[l][3])
        elif l in fcg_names:
            # the FCG lipid of this name is either another E peak's RT match (taken), or
            # its formula has same-mode ions in both runs that RT does not pair (conflict),
            # or RT cannot test it at all (untestable: the name match stands, flagged)
            untestable = l not in taken and l not in testable
            rec.update(canonical_lipid=l, fcg_lipid=l if untestable else None,
                       status="name_untestable" if untestable else "name_conflict")
        else:
            rec.update(canonical_lipid=l, fcg_lipid=None, status="not_in_fcg")
        rec["canonical_matrix_name"] = matrix_name(rec["canonical_lipid"])
        rec["fcg_in_matrix"] = rec["fcg_lipid"] is not None and matrix_name(rec["fcg_lipid"]) in in_matrix
        rows.append(rec)



def sum_composition(lipid):
    m = re.match(r"^(\S+) (.*)$", lipid)
    if not m:
        return lipid
    chains = re.findall(r"(\d+):(\d+)", m.group(2))
    return m.group(1), sum(int(a) for a, _ in chains), sum(int(b) for _, b in chains)


def rename_level(lipid, fcg):
    """How far a renamed RT match moves: chains only, the sum composition (ether O- vs plasmalogen
    P-), or the class (isomeric classes such as PT/PS, PG/BMP, DG/TG O-). The peak is the same in
    every case; what differs is MS-DIAL's annotation of it."""
    if not isinstance(fcg, str) or lipid == fcg:
        return ""
    if lipid.split(" ")[0] != fcg.split(" ")[0]:
        return "class"
    return "chains" if sum_composition(lipid) == sum_composition(fcg) else "sum_composition"


cw = pd.DataFrame(rows)
cw["rename_level"] = [rename_level(l, f) if s == "rt_matched_renamed" else ""
                      for l, f, s in zip(cw.lipid, cw.fcg_lipid, cw.status)]
cw = cw[["experiment", "lipid", "canonical_lipid", "canonical_matrix_name", "status", "rename_level", "fcg_lipid",
         "fcg_in_matrix", "n_ion_pairs", "rt_residual_min", "n_fcg_candidates"]]
# a name_conflict lipid keeps its own name, but that name is an FCG name: make it distinct so no
# downstream join can pair it with the FCG lipid of the same name ("@experiment", no space, so
# the legacy space-to-bracket renaming leaves it intact)
# Experiments processed as one MS-DIAL alignment (identical feature annotation, e.g. the 19 and
# 25 March 2025 transfection rounds) carry one peak under one name, so they share the tag: the
# first experiment of the group (22 Dec 2026; per-experiment tags split the March rounds' joins).
def alignment_fingerprint(exp):
    t = pd.read_csv(os.path.join(TABLES, f"{exp}_merged.csv"), dtype=str)
    cols = ["lipid", "ion_mode", "adduct", "metabolite_name", "alignment_id", "rt_min", "mz", "formula"]
    return hashlib.sha256(t[cols].to_csv(index=False).encode()).hexdigest()


fingerprint = {e: alignment_fingerprint(e) for e in cw.experiment.unique()}
tag = {e: min(x for x in fingerprint if fingerprint[x] == fingerprint[e]) for e in fingerprint}
for e in sorted(fingerprint):
    if tag[e] != e:
        print(f"{e}: same MS-DIAL alignment as {tag[e]}, shares its conflict tag")
clash = cw.status.isin(["name_conflict", "conflict_target_taken"]) & cw.canonical_lipid.isin(fcg_names)
cw.loc[clash, "canonical_lipid"] = cw.loc[clash, "canonical_lipid"] + "@" + cw.loc[clash, "experiment"].map(tag)
cw.loc[clash, "canonical_matrix_name"] = cw.loc[clash, "canonical_lipid"].map(matrix_name)
for exp, g in cw.groupby("experiment"):
    assert not g.lipid.duplicated().any()
    hits = g[g.fcg_lipid.notna()]
    assert not hits.fcg_lipid.duplicated().any(), f"{exp}: FCG lipid matched twice"
    assert not g.canonical_lipid.duplicated().any(), f"{exp}: canonical name used twice"
cw.to_csv(os.path.join(out, "lipid_crosswalk.csv"), index=False)
pd.concat(pair_tables).to_csv(os.path.join(out, "lipid_crosswalk_ion_pairs.csv"), index=False)
pd.concat(maps).to_csv(os.path.join(out, "lipid_crosswalk_rt_map.csv"), index=False)
pd.concat(class_offsets).to_csv(os.path.join(out, "lipid_crosswalk_class_offsets.csv"), index=False)
s = cw.pivot_table(index="experiment", columns="status", values="lipid", aggfunc="count", fill_value=0)
s["lipids"] = s.sum(axis=1)
s["matched_to_fcg"] = cw[cw.fcg_lipid.notna()].groupby("experiment").size().reindex(s.index, fill_value=0)
s.to_csv(os.path.join(out, "lipid_crosswalk_summary.csv"))
print(s.to_string())
if A.promote:
    shutil.copyfile(os.path.join(out, "lipid_crosswalk.csv"), os.path.join(SRC, "lipid_crosswalk.csv"))
    print("promoted ../misc/data/metabolomics/lipid_crosswalk.csv")
