#!/usr/bin/env python3
"""csb327: does the Cy3 exposure difference (0.445 s WT, 0.726 s hetKO) affect % periportal?

usage: python -I hetko_exposure_check.py <level_dir> <acquisition.tsv> <samples.csv> <out_dir>
Re-segments every section from scratch, INCLUDING the tissue mask, after
  raw       no change (must equal the workflow result)
  per_s     each channel as (I - OFFSET) / exposure, rescaled to the 0.445 s Cy3 exposure
  per_s_noise  as per_s, and hetKO Cy3 also given the extra shot noise of the shorter exposure
  match_median each channel divided by its own tissue-median (intensity normalisation)
OFFSET = 100 counts is the nominal camera offset (assumed, not measured); GAIN = 0.24 e-/count
is the nominal ORCA-Fusion conversion factor (assumed).
writes hetko_exposure_check.csv and hetko_exposure_check_tests.csv
"""
import os
import sys

import numpy as np
import pandas as pd
import tifffile
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fish_zone_segment as fz  # noqa: E402

level, acq_tsv, samples, out = sys.argv[1:5]
OFFSET, GAIN, REF = 100.0, 0.24, 0.445429
acq = pd.read_csv(acq_tsv, sep="\t")
grp = pd.read_csv(samples).set_index("sequencing_name").group
rows = []
for r in acq.itertuples():
    sid = "csb327_" + r.file.split("CSB327_")[1].split("_")[0]
    img = tifffile.imread(os.path.join(level, r.file + ".ome.tif"))
    um = r.phys_um * 2 * fz.DS
    raw = np.stack([fz.block_mean(img[c].astype(np.float32), fz.DS) for c in (r.plane0, r.plane1)])
    del img
    ps = np.stack([np.maximum(raw[0] - OFFSET, 0) / r.exp0_s, np.maximum(raw[1] - OFFSET, 0) * REF / r.exp1_s])
    f = REF / r.exp1_s
    noisy = ps.copy()
    if f < 0.999:   # thinning variance f(1-f)N electrons, averaged over the (2*DS)^2 raw pixels
        var = f * (1 - f) * np.maximum(raw[1] - OFFSET, 0) / GAIN / (2 * fz.DS) ** 2
        noisy[1] = np.maximum(ps[1] + np.random.default_rng(0).normal(size=var.shape) * np.sqrt(var), 0)
    t0 = fz.tissue_mask(raw, um)
    mm = np.stack([1000 * ps[c] / np.median(ps[c][t0]) for c in range(2)]).astype(np.float32)
    for name, a in (("raw", raw), ("per_s", ps.astype(np.float32)), ("per_s_noise", noisy.astype(np.float32)), ("match_median", mm)):
        tis = t0 if name == "raw" else fz.tissue_mask(a, um)
        for rule in ("both", "e1", "f2"):
            pc, an = fz.segment(a, um, tis, rule)
            rows.append(dict(sample=sid, group=grp[sid], variant=name, rule=rule, analysed_mm2=an.sum() * um**2 / 1e6,
                             pct_pp=100 * (an & ~pc).sum() / an.sum(), mask_overlap_with_raw=(tis & t0).sum() / (tis | t0).sum()))
    print(sid, flush=True)
d = pd.DataFrame(rows); d.to_csv(os.path.join(out, "hetko_exposure_check.csv"), index=False)
res = []
for (v, ru), x in d.groupby(["variant", "rule"], sort=False):
    k, w = x.pct_pp[x.group == "m_hetko"], x.pct_pp[x.group == "m_wt"]
    q = stats.ttest_ind(k, w, equal_var=False); ci = q.confidence_interval()
    res.append(dict(variant=v, rule=ru, mean_wt=w.mean(), mean_hetko=k.mean(), diff=k.mean() - w.mean(), ci95_low=ci[0],
                    ci95_high=ci[1], p_welch=q.pvalue, min_mask_overlap=x.mask_overlap_with_raw.min()))
res = pd.DataFrame(res); res.to_csv(os.path.join(out, "hetko_exposure_check_tests.csv"), index=False)
print(res.round(3).to_string(index=False))
