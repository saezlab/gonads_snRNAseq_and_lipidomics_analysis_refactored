#!/usr/bin/env python3
"""Check that the lobular-profile readouts do not depend on a slide's staining
or exposure scale: rerun lobular_metrics on real slides after synthetic
per-channel batch distortions and compare with the unmodified result.

usage: python -I fish_lobular_invariance.py <level_dir> <out_dir> <slide> [<slide> ...]
writes <out_dir>/lobular_invariance.csv

Distortions (each probe gets its own, so the two channels move independently):
  gain     Cyp2e1 x0.5, Cyp2f2 x2.0              (exposure / probe efficiency)
  offset   Cyp2e1 +200, Cyp2f2 +500 counts       (uniform background)
  affine   both of the above
  contrast Cyp2f2 compressed to half its log range around the tissue median
           (a ~0.44 vs 0.81 contrast drop, as seen in GDX)
  gamma    I**0.7 on both                        (non-linear; not covered exactly)
The tissue mask from the unmodified slide is reused (`fixed_tissue`), and the
check is repeated with the mask re-derived from the distorted image.
Affine changes cancel exactly in theory: ranks, smoothing and medians are all
equivariant. Gamma and log-contrast compression are non-linear, so they are
only expected to change the readouts slightly.
"""
import os
import sys

import numpy as np
import pandas as pd
import tifffile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fish_lobular_profile as flp  # noqa: E402

level_dir, out_dir = sys.argv[1:3]
slides = sys.argv[3:]
UM = 0.65 * 2 * flp.DS


def distort(a, kind, tissue):
    b = a.copy()
    if kind in ("gain", "affine"):
        b[0] *= 0.5; b[1] *= 2.0
    if kind in ("offset", "affine"):
        b[0] += 200; b[1] += 500
    if kind == "contrast":
        lg = np.log1p(b[1]); m = np.median(lg[tissue])
        b[1] = np.expm1(m + 0.5 * (lg - m))
    if kind == "gamma":
        b = b ** 0.7
    return b


def one(slide):
    img = tifffile.imread(os.path.join(level_dir, slide + ".ome.tif"))
    a = np.stack([flp.block_mean(img[c].astype(np.float32), flp.DS) for c in range(2)])
    del img
    tis = flp.tissue_mask(a, UM)
    ref, _, _ = flp.lobular_metrics(a, UM, tissue=tis)
    rows = []
    for kind in ("gain", "offset", "affine", "contrast", "gamma"):
        b = distort(a, kind, tis)
        for mask in ("fixed_tissue", "rederived_tissue"):
            met, _, _ = flp.lobular_metrics(b, UM, tissue=tis if mask == "fixed_tissue" else None)
            for q in flp.CORE_QS:
                for k, v in met[q].items():
                    rows.append(dict(slide=slide, distortion=kind, tissue=mask, core_q=q,
                                     metric=k, original=ref[q][k], distorted=v,
                                     diff=v - ref[q][k]))
    print("done", slide, flush=True)
    return rows


import multiprocessing as mp  # noqa: E402
with mp.get_context("fork").Pool(len(slides)) as pool:
    res = pool.map(one, slides)
df = pd.DataFrame([x for r in res for x in r])
df.to_csv(os.path.join(out_dir, "lobular_invariance.csv"), index=False)
key = ["r50_cyp2e1", "r50_cyp2f2", "pct_cyp2e1_domain", "pct_cyp2f2_domain", "lobule_um"]
s = df[(df.core_q == flp.CORE_QS[0]) & df.metric.isin(key)]
pd.set_option("display.width", 200)
print(s.assign(absdiff=s["diff"].abs())
      .pivot_table(index=["distortion", "tissue"], columns="metric", values="absdiff", aggfunc="max")
      .round(4))
