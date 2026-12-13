#!/usr/bin/env python3
"""Percentage of liver-section area that is Cyp2e1+ (pericentral) and
Cyp2f2+ (periportal) in the GDX csb177 RNA-FISH slides.

usage: python -I fish_zone_area.py <level_dir> <acquisition.tsv> <samples.csv> <out_dir>

Inputs
  level_dir         OME-TIFFs exported by export_level.sh (series 13, 1.30 um/px)
  acquisition.tsv   channel names + exposures written by export_level.sh
  samples.csv       metadata/csb177_fish_samples.csv (sequencing_name, group, pump_status)

Channels (user, 2026-12-07; matches vessel morphology): ch0 FITC = Cyp2e1,
ch1 Cy3 = Cyp2f2. The Hoechst and fourth channels are not in the transferred
data (only stack10002 of the 10x scan) and are not needed here.

Method, per slide (all thresholds per slide and per channel, so they are
insensitive to the 0.67-1.0 s exposure differences between slides):
  1. 2x block-mean to 2.6 um/px; log1p intensities.
  2. Tissue = Otsu on smoothed log(FITC+Cy3), closed, small objects removed,
     holes < HOLE_UM2 filled (sinusoids), larger lumens (veins) left out.
  3. Each channel smoothed (sigma SMOOTH_UM, about one hepatocyte) and
     thresholded by Otsu on its log intensities inside tissue.
  4. Positive masks opened with a OPEN_UM disk to drop thin autofluorescent
     vessel walls; objects < MIN_OBJ_UM2 removed.
  5. Artefact = double-positive pixels (folds, tissue edge, autofluorescence):
     the two probes are near mutually exclusive in liver. They are removed from
     both the numerator and the denominator; their fraction is reported.
Percentages are of the analysed tissue area (tissue minus artefact).
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage import filters, morphology
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DS = 2               # extra block-mean downsampling of the level-13 export
SMOOTH_UM = 8.0      # gaussian sigma for channel smoothing
HOLE_UM2 = 2000.0    # tissue holes smaller than this are filled
MIN_TISSUE_UM2 = 2e5 # tissue fragments smaller than this are dropped
OPEN_UM = 8.0        # opening radius on positive masks
MIN_OBJ_UM2 = 500.0  # positive objects smaller than this are dropped
CH = {"Cyp2e1": 0, "Cyp2f2": 1}

level_dir, acq_tsv, meta_xlsx, out_dir = sys.argv[1:5]
os.makedirs(os.path.join(out_dir, "qc_area"), exist_ok=True)

acq = pd.read_csv(acq_tsv, sep="\t")
acq = acq[acq.file != "Image_20261124_CSB177_41_Cyp2e1_Cyp2f2"]  # superseded scan, excluded (user, 2026-12-08)
assert (acq.ch0 == "FITC").all() and (acq.ch1 == "Cy3").all(), "unexpected channel order"
meta = pd.read_csv(meta_xlsx)


def block_mean(a, k):
    h, w = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    return a[:h, :w].reshape(h // k, k, w // k, k).mean(axis=(1, 3))


def process(r):
    f = os.path.join(level_dir, r.file + ".ome.tif")
    img = tifffile.imread(f)
    # level 13 = full resolution / 2; confirm from the exported shape
    assert abs(img.shape[2] - r.size_x / 2) <= 1, (r.file, img.shape)
    um = r.phys_um * 2 * DS
    a = np.stack([block_mean(img[c].astype(np.float32), DS) for c in range(2)])
    del img
    la = np.log1p(a)

    # tissue
    s = ndi.gaussian_filter(np.log1p(a[0] + a[1]), 2)
    t_tis = filters.threshold_otsu(s[::4, ::4])
    tissue = morphology.closing(s > t_tis, morphology.disk(2))
    tissue = morphology.remove_small_holes(tissue, int(HOLE_UM2 / um**2))
    lab, n = ndi.label(tissue)
    sizes = ndi.sum(tissue, lab, np.arange(1, n + 1))
    tissue = np.isin(lab, 1 + np.flatnonzero(sizes * um**2 >= MIN_TISSUE_UM2))

    pos, thr, contrast = {}, {}, {}
    for g, c in CH.items():
        sm = ndi.gaussian_filter(la[c], SMOOTH_UM / um)
        thr[g] = filters.threshold_otsu(sm[tissue][::7])
        p = (sm > thr[g]) & tissue
        p = morphology.opening(p, morphology.disk(max(1, round(OPEN_UM / um))))
        p = morphology.remove_small_objects(p, max_size=int(MIN_OBJ_UM2 / um**2))
        pos[g] = p
        # staining contrast: mean log intensity of positive minus negative tissue
        contrast[g] = float(sm[p].mean() - sm[tissue & ~p].mean())

    art = pos["Cyp2e1"] & pos["Cyp2f2"]
    analysed = tissue & ~art
    n_an = analysed.sum()
    e1 = (pos["Cyp2e1"] & analysed).sum()
    f2 = (pos["Cyp2f2"] & analysed).sum()

    m = re.search(r"CSB177_(\d+)", r.file)
    sid = "csb177_" + m.group(1)
    md = meta.loc[meta.sequencing_name == sid].iloc[0]
    row = dict(
        file=r.file, sample=sid, group=md.group, pump_status=md.pump_status,
        scan_date=r.file.split("_")[1], rescan="_new" in r.file,
        exp_cyp2e1_s=r.exp0_s, exp_cyp2f2_s=r.exp1_s,
        tissue_mm2=tissue.sum() * um**2 / 1e6,
        analysed_mm2=n_an * um**2 / 1e6,
        pct_artefact=100 * art.sum() / tissue.sum(),
        pct_cyp2e1=100 * e1 / n_an,
        pct_cyp2f2=100 * f2 / n_an,
        pct_neither=100 * (n_an - e1 - f2) / n_an,
        cyp2e1_to_cyp2f2=e1 / f2,
        contrast_cyp2e1=contrast["Cyp2e1"], contrast_cyp2f2=contrast["Cyp2f2"],
        otsu_log_tissue=t_tis, otsu_log_cyp2e1=thr["Cyp2e1"], otsu_log_cyp2f2=thr["Cyp2f2"],
    )

    # QC: composite | segmentation (green Cyp2e1, magenta Cyp2f2, white artefact, grey neither)
    k = 4
    comp = np.zeros(a[0][::k, ::k].shape + (3,))
    for c, chans in [(0, [1]), (1, [0, 2])]:
        v = la[c][::k, ::k]
        lo, hi = np.percentile(v[tissue[::k, ::k]], [1, 99.5])
        for ch in chans:
            comp[..., ch] = np.clip((v - lo) / (hi - lo), 0, 1)
    seg = np.zeros_like(comp)
    seg[tissue[::k, ::k]] = 0.25
    seg[pos["Cyp2e1"][::k, ::k]] = (0.1, 0.85, 0.1)
    seg[pos["Cyp2f2"][::k, ::k]] = (0.85, 0.1, 0.85)
    seg[art[::k, ::k]] = 1.0
    fig, ax = plt.subplots(1, 2, figsize=(16, 8))
    ax[0].imshow(comp); ax[1].imshow(seg)
    for x in ax:
        x.axis("off")
    rr = row
    fig.suptitle(f"{r.file}  [{md.group}]  Cyp2e1+ {rr['pct_cyp2e1']:.1f}%  "
                 f"Cyp2f2+ {rr['pct_cyp2f2']:.1f}%  artefact {rr['pct_artefact']:.1f}%",
                 family="Arial")
    plt.savefig(os.path.join(out_dir, "qc_area", r.file + ".png"), dpi=80, bbox_inches="tight")
    plt.close(fig)
    print(f"{r.file:45s} {md.group}  e1 {rr['pct_cyp2e1']:5.1f}  f2 {rr['pct_cyp2f2']:5.1f}  "
          f"neither {rr['pct_neither']:5.1f}  art {rr['pct_artefact']:4.1f}", flush=True)
    return row


import multiprocessing as mp
with mp.get_context("fork").Pool(min(9, len(acq))) as pool:  # fork: workers inherit acq/meta
    rows = pool.map(process, [r for _, r in acq.iterrows()])

df = pd.DataFrame(rows).sort_values(["group", "sample", "scan_date"])
df.to_csv(os.path.join(out_dir, "fish_zone_area_per_slide.csv"), index=False)
