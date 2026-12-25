#!/usr/bin/env python3
"""Segment each GDX csb177 RNA-FISH section into pericentral (PC) and
periportal (PP) tissue, with a rule that does not depend on a slide's
intensity scale, and report % of each per section and per 1 mm tile.

usage: python -I fish_zone_segment.py <level_dir> <acquisition.tsv> <samples.csv> <out_dir> <parts_dir> <file>
       python -I fish_zone_segment.py --gather <parts_dir> <out_dir>
writes <parts_dir>/<file>.{slide,tiles}.csv and .map.npz (overview label map),
       <out_dir>/qc_segment/<file>.png;
       after --gather: segment_per_slide.csv, segment_tiles.csv

Rule, per slide (2.6 um/px):
  1. Tissue mask as in fish_zone_area.py (Otsu on log(FITC+Cy3), sinusoid
     holes filled, larger lumens left out). Slide / coverslip edges and scan-frame
     bands along the image border are removed (drop_scan_edge_artefacts;
     added 2026-12-09: <= 5.6% of tissue per slide, % PP moved <= 0.3 points).
     Then a 40 um edge band and the brightest 0.5% of pixels in either
     channel (folds, vessel walls, debris) are excluded.
  2. Each probe is smoothed (8 um, about one hepatocyte) and standardised
     against its own neighbourhood: z = (I - local mean) / local SD over
     200 um (a few lobules), from linear intensities inside tissue.
  3. Pixel is PC if z(Cyp2e1) > z(Cyp2f2), else PP. Every analysed pixel gets
     one identity, so % PC + % PP = 100.
Why this is scale-free: a per-slide (or slowly varying) change I' = a*I + b
leaves z unchanged, so the segmentation is identical. For a two-state signal
the fraction of pixels above the local mean equals the fraction in the high
state whatever the contrast. That is the property Otsu thresholds lack.

Cyp2f2 expression is lower in male GDX than male sham (gdx_sci), so lower
Cyp2f2 contrast is expected biology. Lower expression over a constant
background is I = a*expr + b with smaller a, which local z cancels exactly.
Two single-probe rules are reported alongside:
  e1only: PC if z(Cyp2e1) > 0 (Cyp2e1 is unchanged in GDX; this rule does
          not see Cyp2f2 at all)
  f2only: PP if z(Cyp2f2) > 0

Built-in check: each slide is also segmented after (a) per-channel gain and
offset (Cyp2e1 x0.5 +200, Cyp2f2 x2 +500) and (b) Cyp2f2 log-contrast halved
around its tissue median (about the GDX contrast drop), and (c) white noise
added to Cyp2f2 with SD equal to its own tissue SD. The % PP under each is
reported next to the real value.

Tiles: the analysed region is cut into 1 mm x 1 mm squares. Tiles with < 50%
analysed tissue are dropped. % PP per tile tests whether a slide's value holds
across the section or comes from one region.

The 2026-11-24 scan of CSB177_41 is excluded (user, 2026-12-08). Only the
2026-12-04 rescan (_new) is used.
"""
import os
import re
import sys

import numpy as np
from scipy import ndimage as ndi
from skimage import filters, morphology

DS = 2
SMOOTH_UM = 8.0
LOCAL_UM = 200.0
HOLE_UM2 = 2000.0
MIN_TISSUE_UM2 = 2e5
EDGE_UM = 40.0
BRIGHT_Q = 0.995
THIN_UM = 60.0       # opening radius: bridges thinner than ~120 um are broken
THICK_MIN_MM2 = 2.0  # pieces smaller than this are dropped
EDGE_PIECE_FRAC = 0.10  # border-touching pieces smaller than this share of tissue are dropped
BORDER_UM = 300.0    # tissue this close to the scanned-image border is dropped
MAP_K = 2            # overview map down-sampling (5.2 um/px)
TILE_UM = 1000.0
MIN_TILE_FRAC = 0.5
EXCLUDE = {"Image_20261124_CSB177_41_Cyp2e1_Cyp2f2"}
# fcgl paper zone x sex palette (repo scripts/core/zonation_update_fcg.R:
# OPC/OPP/TPC/TPP): pericentral dark, periportal light; female red, male blue
ZONE_SEX_COLS = {"female": {"PC": "#bf2e2e", "PP": "#ff6969"},
                 "male": {"PC": "#205cbc", "PP": "#7ba7ff"}}


def hex_rgb(h):
    return tuple(int(h[i:i + 2], 16) / 255 for i in (1, 3, 5))


def block_mean(a, k):
    h, w = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    return a[:h, :w].reshape(h // k, k, w // k, k).mean(axis=(1, 3))


def tissue_mask(a, um):
    s = ndi.gaussian_filter(np.log1p(a[0] + a[1]), 2)
    t = filters.threshold_otsu(s[::4, ::4])
    tis = morphology.closing(s > t, morphology.disk(2))
    tis = morphology.remove_small_holes(tis, max_size=int(HOLE_UM2 / um**2))
    lab, n = ndi.label(tis)
    sizes = ndi.sum(tis, lab, np.arange(1, n + 1))
    tis = np.isin(lab, 1 + np.flatnonzero(sizes * um**2 >= MIN_TISSUE_UM2))
    return drop_scan_edge_artefacts(tis, um)


def drop_scan_edge_artefacts(tis, um):
    """Remove slide / coverslip edges and scan-frame bands that Otsu picks up as
    tissue. They run along the border of the scanned image, while sections sit
    inside it. At 4x down-sampling, after an opening that breaks bridges
    thinner than ~2*THIN_UM:
      (a) pieces touching the image border that are < EDGE_PIECE_FRAC of the
          tissue are dropped (separate frames / strips);
      (b) everything within BORDER_UM of the image border is dropped
          (strips joined to the section; also cut-off tissue at the scan edge);
      (c) remaining pieces < THICK_MIN_MM2 are dropped; the rest is grown back
          by the opening radius so true section borders are not eroded."""
    k = 4
    uk = um * k
    small = tis[::k, ::k]
    r = max(1, round(THIN_UM / uk))
    o = morphology.opening(small, morphology.disk(r))
    lab, n = ndi.label(o)
    tot = o.sum()
    keep = np.zeros_like(o)
    for i, sl in enumerate(ndi.find_objects(lab)):
        c = lab == i + 1
        border = sl[0].start == 0 or sl[1].start == 0 or sl[0].stop == o.shape[0] or sl[1].stop == o.shape[1]
        if border and c.sum() < EDGE_PIECE_FRAC * tot:
            continue
        keep |= c
    b = max(1, round(BORDER_UM / uk))

    def clip(m):
        m[:b, :] = 0; m[-b:, :] = 0; m[:, :b] = 0; m[:, -b:] = 0
        return m
    keep = clip(keep)
    lab, n = ndi.label(keep)
    sizes = ndi.sum(keep, lab, np.arange(1, n + 1)) * uk ** 2 / 1e6
    keep = np.isin(lab, 1 + np.flatnonzero(sizes >= THICK_MIN_MM2))
    keep = clip(morphology.dilation(keep, morphology.disk(r + 1)))
    keep = np.kron(keep, np.ones((k, k), bool))[:tis.shape[0], :tis.shape[1]]
    return tis & keep


def local_z(x, tf, wsum, um):
    sm = ndi.gaussian_filter(x, SMOOTH_UM / um) * tf
    mu = ndi.gaussian_filter(sm, LOCAL_UM / um) / wsum
    var = ndi.gaussian_filter(sm * sm, LOCAL_UM / um) / wsum - mu * mu
    return (sm - mu) / np.sqrt(np.maximum(var, 1e-12))


def segment(a, um, tissue, rule="both"):
    """Return (pc mask, analysed mask) for linear 2-channel image a.
    rule both: PC if z(Cyp2e1) > z(Cyp2f2); e1: PC if z(Cyp2e1) > 0;
    f2: PP if z(Cyp2f2) > 0 (else PC)."""
    tf = tissue.astype(np.float32)
    wsum = ndi.gaussian_filter(tf, LOCAL_UM / um) + 1e-6
    z0 = local_z(a[0], tf, wsum, um) if rule in ("both", "e1") else None
    z1 = local_z(a[1], tf, wsum, um) if rule in ("both", "f2") else None
    core = ndi.binary_erosion(tissue, iterations=max(1, round(EDGE_UM / um)))
    bright = (a[0] > np.quantile(a[0][tissue], BRIGHT_Q)) | (a[1] > np.quantile(a[1][tissue], BRIGHT_Q))
    analysed = core & ~bright
    pc = {"both": lambda: z0 > z1, "e1": lambda: z0 > 0, "f2": lambda: z1 <= 0}[rule]()
    return pc & analysed, analysed


CFG = {}


def process(r):
    import tifffile
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    img = tifffile.imread(os.path.join(CFG["level_dir"], r.file + ".ome.tif"))
    assert abs(img.shape[2] - r.size_x / 2) <= 1, (r.file, img.shape)
    um = r.phys_um * 2 * DS
    # FITC and Cy3 planes: 0 and 1 in the two-channel csb177 scans; given in the acquisition
    # table for scans that also carry DAPI (csb327)
    planes = [int(getattr(r, "plane0", 0)), int(getattr(r, "plane1", 1))]
    assert img.shape[0] == 2 or hasattr(r, "plane0"), (r.file, img.shape, "plane0/plane1 missing")
    a = np.stack([block_mean(img[c].astype(np.float32), DS) for c in planes])
    del img
    tissue = tissue_mask(a, um)
    pc, an = segment(a, um, tissue)
    n = an.sum()
    pct_pp = 100 * (an & ~pc).sum() / n
    # label map for the overview figure: 0 background, 1 excluded tissue, 2 PC, 3 PP
    lab = np.zeros(tissue.shape, np.uint8)
    lab[tissue] = 1; lab[an & pc] = 2; lab[an & ~pc] = 3
    np.savez_compressed(os.path.join(CFG["parts_dir"], r.file + ".map.npz"),
                        lab=lab[::MAP_K, ::MAP_K], um=um * MAP_K, pct_pp=pct_pp)

    # synthetic batch distortions, same tissue mask
    b = a.copy(); b[0] = b[0] * 0.5 + 200; b[1] = b[1] * 2.0 + 500
    pc_aff, _ = segment(b, um, tissue)
    b = a.copy(); lg = np.log1p(b[1]); m = np.median(lg[tissue]); b[1] = np.expm1(m + 0.5 * (lg - m))
    pc_con, _ = segment(b, um, tissue)
    # noise: white noise on Cy3 with SD = the tissue SD of Cy3 itself (halves
    # its SNR at most), fixed seed
    b = a.copy(); rng = np.random.default_rng(0)
    b[1] = b[1] + rng.normal(0, a[1][tissue].std(), b[1].shape).astype(np.float32)
    pc_noise, _ = segment(b, um, tissue)
    del b
    pc_e1, _ = segment(a, um, tissue, "e1")
    pc_f2, _ = segment(a, um, tissue, "f2")

    sid = "csb{}_{}".format(*re.search(r"CSB(177|327)_(\d+)", r.file).groups())
    md = CFG["meta"].loc[CFG["meta"].sequencing_name == sid].iloc[0]
    base = dict(file=r.file, sample=sid, group=md.group, pump_status=md.pump_status,
                scan_date=r.file.split("_")[1])
    slide = dict(base, analysed_mm2=n * um**2 / 1e6,
                 pct_pc=100 - pct_pp, pct_pp=pct_pp,
                 pct_pp_affine=100 * (an & ~pc_aff).sum() / n,
                 pct_pp_cy3_contrast_half=100 * (an & ~pc_con).sum() / n,
                 pct_pp_cy3_noise=100 * (an & ~pc_noise).sum() / n,
                 pct_pp_rule_e1only=100 * (an & ~pc_e1).sum() / n,
                 pct_pp_rule_f2only=100 * (an & ~pc_f2).sum() / n,
                 agree_e1only=100 * (pc == pc_e1)[an].mean(),
                 agree_f2only=100 * (pc == pc_f2)[an].mean(),
                 pixels_changed_affine=100 * (pc != pc_aff)[an].mean(),
                 pixels_changed_contrast=100 * (pc != pc_con)[an].mean())

    t = max(1, round(TILE_UM / um))
    tiles = []
    H, W = an.shape
    for i in range(0, H - t + 1, t):
        for j in range(0, W - t + 1, t):
            aa = an[i:i + t, j:j + t]
            if aa.mean() < MIN_TILE_FRAC:
                continue
            tiles.append(dict(base, tile_row=i // t, tile_col=j // t,
                              pct_pp=100 * (aa & ~pc[i:i + t, j:j + t]).sum() / aa.sum()))
    slide["n_tiles"] = len(tiles)
    tp = np.array([x["pct_pp"] for x in tiles])
    slide.update(tile_pct_pp_median=float(np.median(tp)), tile_pct_pp_q25=float(np.quantile(tp, 0.25)),
                 tile_pct_pp_q75=float(np.quantile(tp, 0.75)))

    # QC: composite | segmentation in the paper's zone x sex palette (PC dark,
    # PP light; female red, male blue; grey = excluded tissue) | tile map of % PP
    k = 4
    tis = tissue[::k, ::k]
    comp = np.zeros(tis.shape + (3,))
    for c, chans in [(0, [1]), (1, [0, 2])]:
        v = np.log1p(a[c][::k, ::k])
        lo, hi = np.percentile(v[tis], [1, 99.5])
        for ch in chans:
            comp[..., ch] = np.clip((v - lo) / (hi - lo), 0, 1)
    seg = np.zeros_like(comp)
    seg[tis] = 0.3
    sex = "female" if md.group.startswith("f") else "male"
    seg[(an & pc)[::k, ::k]] = hex_rgb(ZONE_SEX_COLS[sex]["PC"])
    seg[(an & ~pc)[::k, ::k]] = hex_rgb(ZONE_SEX_COLS[sex]["PP"])
    tm = np.full((H // t + 1, W // t + 1), np.nan)
    for x in tiles:
        tm[x["tile_row"], x["tile_col"]] = x["pct_pp"]
    fig, ax = plt.subplots(1, 3, figsize=(21, 6.5))
    ax[0].imshow(comp); ax[1].imshow(seg)
    im = ax[2].imshow(tm, cmap="viridis", vmin=30, vmax=70)
    plt.colorbar(im, ax=ax[2], fraction=0.04, label="% periportal per 1 mm tile")
    for x in ax:
        x.axis("off")
    fig.suptitle(f"{r.file}  [{md.group}]  PC {slide['pct_pc']:.1f}%  PP {pct_pp:.1f}%  "
                 f"(affine {slide['pct_pp_affine']:.1f}, Cy3 contrast/2 {slide['pct_pp_cy3_contrast_half']:.1f})  "
                 f"tiles {len(tiles)}", family="Arial")
    plt.savefig(os.path.join(CFG["qc_dir"], r.file + ".png"), dpi=70, bbox_inches="tight")
    plt.close(fig)
    return slide, tiles


def main():
    import pandas as pd
    if sys.argv[1] == "--gather":
        pdir, out_dir = sys.argv[2:4]  # optional 4th argument: number of sections (default 17)
        fs = sorted(os.listdir(pdir))
        s = pd.concat([pd.read_csv(os.path.join(pdir, f)) for f in fs if f.endswith(".slide.csv")])
        t = pd.concat([pd.read_csv(os.path.join(pdir, f)) for f in fs if f.endswith(".tiles.csv")])
        n_exp = int(sys.argv[4]) if len(sys.argv) > 4 else 17
        assert s.file.nunique() == n_exp and s["sample"].is_unique, s.file.tolist()
        s.sort_values(["group", "sample"]).to_csv(os.path.join(out_dir, "segment_per_slide.csv"), index=False)
        t.to_csv(os.path.join(out_dir, "segment_tiles.csv"), index=False)
        return
    level_dir, acq_tsv, meta_xlsx, out_dir, pdir, slide = sys.argv[1:7]
    assert slide not in EXCLUDE, f"{slide} is excluded"
    CFG.update(level_dir=level_dir, parts_dir=pdir, qc_dir=os.path.join(out_dir, "qc_segment"),
               meta=pd.read_csv(meta_xlsx))
    os.makedirs(CFG["qc_dir"], exist_ok=True); os.makedirs(pdir, exist_ok=True)
    acq = pd.read_csv(acq_tsv, sep="\t")
    assert (acq.ch0 == "FITC").all() and (acq.ch1 == "Cy3").all(), "unexpected channel order"
    s, t = process(acq.loc[acq.file == slide].iloc[0])
    pd.DataFrame([s]).to_csv(os.path.join(pdir, slide + ".slide.csv"), index=False)
    pd.DataFrame(t).to_csv(os.path.join(pdir, slide + ".tiles.csv"), index=False)


if __name__ == "__main__":
    main()
