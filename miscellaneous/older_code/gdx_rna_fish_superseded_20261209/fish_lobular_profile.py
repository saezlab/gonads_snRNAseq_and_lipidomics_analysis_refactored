#!/usr/bin/env python3
"""Batch-independent Cyp2e1 / Cyp2f2 zonation readout for the GDX csb177
RNA-FISH slides: expression profiles along the central-portal lobular axis.

usage: python -I fish_lobular_profile.py <level_dir> <acquisition.tsv> <samples.csv> <out_dir> <parts_dir> <file>
       python -I fish_lobular_profile.py --gather <parts_dir> <out_dir>
writes <parts_dir>/, <out_dir>/qc_lobular/*.png; after --gather
       lobular_per_slide.csv, lobular_profiles.csv

Why: thresholded % area (fish_zone_area.py) tracks staining contrast across
slides (r = 0.86), so it cannot separate biology from staining batch. Here no
step depends on the absolute intensity scale of a slide:

  * Each probe is standardised against its own neighbourhood (linear
    intensity, local mean and SD over LOCAL_UM = 200 um, a few lobules):
    z = (I - mu_local) / sd_local. This cancels per-slide gain and offset
    exactly, and also tile shading and lobe-to-lobe brightness differences.
    (Global ranks were tried first: they put CV cores in one lobe and PV
    cores in another wherever brightness differed regionally.)
    Central-vein (CV) cores = top CORE_Q of z(Cyp2e1); portal (PV) cores =
    top CORE_Q of z(Cyp2f2), each probe on its own so that a probe's profile
    away from its own landmarks is not shaped by how they were chosen.
  * Each pixel gets a lobular coordinate r = d_CV / (d_CV + d_PV)
    (0 = central vein, 1 = portal), which is pure geometry.
  * Per probe, the median locally standardised intensity in each r bin is
    rescaled to 0-1 by its own min and max over bins. A batch change of the
    form I' = a*I + b (a > 0), even one varying slowly across the slide,
    cancels exactly.
  * Readouts from the normalised profiles: r50 (where each profile crosses
    0.5 = the domain boundary), transition width (r between 0.25 and 0.75),
    and % of tissue inside each domain (r < r50 Cyp2e1; r > r50 Cyp2f2).
    Lobule scale (median d_CV + d_PV, um) is geometry only.

Exclusions (quantile/geometry only): a 40 um band at the tissue edge (bright edge
artefact, see the QC overlays) and pixels above the 99.5th percentile in either
channel (folds, autofluorescent vessel walls, debris).
CORE_Q 0.05 is primary; 0.03 and 0.10 are run as a sensitivity check.
"""
import os
import re
import sys

import numpy as np
from scipy import ndimage as ndi
from skimage import filters, morphology

DS = 2               # block-mean on the level-13 export -> 2.6 um/px
SMOOTH_UM = 8.0      # per-channel smoothing before ranking (~1 hepatocyte)
SCORE_UM = 15.0      # extra smoothing of the score before core calling
LOCAL_UM = 200.0     # neighbourhood for local standardisation (a few lobules)
HOLE_UM2 = 2000.0    # tissue holes smaller than this are filled (sinusoids)
MIN_TISSUE_UM2 = 2e5
EDGE_UM = 40.0       # tissue-edge band excluded
BRIGHT_Q = 0.995     # pixels above this rank in either channel are excluded
MIN_CORE_UM2 = 300.0
CORE_QS = (0.05, 0.03, 0.10)   # first = primary
NBIN = 20
BINS = np.linspace(0, 1, NBIN + 1)
MIDS = (BINS[:-1] + BINS[1:]) / 2


def block_mean(a, k):
    h, w = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    return a[:h, :w].reshape(h // k, k, w // k, k).mean(axis=(1, 3))


def pct_rank(v):
    """Percentile rank in (0, 1]; ties share the lower rank (fine at this n)."""
    o = np.argsort(v, kind="stable")
    r = np.empty(v.size, np.float32)
    r[o] = np.arange(1, v.size + 1, dtype=np.float32) / v.size
    return r


def tissue_mask(a, um):
    s = ndi.gaussian_filter(np.log1p(a[0] + a[1]), 2)
    t = filters.threshold_otsu(s[::4, ::4])
    tis = morphology.closing(s > t, morphology.disk(2))
    tis = morphology.remove_small_holes(tis, max_size=int(HOLE_UM2 / um**2))
    lab, n = ndi.label(tis)
    sizes = ndi.sum(tis, lab, np.arange(1, n + 1))
    return np.isin(lab, 1 + np.flatnonzero(sizes * um**2 >= MIN_TISSUE_UM2))


def crossing(prof, level):
    """First r at which a profile crosses `level`, by linear interpolation.
    Cyp2e1 profiles fall with r, Cyp2f2 profiles rise; pass -prof/-level for
    rising profiles so the same falling-crossing logic applies."""
    below = np.flatnonzero(prof < level)
    if below.size == 0 or below[0] == 0:
        return np.nan
    j = below[0]
    x0, x1, y0, y1 = MIDS[j - 1], MIDS[j], prof[j - 1], prof[j]
    return float(x0 + (level - y0) * (x1 - x0) / (y1 - y0))


def lobular_metrics(a, um, tissue=None, keep_maps=False):
    """a: (2, H, W) LINEAR intensities (ch0 Cyp2e1, ch1 Cyp2f2) at `um` um/px.
    Returns (dict of metrics for each CORE_Q, dict of profiles, maps or None)."""
    if tissue is None:
        tissue = tissue_mask(a, um)
    # analysed region: tissue minus edge band minus bright outliers (ranks)
    core_t = ndi.binary_erosion(tissue, iterations=max(1, round(EDGE_UM / um)))
    # local standardisation (linear intensities, normalised convolution inside
    # tissue): z = (I - local mean) / local SD at LOCAL_UM. Exactly invariant
    # to per-slide gain and offset, and removes tile shading / lobe-to-lobe
    # brightness differences, so landmarks are found everywhere in the section.
    tf = tissue.astype(np.float32)
    wsum = ndi.gaussian_filter(tf, LOCAL_UM / um) + 1e-6
    z = []
    for c in range(2):
        sm = ndi.gaussian_filter(a[c], SMOOTH_UM / um) * tf
        mu = ndi.gaussian_filter(sm, LOCAL_UM / um) / wsum
        var = ndi.gaussian_filter(sm * sm, LOCAL_UM / um) / wsum - mu * mu
        z.append((sm - mu) / np.sqrt(np.maximum(var, 1e-12)))
    hi_raw = np.zeros(tissue.shape, bool)
    for c in range(2):
        hi_raw |= a[c] > np.quantile(a[c][tissue], BRIGHT_Q)
    analysed = core_t & ~hi_raw
    # landmarks from one probe each: CV cores = top CORE_Q of smoothed
    # z(Cyp2e1), PV cores = top CORE_Q of smoothed z(Cyp2f2); pixels in both
    # (folds, debris) are dropped. Each probe's profile at the opposite end of
    # the lobule is then not shaped by the landmark selection.
    sc = []
    for c in range(2):
        v = ndi.gaussian_filter(z[c] * tf, SCORE_UM / um)
        v[~tissue] = np.nan
        sc.append(v)

    out, profs, maps = {}, {}, None
    for q in CORE_QS:
        cores = []
        for c in range(2):
            m = (sc[c] >= np.quantile(sc[c][core_t], 1 - q)) & core_t
            cores.append(m)
        both = cores[0] & cores[1]
        for i, m in enumerate(cores):
            m = m & ~both
            m = morphology.opening(m, morphology.disk(max(1, round(4 / um))))
            cores[i] = morphology.remove_small_objects(m, max_size=int(MIN_CORE_UM2 / um**2))
        d_cv = ndi.distance_transform_edt(~cores[0]) * um
        d_pv = ndi.distance_transform_edt(~cores[1]) * um
        rr = d_cv / (d_cv + d_pv + 1e-9)
        sel = analysed & ~cores[0] & ~cores[1]
        rsel = rr[sel]
        b = np.clip(np.digitize(rsel, BINS) - 1, 0, NBIN - 1)
        order = np.argsort(b, kind="stable")
        cuts = np.searchsorted(b[order], np.arange(1, NBIN))
        prof_raw, prof_n = {}, {}
        for g, c in (("cyp2e1", 0), ("cyp2f2", 1)):
            # profile of the locally standardised intensity (shading-free), then
            # rescaled 0-1 over bins; raw linear medians kept for dynamic range
            med = np.array([np.median(x) if x.size else np.nan
                            for x in np.split(z[c][sel][order], cuts)])
            raw = np.array([np.median(x) if x.size else np.nan
                            for x in np.split(a[c][sel][order], cuts)])
            prof_raw[g] = raw
            prof_n[g] = (med - np.nanmin(med)) / (np.nanmax(med) - np.nanmin(med))
        e1, f2 = prof_n["cyp2e1"], prof_n["cyp2f2"]
        r50_e1 = crossing(e1, 0.5)
        r50_f2 = crossing(-f2, -0.5)
        w_e1 = crossing(e1, 0.25) - crossing(e1, 0.75)
        w_f2 = crossing(-f2, -0.75) - crossing(-f2, -0.25)
        # where the two normalised profiles cross (balance point)
        r_x = crossing(e1 - f2, 0.0)
        lob = (d_cv + d_pv)[sel]
        out[q] = dict(
            r50_cyp2e1=r50_e1, r50_cyp2f2=r50_f2, r_cross=r_x,
            width_cyp2e1=w_e1, width_cyp2f2=w_f2,
            pct_cyp2e1_domain=100 * np.mean(rsel < r50_e1),
            pct_cyp2f2_domain=100 * np.mean(rsel > r50_f2),
            lobule_um=float(np.median(lob)),
            n_cv_cores=int(ndi.label(cores[0])[1]), n_pv_cores=int(ndi.label(cores[1])[1]),
            pct_analysed=100 * sel.sum() / tissue.sum(),
            dyn_range_cyp2e1=float(np.nanmax(prof_raw["cyp2e1"]) / np.nanmin(prof_raw["cyp2e1"])),
            dyn_range_cyp2f2=float(np.nanmax(prof_raw["cyp2f2"]) / np.nanmin(prof_raw["cyp2f2"])),
        )
        profs[q] = dict(norm=prof_n, raw=prof_raw,
                        frac=np.bincount(b, minlength=NBIN) / b.size)
        if keep_maps and q == CORE_QS[0]:
            maps = dict(tissue=tissue, analysed=sel, cv=cores[0], pv=cores[1], r=rr)
    return out, profs, maps


CFG = {}  # set in main(); fork-started workers inherit it


def process(r):
        import tifffile
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        level_dir, meta, qc_dir = CFG["level_dir"], CFG["meta"], CFG["qc_dir"]
        img = tifffile.imread(os.path.join(level_dir, r.file + ".ome.tif"))
        assert abs(img.shape[2] - r.size_x / 2) <= 1, (r.file, img.shape)
        um = r.phys_um * 2 * DS
        a = np.stack([block_mean(img[c].astype(np.float32), DS) for c in range(2)])
        del img
        met, profs, maps = lobular_metrics(a, um, keep_maps=True)
        sid = "csb177_" + re.search(r"CSB177_(\d+)", r.file).group(1)
        md = meta.loc[meta.sequencing_name == sid].iloc[0]
        base = dict(file=r.file, sample=sid, group=md.group, pump_status=md.pump_status,
                    scan_date=r.file.split("_")[1], rescan="_new" in r.file)
        rows = [dict(base, core_q=q, **met[q]) for q in CORE_QS]
        prow = []
        for q in CORE_QS:
            for g in ("cyp2e1", "cyp2f2"):
                for k in range(NBIN):
                    prow.append(dict(base, core_q=q, probe=g, r_mid=MIDS[k],
                                     norm=profs[q]["norm"][g][k], raw=profs[q]["raw"][g][k],
                                     frac_px=profs[q]["frac"][k]))

        # QC: composite | lobular coordinate with CV (green) / PV (magenta) cores | profiles
        k = 4
        tis = maps["tissue"][::k, ::k]
        comp = np.zeros(tis.shape + (3,))
        for c, chans in [(0, [1]), (1, [0, 2])]:
            v = np.log1p(a[c][::k, ::k])
            lo, hi = np.percentile(v[tis], [1, 99.5])
            for ch in chans:
                comp[..., ch] = np.clip((v - lo) / (hi - lo), 0, 1)
        rim = plt.get_cmap("coolwarm")(maps["r"][::k, ::k])[..., :3]
        rim[~maps["analysed"][::k, ::k]] = 0.15
        rim[~tis] = 0
        rim[maps["cv"][::k, ::k]] = (0, 0.8, 0)
        rim[maps["pv"][::k, ::k]] = (0.85, 0, 0.85)
        fig = plt.figure(figsize=(20, 6.5))
        ax = [fig.add_subplot(1, 3, i + 1) for i in range(3)]
        ax[0].imshow(comp); ax[1].imshow(rim)
        for x in ax[:2]:
            x.axis("off")
        q0 = CORE_QS[0]
        for g, col in (("cyp2e1", "#1a9850"), ("cyp2f2", "#c51b7d")):
            ax[2].plot(MIDS, profs[q0]["norm"][g], color=col, label=g.capitalize())
            ax[2].axvline(met[q0]["r50_" + g], color=col, ls=":", lw=1)
        ax[2].set_xlabel("lobular coordinate r (0 = CV core, 1 = PV core)")
        ax[2].set_ylabel("normalised median intensity")
        ax[2].legend(frameon=False)
        m0 = met[q0]
        fig.suptitle(f"{r.file}  [{md.group}]  r50 Cyp2e1 {m0['r50_cyp2e1']:.2f}  "
                     f"r50 Cyp2f2 {m0['r50_cyp2f2']:.2f}  lobule {m0['lobule_um']:.0f} um  "
                     f"CV/PV cores {m0['n_cv_cores']}/{m0['n_pv_cores']}", family="Arial")
        plt.savefig(os.path.join(qc_dir, r.file + ".png"), dpi=70, bbox_inches="tight")
        plt.close(fig)
        print(f"{r.file:45s} {md.group}  r50 e1 {m0['r50_cyp2e1']:.3f}  f2 {m0['r50_cyp2f2']:.3f}  "
              f"lob {m0['lobule_um']:.0f}", flush=True)
        return rows, prow


def main():
    """Modes:
      <level_dir> <acquisition.tsv> <sci_metadata.xlsx> <out_dir> <file>
          one slide -> <parts_dir>/<file>.{metrics,profiles}.csv
          (submit one LSF job per slide: about 15 GB peak each; 18 at once
          exceed the 50 GB per-user limit on the login nodes)
      --gather <out_dir>
          concatenate parts -> lobular_per_slide.csv, lobular_profiles.csv
    """
    import pandas as pd
    if sys.argv[1] == "--gather":
        pdir, out_dir = sys.argv[2:4]
        parts = sorted(os.listdir(pdir))
        met = pd.concat([pd.read_csv(os.path.join(pdir, f)) for f in parts if f.endswith(".metrics.csv")])
        prof = pd.concat([pd.read_csv(os.path.join(pdir, f)) for f in parts if f.endswith(".profiles.csv")])
        assert met.file.nunique() == 18, f"expected 18 slides, got {met.file.nunique()}"
        met.sort_values(["core_q", "group", "sample", "scan_date"]) \
            .to_csv(os.path.join(out_dir, "lobular_per_slide.csv"), index=False)
        prof.to_csv(os.path.join(out_dir, "lobular_profiles.csv"), index=False)
        return
    level_dir, acq_tsv, meta_xlsx, out_dir, pdir, slide = sys.argv[1:7]
    qc_dir = os.path.join(out_dir, "qc_lobular")
    os.makedirs(qc_dir, exist_ok=True)
    os.makedirs(pdir, exist_ok=True)
    acq = pd.read_csv(acq_tsv, sep="\t")
    assert (acq.ch0 == "FITC").all() and (acq.ch1 == "Cy3").all(), "unexpected channel order"
    CFG.update(level_dir=level_dir, qc_dir=qc_dir, meta=pd.read_csv(meta_xlsx))
    r = acq.loc[acq.file == slide].iloc[0]
    rows, prow = process(r)
    pd.DataFrame(rows).to_csv(os.path.join(pdir, slide + ".metrics.csv"), index=False)
    pd.DataFrame(prow).to_csv(os.path.join(pdir, slide + ".profiles.csv"), index=False)


if __name__ == "__main__":
    main()
