"""Input of Figure 4I: the two Experiment 4 cores shown (female core 05, male core 02), cut to one square each.

For each core this writes, on a 400 x 400 MALDI-pixel square (15 um pixels, 6.0 mm) centred on the core's tissue:
  - the RMS-normalised intensity of the four Figure 4 lipids (layers/RMS_intensities of the analysed AnnData),
  - the core mask, the tissue flag, the FISH zone and the FISH values the analysis stored per pixel (obs fish_Cyp2e1 and
    fish_Cyp2f2), which set the shared display limits,
  - Cyp2e1 (channel 2) and Cyp2f2 (channel 1) of the FISH image of record, resampled onto the same square at 4 output
    pixels per MALDI pixel (3.75 um) with the notebook's Affinder matrix and bilinear interpolation.

The FISH image of record is the copy inside James_Expt4_update.tar (data/maldi_msi/README.md). The copy in
Expt4_new/FISH_images/ has a different Cyp2f2 channel and does not reproduce the stored values, so this script stops
unless the FISH it reads reproduces obs fish_Cyp2e1 and fish_Cyp2f2 of every pixel of the six cores exactly.

Pixel rows and columns are (spatial - minimum) / 15 rounded to the nearest integer. The notebook floors the same
quotient, which drops a pixel into the row above wherever floating point leaves it a hair under an integer; the FISH
check below repeats the notebook's floor so that it compares like with like.

Usage: python derive_expt4_fig4ij.py ANALYSED_FISH_H5AD FISH_TIFF AFFINE_TXT OUT_NPZ
  ANALYSED_FISH_H5AD  anndatas/expt4_analysed_fish_20260803.h5ad from Expt4_new/anndatas.zip (extracted)
  FISH_TIFF           James_Expt4_update/FISH_images/Image_20260612_FISH_postMALDI_15.tif (extracted from the tar)
  AFFINE_TXT          FISH_images/affine_FISH_global.txt (identical in both copies)
"""
import os, sys, hashlib, h5py, numpy as np, tifffile
from scipy.ndimage import affine_transform, map_coordinates

H5, TIFF, AFFINE, OUT = sys.argv[1:5]
CORES = {"05": "Female", "02": "Male"}
ALL_CORES = ["01", "02", "03", "04", "05", "06"]
# The ions the figure draws. The first four are the ones Figure 4 carried until 1 January 2027; PI 34:2 and
# PE 38:6 joined them when Figure 4F and 4G became five imaged lipids (PI 40:6 is no longer drawn but is kept
# here, because Figure S16 and the zone-pixel checks read it). New ions go on the end, so that the plane order
# of ions_<core> stays the order of ion_ids and an older reader keeps finding the first four where they were.
IONS = {"3653": "CerP 40:1;O2", "3735": "SM 40:1;O2", "3827": "PI 36:2", "3936": "PI 40:6",
        "3801": "PI 34:2", "3723": "PE 38:6"}
SQUARE, UPSAMPLE, DOWNSAMPLE = 400, 4, 4      # MALDI pixels per side; FISH output pixels per MALDI pixel; notebook FISH_DS
CH_CYP2E1, CH_CYP2F2 = 2, 1                    # notebook: 0 Hoechst, 1 Cyp2f2 (periportal), 2 Cyp2e1 (pericentral)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def col(group, name):
    g = group[name]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][()]])
        return cats[g["codes"][()]]
    v = g[()]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v]) if v.dtype == object else v


f = h5py.File(H5, "r")
obs = f["obs"]
roi = col(obs, "ROI").astype(str)
spatial = f["obsm/spatial"][()]
tissue = col(obs, "tissue_pixel").astype(bool)
zone = col(obs, "fish_zone").astype(str)
stored = {CH_CYP2E1: col(obs, "fish_Cyp2e1").astype(float), CH_CYP2F2: col(obs, "fish_Cyp2f2").astype(float)}
ids = col(f["var"], "id").astype(str)
cores = np.isin(roi, ALL_CORES)
xy_min = spatial[cores].min(0)
quotient = (spatial - xy_min) / 15.0
row, column = np.round(quotient[:, 1]).astype(int), np.round(quotient[:, 0]).astype(int)

# FISH: the image of record must reproduce the stored per-pixel values (notebook: flip left-right, downsample 4,
# warp onto the MALDI raster with the inverse of the saved matrix, bilinear, read at the floored pixel position)
fish = tifffile.imread(TIFF)[:, :, ::-1]
matrix = np.loadtxt(AFFINE, delimiter=",")
floor_row, floor_col = np.floor(quotient[cores, 1]).astype(int), np.floor(quotient[cores, 0]).astype(int)
shape = (floor_row.max() + 1, floor_col.max() + 1)
for ch, name in ((CH_CYP2E1, "fish_Cyp2e1"), (CH_CYP2F2, "fish_Cyp2f2")):
    warped = affine_transform(fish[ch][::DOWNSAMPLE, ::DOWNSAMPLE].astype(np.float32), np.linalg.inv(matrix),
                              output_shape=shape, order=1, cval=0.0)[floor_row, floor_col]
    known = np.isfinite(stored[ch][cores])
    diff = np.abs(warped[known] - stored[ch][cores][known]).max()
    if diff > 1e-3:
        sys.exit(f"{TIFF} does not reproduce obs {name} (max difference {diff}); use the FISH image of record")
    print(f"{name}: reproduced for {int(known.sum())} pixels (max difference {diff:.2g})")

ion_columns = [int(np.where(ids == i)[0][0]) for i in IONS]
layer = f["layers/RMS_intensities"]
inverse = np.linalg.inv(matrix)
out = dict(cores=np.array(list(CORES)), sexes=np.array(list(CORES.values())), ion_ids=np.array(list(IONS)),
           ion_names=np.array(list(IONS.values())), square=SQUARE, upsample=UPSAMPLE, pixel_um=15.0,
           fish_channels=np.array(["Cyp2e1", "Cyp2f2"]),
           sources=np.array([f"{os.path.basename(p)} sha256 {sha256(p)}" for p in (H5, TIFF, AFFINE)]))
# pooled stored FISH values of the tissue pixels of the two cores shown, by zone, for the shared display limits
shown = np.isin(roi, list(CORES)) & tissue
for ch, key in ((CH_CYP2E1, "Cyp2e1"), (CH_CYP2F2, "Cyp2f2")):
    for z in ("pericentral", "periportal"):
        out[f"stored_{key}_{z}"] = stored[ch][shown & (zone == z)].astype(np.float32)
for core in CORES:
    m = (roi == core) & tissue
    cy, cx = int(round(row[m].mean())), int(round(column[m].mean()))
    r0, c0 = cy - SQUARE // 2, cx - SQUARE // 2
    sel = np.where((roi == core) & (row >= r0) & (row < r0 + SQUARE) & (column >= c0) & (column < c0 + SQUARE))[0]
    if len(sel) != int((roi == core).sum()):
        sys.exit(f"core {core} does not fit in a {SQUARE}-pixel square")
    rr, cc = row[sel] - r0, column[sel] - c0
    ions = np.full((len(IONS), SQUARE, SQUARE), np.nan, np.float32)
    block = layer[sel.min():sel.max() + 1, :]
    ions[:, rr, cc] = block[sel - sel.min()][:, ion_columns].T
    in_core = np.zeros((SQUARE, SQUARE), bool); in_core[rr, cc] = True
    in_tissue = np.zeros((SQUARE, SQUARE), bool); in_tissue[rr, cc] = tissue[sel]
    zones = np.zeros((SQUARE, SQUARE), np.uint8)    # 0 unassigned, 1 pericentral, 2 periportal
    zones[rr, cc] = np.select([zone[sel] == "pericentral", zone[sel] == "periportal"], [1, 2], 0)
    n = SQUARE * UPSAMPLE
    grid = r0 - 0.5 + (np.arange(n) + 0.5) / UPSAMPLE, c0 - 0.5 + (np.arange(n) + 0.5) / UPSAMPLE
    gr, gc = np.meshgrid(*grid, indexing="ij")
    full = DOWNSAMPLE * np.tensordot(inverse, np.stack([gr, gc, np.ones_like(gr)]), axes=1)[:2]
    for ch, key in ((CH_CYP2E1, "Cyp2e1"), (CH_CYP2F2, "Cyp2f2")):
        out[f"fish_{key}_{core}"] = np.round(map_coordinates(fish[ch].astype(np.float32), full, order=1, cval=0)).astype(np.uint16)
    out[f"ions_{core}"], out[f"core_{core}"], out[f"tissue_{core}"], out[f"zone_{core}"] = ions, in_core, in_tissue, zones
    out[f"origin_{core}"] = np.array([r0, c0])
    print(f"core {core}: square origin row {r0} column {c0}, {len(sel)} pixels, {int(in_tissue.sum())} tissue")
np.savez_compressed(OUT, **out)
print("wrote", OUT)
