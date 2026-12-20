"""Per-pixel table of the six Experiment 4 cores for the Cyp2f2-free zoning check (Figure S23A-B).

Reads the two analysed AnnData files inside anndatas.zip without extracting them and writes, for every pixel of
cores 01-06: core, coordinates, tissue flag, FISH zone (Cyp2e1/Cyp2f2 balance, from the FISH file), Leiden pass-2
cluster and Leiden zone (from the Leiden file) and the RMS-normalised intensity of taurocholate (m/z 514.28,
[M-H]- 514.2844), the bile-duct marker used to orient the Leiden clusters without any FISH marker.

Usage: python derive_expt4_pixels.py ANNDATAS_ZIP OUT_CSV_GZ DIR_WITH_zipseek_lib
"""
import sys, io, gzip, csv, h5py, numpy as np
sys.path.insert(0, sys.argv[3])
from zipseek_lib import Seekable
ZIP, OUT = sys.argv[1], sys.argv[2]
CORES = ["01", "02", "03", "04", "05", "06"]
TAUROCHOLATE_MZ = 514.2844

def open_member(name):
    return h5py.File(io.BufferedReader(Seekable(ZIP, "anndatas/" + name), buffer_size=1 << 20), "r")

def col(group, name):
    g = group[name]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][()]])
        return cats[g["codes"][()]]
    v = g[()]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v]) if v.dtype == object else v

fish = open_member("expt4_analysed_fish_20260803.h5ad")
lei = open_member("expt4_analysed_leiden_20260803.h5ad")
f_obs, l_obs = fish["obs"], lei["obs"]
roi = col(l_obs, "ROI").astype(str)
for k in ("ROI", "x_pixel", "y_pixel", "tissue_pixel"):
    if not np.array_equal(col(f_obs, k), col(l_obs, k)):
        sys.exit(f"FISH and Leiden files differ in obs/{k}")
x, y = col(l_obs, "x_pixel").astype(int), col(l_obs, "y_pixel").astype(int)
tissue = col(l_obs, "tissue_pixel").astype(bool)
fish_zone, maldi_zone = col(f_obs, "fish_zone").astype(str), col(l_obs, "maldi_zone").astype(str)
cluster = col(l_obs, "leiden_pass2").astype(str)
low, high, ids = col(lei["var"], "mz_low"), col(lei["var"], "mz_high"), col(lei["var"], "id").astype(str)
j = np.where((low <= TAUROCHOLATE_MZ) & (high >= TAUROCHOLATE_MZ))[0]
if len(j) != 1:
    sys.exit(f"expected one ion window containing m/z {TAUROCHOLATE_MZ}, found {len(j)}")
j = int(j[0])
print("taurocholate ion", ids[j], low[j], high[j], flush=True)
layer = lei["layers/RMS_intensities"]
n = layer.shape[0]
tc = np.empty(n)
for s in range(0, n, 50000):
    tc[s:s + 50000] = layer[s:s + 50000, j]
keep = np.isin(roi, CORES)
order = np.lexsort((x[keep], y[keep], roi[keep]))
idx = np.where(keep)[0][order]
with gzip.open(OUT, "wt", newline="", compresslevel=9) as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["core", "x_pixel", "y_pixel", "tissue_pixel", "fish_zone", "leiden_pass2", "maldi_zone", "rms_514.28"])
    for i in idx:
        w.writerow([roi[i], x[i], y[i], int(tissue[i]), fish_zone[i], cluster[i], maldi_zone[i], "%.6g" % tc[i]])
print("wrote", len(idx), "pixels to", OUT)
