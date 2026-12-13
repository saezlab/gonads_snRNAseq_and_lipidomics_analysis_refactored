"""Per-mouse (ROI) x zone mean raw intensity of every ion, from the analysed Expt4 h5ad inside anndatas.zip."""
import sys, io, h5py, numpy as np, csv
sys.path.insert(0, sys.argv[4])
from zipseek_lib import Seekable
ZIP, MEMBER, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
h = h5py.File(io.BufferedReader(Seekable(ZIP, MEMBER), buffer_size=1 << 20), 'r')
def col(name):
    g = h['obs'][name]
    if isinstance(g, h5py.Group):
        c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g['categories'][()]]); return c[g['codes'][()]]
    return g[()]
obs_keys = list(h['obs'].keys()); print('obs', obs_keys, flush=True)
zone_keys = [k for k in obs_keys if 'zone' in k]
roi = col('ROI'); tis = col('tissue_pixel').astype(bool)
zones = {k: col(k) for k in zone_keys}
var = h['var']
def vcol(k):
    g = var[k]
    if isinstance(g, h5py.Group):
        c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g['categories'][()]]); return c[g['codes'][()]]
    v = g[()]; return np.array([x.decode() if isinstance(x, bytes) else x for x in v]) if v.dtype == object else v
ids, mzl, mzh = vcol('id'), vcol('mz_low'), vcol('mz_high')
X = h['raw/X']; n, p = X.shape
groups = {}
for k, z in zones.items():
    for r in np.unique(roi):
        for zz in ('pericentral', 'periportal'):
            m = (roi == r) & (z == zz) & tis
            if m.any(): groups[(k, r, zz)] = m
print({k: int(v.sum()) for k, v in groups.items()}, flush=True)
sums = {k: np.zeros(p) for k in groups}
blk = 20000
for s in range(0, n, blk):
    x = X[s:s + blk].astype(np.float64)
    for k, m in groups.items():
        mm = m[s:s + blk]
        if mm.any(): sums[k] += x[mm].sum(0)
    if s % 200000 == 0: print('rows', s, flush=True)
with open(OUT, 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['zone_method', 'core', 'zone', 'n_pixels', 'id', 'mz_low', 'mz_high', 'mean_intensity'])
    for (k, r, zz), m in groups.items():
        mu = sums[(k, r, zz)] / m.sum()
        for i in range(p):
            w.writerow([k, r, zz, int(m.sum()), ids[i], repr(float(mzl[i])), repr(float(mzh[i])), repr(float(mu[i]))])
print('done', OUT)
