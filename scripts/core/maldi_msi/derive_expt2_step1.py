"""Expt2 step 1 (h5py env): section x zone mean raw intensity for every ion, and a per-pixel table
(coordinates, tissue flag, FISH zone, RMS intensity of the Figure 4 ions) from the analysed h5ad."""
import sys, h5py, numpy as np, csv
H5, OUTDIR = sys.argv[1], sys.argv[2]
FIG4 = {'700.56': 700.5578, '771.63': 771.6299, '861.54': 861.5389, '862.54': 862.5443, '909.54': 909.5399}  # mz_low of the ions
h = h5py.File(H5, 'r')
def cat(g):
    c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g['categories'][()]]); return c[g['codes'][()]]
roi, fz, mz_ = cat(h['obs/ROI']), cat(h['obs/fish_zone']), cat(h['obs/maldi_zone'])
tis = h['obs/tissue_pixel'][()]; x, y = h['obs/x_pixel'][()], h['obs/y_pixel'][()]
ids = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in h['var/id'][()]])
lo, hi = h['var/mz_low'][()], h['var/mz_high'][()]
X = h['raw/X'][()]
with open(f'{OUTDIR}/expt2_section_zone_means.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n'); w.writerow(['zone_method', 'section', 'zone', 'n_pixels', 'id', 'mz_low', 'mz_high', 'mean_intensity'])
    for meth, z in (('fish_zone', fz), ('maldi_zone', mz_)):
        for r in np.unique(roi):
            for zz in ('pericentral', 'periportal'):
                m = (roi == r) & (z == zz) & tis
                mu = X[m].astype(np.float64).mean(0)
                for i in range(len(ids)): w.writerow([meth, r, zz, int(m.sum()), ids[i], repr(float(lo[i])), repr(float(hi[i])), repr(float(mu[i]))])
del X
R = h['layers/RMS_intensities'][()]
cols = {k: int(np.argmin(np.abs(lo - v))) for k, v in FIG4.items()}
for k, j in cols.items(): print(k, ids[j], lo[j], hi[j], flush=True)
np.savez_compressed(f'{OUTDIR}/expt2_pixels_step1.npz', roi=roi, x=x, y=y, tissue=tis, fish_zone=fz, maldi_zone=mz_,
                    **{f'rms_{k}': R[:, j] for k, j in cols.items()}, ion_ids=np.array([ids[j] for j in cols.values()]), ion_keys=np.array(list(cols)))
print('done')
