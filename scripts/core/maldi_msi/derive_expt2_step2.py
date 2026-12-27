"""Expt2 step 2 (tifffile env): register the Cyp2f2 FISH channel to MALDI pixel space exactly as the analysis notebook did
(flip rows, nearest-neighbour affine with the saved Affinder matrix), check it reproduces the stored FISH zones, and write
the per-pixel table used for maldi_whole_section_zones and S16A-B."""
import sys, gzip, csv, numpy as np, tifffile, scipy.ndimage
STEP1, FISHDIR, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
d = dict(np.load(STEP1))  # load every array once; NpzFile item access re-reads the archive
SECT = {'slide2_sec3_female': ('slide2_section3.tif', 'slide2_sec3_female_affine_transform.txt', 13500),
        'slide5_sec2_male':   ('slide5_section2.tif', 'slide5_sec2_male_affine_transform.txt', 7500)}
roi, x, y = d['roi'], d['x'], d['y']
fish = np.full(len(roi), np.nan)
for r, (tif, aff, thr) in SECT.items():
    m = roi == r
    img = np.flip(tifffile.imread(f'{FISHDIR}/{tif}')[1], axis=0)
    A = np.loadtxt(f'{FISHDIR}/affinder/{aff}', delimiter=',')
    reg = scipy.ndimage.affine_transform(img, np.linalg.inv(A), output_shape=(y[m].max() + 1, x[m].max() + 1), order=0)
    fish[m] = reg[y[m], x[m]]
    zone = np.where(fish[m] > thr, 'periportal', 'pericentral')
    agree = (zone == d['fish_zone'][m]).mean()
    print(r, 'pixels', m.sum(), 'zone agreement with stored fish_zone', agree, flush=True)
    assert agree == 1.0, 'registration does not reproduce the stored zones'
keys = list(d['ion_keys'])
ions = [d[f'rms_{k}'] for k in keys]
tissue, fz, mz = d['tissue'], d['fish_zone'], d['maldi_zone']
with gzip.GzipFile(OUT, 'wb', mtime=0) as raw, __import__('io').TextIOWrapper(raw, newline='') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['section', 'x_pixel', 'y_pixel', 'tissue_pixel', 'fish_zone', 'maldi_zone', 'fish_cyp2f2'] + [f'rms_{k}' for k in keys])
    for i in range(len(roi)):
        w.writerow([roi[i], int(x[i]), int(y[i]), int(tissue[i]), fz[i], mz[i], int(fish[i])] + [f"{v[i]:.4g}" for v in ions])
print('done', OUT)
