"""Compare two sets of MOFA models factor by factor (21 Dec 2026, task 28).
Usage: python mofa_compare_20261221.py REF_DIR NEW_DIR [FACTORS...]
For each factor count: |r| between every reference and new factor (scores Z over the 43 mice),
best match per reference factor, the sign, and the weight correlation over shared features per
view (lipids are compared on the features both models carry). Prints one table per model.
"""
import sys
import h5py
import numpy as np

ref_dir, new_dir = sys.argv[1], sys.argv[2]
ks = [int(k) for k in sys.argv[3:]] or list(range(5, 16))


def load(path):
    f = h5py.File(path, "r")
    samples = [s.decode() for s in f["samples"]["single_group"][()]]
    z = f["expectations"]["Z"]["single_group"][()]          # factors x samples
    w = {v: f["expectations"]["W"][v][()] for v in f["expectations"]["W"]}  # factors x features
    feats = {v: [x.decode() for x in f["features"][v][()]] for v in f["features"]}
    r2 = {v: f["variance_explained"]["r2_per_factor"]["single_group"][()] for v in ["single_group"]}
    return samples, z, w, feats, f["variance_explained"]["r2_per_factor"]["single_group"][()], \
        [v.decode() for v in f["views"]["views"][()]]


for k in ks:
    a = load(f"{ref_dir}/mofa_res_{k}factor.hdf5")
    b = load(f"{new_dir}/mofa_res_{k}factor.hdf5")
    order = [b[0].index(s) for s in a[0]]
    zb = b[1][:, order]
    na, nb = a[1].shape[0], zb.shape[0]
    c = np.corrcoef(np.vstack([a[1], zb]))[:na, na:]
    print(f"\n== {k} factors requested: ref keeps {na}, new keeps {nb} (ref -> best new match)")
    for i in range(na):
        j = int(np.argmax(np.abs(c[i])))
        sign = np.sign(c[i, j])
        wr = []
        for v in a[2]:
            fa, fb = a[3][v], b[3][v]
            shared = sorted(set(fa) & set(fb))
            pa = {x: n for n, x in enumerate(fa)}
            pb = {x: n for n, x in enumerate(fb)}
            wa = a[2][v][i][[pa[x] for x in shared]]
            wb = b[2][v][j][[pb[x] for x in shared]]
            wr.append(f"{v[:5]} {sign * np.corrcoef(wa, wb)[0, 1]:+.3f}")
        print(f"  F{i + 1:<2} -> F{j + 1:<2} |r_Z| {abs(c[i, j]):.4f} sign {int(sign):+d} | W: " + ", ".join(wr))
