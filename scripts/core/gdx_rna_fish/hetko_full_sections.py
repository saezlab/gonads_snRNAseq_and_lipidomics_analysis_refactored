"""All 12 csb327 sections in full at one scale: raw signal above its segmentation.
usage: python -I hetko_full_sections.py <level13_dir> <segment_maps_dir> <out.jpg>"""
import glob, sys
import numpy as np, tifffile, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 11})
LEV, MAPS, out = sys.argv[1:4]
G = [('WT', [3, 7, 15, 23, 27, 31]), ('hetKO', [4, 8, 11, 16, 28, 32])]
K = 8                                   # level 13 (1.3 um) -> 10.4 um per pixel
UM = 1.3 * K
LUT = np.array([[0, 0, 0], [.35, .35, .35], [0x20/255, 0x5c/255, 0xbc/255], [0x7b/255, 0xa7/255, 1]])
d = {}
for _, ids in G:
    for n in ids:
        im = tifffile.imread(glob.glob(f'{LEV}/*CSB327_{n}_*.tif')[0])[1:3].astype(np.float32)
        h, w = [s // K * K for s in im.shape[1:]]
        s = im[:, :h, :w].reshape(2, h // K, K, w // K, K).mean((2, 4)); del im
        z = np.load(glob.glob(f'{MAPS}/*CSB327_{n}_*.npz')[0]); lab = z['lab']   # 5.2 um per pixel
        hh, ww = min(s.shape[1], lab.shape[0] // 2), min(s.shape[2], lab.shape[1] // 2)
        s = s[:, :hh, :ww]; lab = lab[:hh * 2, :ww * 2]
        seg = LUT[lab].reshape(hh, 2, ww, 2, 3).mean((1, 3)); tis = lab[::2, ::2] >= 2
        rgb = np.zeros((hh, ww, 3))
        for c, chans in ((0, [1]), (1, [0, 2])):
            lo, hi = np.percentile(s[c][tis], [1, 99.5]); v = np.clip((s[c] - lo) / (hi - lo), 0, 1) ** .7
            for q in chans: rgb[..., q] = v
        d[n] = (rgb, seg, float(z['pct_pp']))
H, W = max(v[0].shape[0] for v in d.values()), max(v[0].shape[1] for v in d.values())
def pad(a):
    o = np.zeros((H, W, 3)); y, x = (H - a.shape[0]) // 2, (W - a.shape[1]) // 2
    o[y:y + a.shape[0], x:x + a.shape[1]] = a; return o
fig, ax = plt.subplots(4, 6, figsize=(24, 24 * 4 * H / (6 * W) + 1.2), facecolor='white',
                       gridspec_kw=dict(wspace=.02, hspace=.07, left=.035, right=.998, top=.94, bottom=.01))
for g, (lab, ids) in enumerate(G):
    for c, n in enumerate(ids):
        for k in (0, 1):
            a = ax[2 * g + k, c]; a.imshow(pad(d[n][k]), interpolation='antialiased'); a.set_xticks([]); a.set_yticks([])
        ax[2 * g, c].set_title(f'{lab} {n}   ({d[n][2]:.1f}% periportal)', pad=4)
    for k, t in enumerate(('raw signal', 'segmentation')): ax[2 * g + k, 0].set_ylabel(f'{lab}, {t}')
ax[0, 0].plot([20, 20 + 2000 / UM], [H - 20] * 2, color='w', lw=3); ax[0, 0].text(20, H - 32, '2 mm', color='w')
fig.suptitle('Raw: Cyp2e1 green, Cyp2f2 magenta (contrast set per section). Segmentation: pericentral dark blue, periportal light blue, excluded tissue grey. All sections at one scale.', y=.985)
fig.savefig(out, dpi=200, pil_kwargs={'quality': 90})
