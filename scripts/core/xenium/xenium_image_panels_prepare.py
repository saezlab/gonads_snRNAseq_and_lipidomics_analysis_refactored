"""One-off preparation for the Xenium image panels (Figures S18C, S18D and S24B).

Places the Xenium Explorer exports on the slide of BioImage Archive S-BIAD3448 and writes the two
small tables the panel script reads. Needs the bundle's
cell_boundaries.parquet, nucleus_boundaries.parquet and the repository's cell annotation.

  export_registration.csv   per export: measured scale bar, slide field, core, sex by Xist
  s18d_cells.csv.gz         cell outlines and zonal calls in the two S18D fields

  python -s scripts/core/xenium/xenium_image_panels_prepare.py BUNDLE OUTDIR

BUNDLE is a local copy of the Xenium output files of S-BIAD3448. The published tables are in
data/Xenium/image_panels/panel_data/; a redraw does not need this script. It needs pyarrow and
scikit-image, which scripts/core/xenium/environment.yml does not hold.

coarse_registration.json (written by xenium_image_panels_register.py) holds the whole-slide-row search (normalised cross-correlation of each export against
the per-cell counts of the gene it shows, or against nucleus positions for DAPI). This script
refines the DAPI exports against the nucleus outlines at 0.5 um.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from PIL import Image
from scipy.ndimage import gaussian_filter as gauss
from skimage.draw import polygon
from skimage.feature import match_template
from skimage.transform import resize

REPO = Path(__file__).resolve().parents[3]
bundle, out = map(Path, sys.argv[1:3])
annotation = REPO / "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/cell_type_annotations.csv"
source = REPO / "data/Xenium/image_panels/source_images"
coarse = REPO / "data/Xenium/image_panels/panel_data/coarse_registration.json"
reg = json.loads(coarse.read_text())
def read(stem, cols):
    return pq.read_table(f"{stem}.parquet", columns=cols).to_pandas()

nuc = read(bundle / "nucleus_boundaries", ["cell_id", "vertex_x", "vertex_y"])
box = lambda d, x0, y0, w, h, x="vertex_x", y="vertex_y", p=0: d[d[x].between(x0 - p, x0 + w + p) & d[y].between(y0 - p, y0 + h + p)]

S, PAD = 0.5, 12.0
rows = []
for name, r in reg.items():
    x0, y0, score = r["x0"], r["y0"], r["ncc"]
    if "dapi" in name:
        img = np.asarray(Image.open(source / f"{Path(name).name}.png").convert("L"), dtype=float)
        h, w = img.shape
        t = resize(img[:h - 90], (int((h - 90) / r["px_per_um"] / S), int(w / r["px_per_um"] / S)), anti_aliasing=True)
        t = t[:, int(45 / S):]                                   # leaves out the navigator inset
        ref = np.zeros((t.shape[0] + int(2 * PAD / S), t.shape[1] + int(2 * PAD / S)))
        ox, oy = x0 + 45 - PAD, y0 - PAD
        near = box(nuc, ox, oy, ref.shape[1] * S, ref.shape[0] * S, p=20)
        for _, p in near.groupby("cell_id", sort=False):
            rr, cc = polygon((p.vertex_y - oy) / S, (p.vertex_x - ox) / S, ref.shape)
            ref[rr, cc] = 1
        flat = lambda a: gauss(a, 1) - gauss(a, 40)
        ncc = match_template(flat(ref), flat(t))
        i = np.unravel_index(ncc.argmax(), ncc.shape)
        assert 0 < i[0] < ncc.shape[0] - 1 and 0 < i[1] < ncc.shape[1] - 1, name
        x0, y0, score = ox + i[1] * S - 45, oy + i[0] * S, float(ncc.max())
    rows.append({"export": name, "scale_bar_px": r["bar_px"], "scale_bar_um": r["bar_um"], "px_per_um": r["px_per_um"],
                 "x0_um": x0, "y0_um": y0, "width_um": r["w_um"], "height_um": r["h_um"], "ncc": round(score, 3),
                 "best_ncc_elsewhere": r["second"], "sex": "female" if r["xist_core"] > .5 else "male",
                 "xist_positive_hepatocytes_in_core": r["xist_core"], "xist_positive_hepatocytes_in_field": r["xist_field"]})
reg = pd.DataFrame(rows)
reg.to_csv(out / "export_registration.csv", index=False)
print(reg.to_string())

# S18D: outlines and zonal calls. The annotation holds one row per merged binucleated cell; the
# partner takes the type of the annotated hepatocyte whose nucleus lies within 1 um of its own.
from scipy.spatial import cKDTree
calls = pd.read_csv(annotation, index_col="cell_id")["group"]
cb = read(bundle / "cell_boundaries", ["cell_id", "vertex_x", "vertex_y"])
hep = ["Central", "Portal", "MidLobular", "Other_hep"]
keep = []
for name in ("20260315/fpc_dapi", "20260315/fpp_dapi"):
    r = reg.set_index("export").loc[name]
    b = box(cb, r.x0_um, r.y0_um, r.width_um, r.height_um)
    b = cb[cb.cell_id.isin(b.cell_id.unique())].copy()
    around = box(nuc, r.x0_um, r.y0_um, r.width_um, r.height_um, p=60)
    dense, owner = [], []
    for c, p in around.groupby("cell_id"):                       # nucleus outlines sampled every 0.2 um or finer
        v = p[["vertex_x", "vertex_y"]].to_numpy()
        a, d = v, np.roll(v, -1, 0) - v
        n = max(1, int(np.ceil(np.hypot(*d.T).max() / 0.2)))
        q = (a[:, None] + d[:, None] * np.linspace(0, 1, n, endpoint=False)[None, :, None]).reshape(-1, 2)
        dense.append(q); owner += [c] * len(q)
    owner = np.array(owner); points = np.vstack(dense); tree = cKDTree(points)
    outline = dict(zip(sorted(around.cell_id.unique()), dense))
    touching = lambda c: set(owner[np.concatenate(tree.query_ball_point(outline[c], 1.0)).astype(int)]) - {c} if c in outline else set()
    kind, how = {}, {"annotated": 0, "partner": 0, "none": 0, "ambiguous": 0}
    for c in b.cell_id.unique():
        if c in calls.index:
            kind[c] = calls[c]; how["annotated"] += 1; continue
        near = {calls[o] for o in touching(c) if o in calls.index and calls[o] in hep}
        if len(near) == 1: kind[c] = near.pop(); how["partner"] += 1
        else: kind[c] = "unassigned"; how["ambiguous" if near else "none"] += 1
    print(name, how, pd.Series(kind).value_counts().to_dict())
    keep.append(b.assign(export=name, cell_type=b.cell_id.map(kind)))
keep = pd.concat(keep)[["export", "cell_id", "cell_type", "vertex_x", "vertex_y"]].round(2)
keep.to_csv(out / "s18d_cells.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
