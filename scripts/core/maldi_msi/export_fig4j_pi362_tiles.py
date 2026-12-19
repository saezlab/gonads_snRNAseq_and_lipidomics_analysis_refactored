"""Figure 4J, PI 36:2 row: replacement tiles at the MS/MS-confirmed monoisotopic ion (m/z 861.55).

The hand-assembled 4J crops of PI 36:2 were exported from the 13C isotope (m/z 862.55). Their fields were located on
the 862.55 image of data/maldi_msi/expt2/pixels.csv.gz by normalised cross-correlation of the inverted crops in the
manuscript figure of 18 December 2026 (female r = 0.87, male r = 0.97; 2.92 figure pixels per MALDI pixel; the figure
shows the MALDI grid turned 90 degrees anticlockwise). Their inverted grey scale is reproduced as a monotone look-up from
the section quantile of the intensity to the grey level (LUT), fitted by matching the distribution of 862.55 intensities
in each window to the distribution of grey levels in the crop (scale bar excluded). The same look-up, by section quantile,
is applied here to m/z 861.55, so the tiles replace the crops one for one with the same contrast.

Usage: python export_fig4j_pi362_tiles.py PIXELS_CSV_GZ OUT_DIR [COLUMN]
"""
import sys, csv, gzip, zlib, struct, numpy as np
PIXELS, OUT = sys.argv[1:3]
COLUMN = sys.argv[3] if len(sys.argv) > 3 else "rms_861.54"
UPSCALE = 10
# sex: section, window (absolute MALDI pixels: first row y0, first column x0, rows, cols), match r of the crop at 862.55
TILES = {"female": ("slide2_sec3_female", 71, 248, 69, 69, 0.870), "male": ("slide5_sec2_male", 174, 261, 69, 69, 0.969)}
LUT = {"female": {"section_quantile": [0.0, 0.0, 0.01995, 0.05128, 0.0796, 0.1066, 0.1296, 0.15789, 0.18408, 0.20906, 0.23428, 0.25614, 0.28074, 0.30791, 0.3349, 0.36111, 0.38844, 0.41693, 0.43997, 0.46892, 0.49423, 0.51756, 0.54702, 0.5749, 0.60329, 0.62852, 0.65532, 0.67934, 0.70941, 0.73449, 0.75919, 0.78979, 0.81511, 0.83543, 0.85879, 0.88346, 0.90841, 0.93096, 0.95308, 0.97718, 0.99994], "grey": [255.0, 201.0, 186.0, 177.0, 171.0, 166.0, 161.0, 156.0, 152.0, 148.0, 145.0, 142.0, 139.0, 135.0, 132.0, 128.0, 125.0, 122.0, 119.0, 116.0, 113.0, 110.0, 107.0, 104.0, 101.0, 98.0, 95.0, 92.0, 89.0, 85.0, 82.0, 78.0, 73.0, 69.0, 64.0, 60.0, 53.0, 46.0, 35.0, 20.0, 0.0]}, "male": {"section_quantile": [0.0, 0.05419, 0.07817, 0.09925, 0.12089, 0.14468, 0.16537, 0.18925, 0.21513, 0.24218, 0.26742, 0.29531, 0.32051, 0.34489, 0.36777, 0.39216, 0.41684, 0.4427, 0.47148, 0.49669, 0.52625, 0.54979, 0.5753, 0.59842, 0.62435, 0.64757, 0.67367, 0.6988, 0.72425, 0.74645, 0.76791, 0.79653, 0.82126, 0.84501, 0.86631, 0.88943, 0.91263, 0.93295, 0.9504, 0.97629, 0.9999], "grey": [223.0, 176.0, 169.0, 165.0, 161.0, 158.0, 155.0, 151.0, 147.0, 145.0, 142.0, 139.0, 136.0, 134.0, 131.0, 129.0, 126.0, 123.0, 120.0, 118.0, 115.0, 112.0, 109.0, 107.0, 104.0, 101.0, 98.0, 95.0, 91.0, 88.0, 85.0, 81.0, 77.0, 71.0, 65.0, 60.0, 53.0, 45.0, 36.0, 22.0, 0.0]}}

def write_png(path, a):
    raw = b"".join(b"\x00" + row.tobytes() for row in np.ascontiguousarray(a.astype(np.uint8)))
    def chunk(tag, data): return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xffffffff)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", a.shape[1], a.shape[0], 8, 0, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))

data = {}
with gzip.open(PIXELS, "rt") as f:
    for row in csv.DictReader(f):
        data.setdefault(row["section"], []).append((int(row["y_pixel"]), int(row["x_pixel"]), float(row[COLUMN])))
log = []
for sex, (section, y0, x0, rows, cols, r) in TILES.items():
    arr = np.array(data[section]); H, W = int(arr[:, 0].max()) + 1, int(arr[:, 1].max()) + 1
    img = np.zeros((H, W)); img[arr[:, 0].astype(int), arr[:, 1].astype(int)] = arr[:, 2]
    values = np.sort(arr[:, 2][arr[:, 2] > 0])
    win = img[y0:y0 + rows, x0:x0 + cols]
    q = np.searchsorted(values, win, side="right") / len(values)            # section quantile of each pixel
    lut_q, lut_g = np.array(LUT[sex]["section_quantile"]), np.array(LUT[sex]["grey"])
    lut_q, keep = np.unique(lut_q, return_index=True); lut_g = lut_g[keep]
    grey = np.interp(q, lut_q, lut_g)                                         # inverted: high intensity dark
    tile = np.kron(np.rot90(grey, 1), np.ones((UPSCALE, UPSCALE)))           # figure orientation, no interpolation
    name = f"Figure4J_PI36-2_mz{COLUMN.split('_')[1]}_{sex}.png"
    write_png(f"{OUT}/{name}", np.round(tile))
    log.append(dict(file=name, section=section, ion_column=COLUMN, window_y0=y0, window_x0=x0, window_rows=rows, window_cols=cols,
                    orientation="MALDI grid turned 90 degrees anticlockwise", png_pixels_per_maldi_pixel=UPSCALE,
                    grey_scale="inverted; look-up from section quantile fitted to the hand-made 862.55 crop",
                    crop_match_r_at_862=r, pixel_input="data/maldi_msi/expt2/pixels.csv.gz"))
    print(name, tile.shape)
with open(f"{OUT}/Figure4J_PI36-2_tiles.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(log[0]), lineterminator="\n"); w.writeheader(); w.writerows(log)
