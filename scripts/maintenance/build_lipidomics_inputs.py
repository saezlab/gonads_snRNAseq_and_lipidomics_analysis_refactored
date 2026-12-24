#!/usr/bin/env python3
"""Build data/lipidomics/: one folder per lipidomics experiment, one CSV per ion mode.

James, 21 December 2026: "please can you make a nice clean folder in the repo data
folder with two lipidomics modes per experiment, tic, csv ... so the input can come
from one place". Normalisation: mTIC for the FCG liver experiment (CSB126), TIC for
every other experiment (James, same day).

For each experiment and mode the facility's MS-DIAL curated export (tab-separated,
four banner rows above the header) is written unchanged in content as
  data/lipidomics/<experiment>/<experiment>_<mode>.csv
       the header row and every feature row, comma-separated, values verbatim;
  data/lipidomics/<experiment>/<experiment>_<mode>_injections.csv
       one row per intensity column: column, class, file_type, injection_order, batch
       (the banner rows, which say which columns are QC, blank or sample).
data/lipidomics/manifest.csv records every source path and SHA-256, the output
SHA-256, the normalisation, and the feature and column counts.

Run from the repository root:  python3 -I scripts/maintenance/build_lipidomics_inputs.py
Sources outside the repository (../misc/data/...) are the facility deliveries as
received; their SHA-256 in the manifest identifies them.
"""
import csv, hashlib, os, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
MISC = os.path.abspath(os.path.join(ROOT, "..", "misc", "data"))
OUT = os.path.join(ROOT, "data", "lipidomics")

M = "metabolomics"
EXPERIMENTS = [
    # experiment id, description, normalisation, {mode: source path}
    ("fcg_liver_csb126", "Four Core Genotypes liver, 43 FCG + 5 wild-type males", "mTIC",
     {m: f"{MISC}/fcg_lipidomics/20230721_LiverTissue/Lipidomics_AllSamples/{m}/Normalized_mTIC/Normalized-mTIC_curated.txt" for m in ("neg", "pos")}),
    ("gdx_hormone_csb177", "Gonadectomy and hormone replacement liver", "TIC",
     {m: f"{ROOT}/data/cohorts/gdx_hormone_replacement/Normalized-TIC_curated_csb177_{m}.txt" for m in ("neg", "pos")}),
    ("cyp2c38ko_liver_20260609", "Cyp2c38 knockout liver", "TIC",
     {m: f"{MISC}/lipidomics_per_mode_extract_20261221/cyp2c38ko/Lipidomics/20260609_Liver_Cyp2c38KO_Lipidomics_{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("cf453_liver_diet_20260617", "CF453 standard vs Western diet liver", "TIC",
     {m: f"{MISC}/lipidomics_per_mode_extract_20261221/cf453/{m}/TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("b6_38wk_liver_csb343", "38-week-old C57BL/6J liver, standard diet, CSB343 (Exp5)", "TIC",
     {m: f"{ROOT}/data/{M}/b6_38wk/20261119_Liver_Lipidomics_Exp5/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("pnpla3ko_liver_20250424", "Pnpla3 heterozygous knockout liver", "TIC",
     {m: f"{ROOT}/data/{M}/pnpla3ko/20250424_TissueLipidomics/{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("transfections_hepatocytes_20250423", "Primary hepatocyte siRNA transfections, 23 April 2025", "TIC",
     {"neg": f"{MISC}/lipidomics_per_mode_extract_20261221/link3/Negative/Normalized_TIC/Normalized-TIC_curated.txt",
      "pos": f"{MISC}/lipidomics_per_mode_extract_20261221/link3/Positive/Normalized_TIC/Normalized-TIC_curated.txt"}),
    ("enzyme_kd_csb334_exp2_20261111", "Primary hepatocyte enzyme knockdown, CSB334 (Exp2)", "TIC",
     {m: f"{ROOT}/data/{M}/enzyme_knockdown/20261111_Lipidomics_Hepatocytes_Exp2/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("lipid_treatment_csb335_exp3_20261113", "Primary hepatocyte lipid treatment, CSB335 (Exp3)", "TIC",
     {m: f"{ROOT}/data/{M}/lipid_treatment/20261113_Lipidomics_Hepatocytes_Exp3/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("enzyme_kd_csb336_exp4_20261119", "Primary hepatocyte knockdown, CSB336 (Exp4)", "TIC",
     {m: f"{ROOT}/data/{M}/enzyme_knockdown/20261119_Lipidomics_Hepatocytes_Exp4/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("sorted_hepatocytes_exp1_20261106", "Spatially sorted hepatocytes, Exp1", "TIC",
     {m: f"{ROOT}/data/{M}/spatial_sorting/20261106_Lipidomics_Hepatocytes_Exp1/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    # The two March 2025 rounds were delivered as ONE raw MS-DIAL alignment per mode
    # (19 March wells injected 21 March, 25 March wells injected 27 March). TIC is
    # computed here exactly as the facility's tables were: each sample column divided
    # by its sum over every feature of that mode's export (checked 21 Dec 2026: the
    # tracked lipidomics_20250319transfections.csv equals raw/TIC, ratio CV 0.1%).
    ("transfections_hepatocytes_20250319", "Primary hepatocyte siRNA transfections, 19 March 2025", "TIC (computed from raw)",
     {m: (f"{MISC}/lipidomics_per_mode_extract_20261221/link4/{d} Mode/01Data_curated.txt", "20250321_")
      for m, d in (("neg", "Negative"), ("pos", "Positive"))}),
    ("transfections_hepatocytes_20250325", "Primary hepatocyte siRNA transfections, 25 March 2025", "TIC (computed from raw)",
     {m: (f"{MISC}/lipidomics_per_mode_extract_20261221/link4/{d} Mode/01Data_curated.txt", "20250327_")
      for m, d in (("neg", "Negative"), ("pos", "Positive"))}),
    ("xx_vs_xo_20260619", "XX vs XO liver", "TIC",
     {m: f"{ROOT}/data/lipidomics_xo/20260619_Lipidomics_YS_XXvsXO_{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def convert(src, table_out, injections_out, raw_prefix=None):
    with open(src, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if raw_prefix is not None:              # the raw exports pad cells with spaces
        rows = [[c.strip() for c in r] for r in rows]
    hi = next(i for i, r in enumerate(rows) if r and r[0] == "Alignment ID")
    header = rows[hi]
    first = header.index("MS/MS spectrum") + 1
    if raw_prefix is not None:
        # Raw export: keep this round's samples plus every QC; drop the summary
        # (Average/Stdev) columns; divide by the per-column total of the whole mode.
        ft = rows[[i for i, r in enumerate(rows[:hi]) if len(r) > first and r[first - 1] == "File type"][0]]
        keep = [j for j in range(first, len(header)) if header[j] and
                ((ft[j] == "Sample" and header[j].startswith(raw_prefix)) or ft[j] == "QC")]
        body = [r for r in rows[hi + 1:] if len(r) >= len(header) and any(c for c in r)]
        tot = {j: sum(float(r[j] or 0) for r in body) for j in keep}
        cols = list(range(first)) + keep
        rows = [[r[j] if j < len(r) else "" for j in cols] for r in rows[:hi]] + [[header[j] for j in cols]] + \
               [[r[j] for j in range(first)] + [repr(float(r[j] or 0) / tot[j]) for j in keep] for r in body]
        header = rows[hi]
    banner = {r[first - 1].strip(): r for r in rows[:hi] if len(r) >= first}
    def get(key, j):
        r = banner.get(key)
        return r[j] if r is not None and j < len(r) else ""
    with open(injections_out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["column", "class", "file_type", "injection_order", "batch"])
        for j in range(first, len(header)):
            w.writerow([header[j], get("Class", j), get("File type", j), get("Injection order", j), get("Batch ID", j)])
    body = [r for r in rows[hi + 1:] if any(c.strip() for c in r)]
    for r in body:
        if len(r) != len(header):
            sys.exit(f"{src}: a row has {len(r)} fields, the header {len(header)}")
    with open(table_out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(body)
    return len(body), len(header) - first


def main():
    os.makedirs(OUT, exist_ok=True)
    manifest = []
    for exp, desc, norm, sources in EXPERIMENTS:
        d = os.path.join(OUT, exp)
        os.makedirs(d, exist_ok=True)
        for mode in ("neg", "pos"):
            src, prefix = sources[mode] if isinstance(sources[mode], tuple) else (sources[mode], None)
            if not os.path.isfile(src):
                sys.exit(f"missing source for {exp} {mode}: {src}")
            t = os.path.join(d, f"{exp}_{mode}.csv")
            inj = os.path.join(d, f"{exp}_{mode}_injections.csv")
            n_feat, n_col = convert(src, t, inj, prefix)
            manifest.append([exp, desc, mode, norm, n_feat, n_col,
                             os.path.relpath(src, ROOT), sha256(src), os.path.relpath(t, ROOT), sha256(t)])
            print(f"{exp:40s} {mode}  {norm:4s} {n_feat:5d} features  {n_col:3d} columns")
    with open(os.path.join(OUT, "manifest.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["experiment", "description", "ion_mode", "normalisation", "n_features", "n_intensity_columns",
                    "source", "source_sha256", "output", "output_sha256"])
        w.writerows(manifest)


if __name__ == "__main__":
    main()
