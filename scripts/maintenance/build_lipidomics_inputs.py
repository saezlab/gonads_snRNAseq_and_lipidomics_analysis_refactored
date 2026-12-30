#!/usr/bin/env python3
"""Build the lipidomics input tables, one CSV per experiment and ion mode.

Normalisation: mTIC for the FCG liver experiment (CSB126), TIC for every other experiment.

For each experiment and mode the facility's MS-DIAL curated export (tab-separated,
four banner rows above the header) is written unchanged in content as
  data/metabolomics/<experiment>_<mode>.csv
       the header row and every feature row, comma-separated, values verbatim;
  data/metabolomics/<experiment>/<experiment>_<mode>_injections.csv
       one row per intensity column: column, class, file_type, injection_order, batch
       (the banner rows, which say which columns are QC, blank or sample).
data/metabolomics/manifest.csv records every source path and SHA-256, the output
SHA-256, the normalisation, and the feature and column counts.

Run from the repository root:  python3 -I scripts/maintenance/build_lipidomics_inputs.py
The sources are the facility's exports as received, under
data/metabolomics/<experiment>/raw/. Workflow 49 merges and deduplicates the two
modes into data/metabolomics/<experiment>_merged.csv.
"""
import csv, hashlib, os, re, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "data", "metabolomics")
SUP = os.path.join(ROOT, "data", "metabolomics")

M = "metabolomics"
EXPERIMENTS = [
    # experiment id, description, normalisation, {mode: source path}
    ("fcg_liver_csb126", "Four Core Genotypes liver, 43 FCG + 5 wild-type males", "mTIC",
     {m: f"{ROOT}/data/{M}/fcg_liver_csb126/raw/{m}/Normalized_mTIC/Normalized-mTIC_curated.txt" for m in ("neg", "pos")}),
    ("gdx_hormone_csb177", "Gonadectomy and hormone replacement liver", "TIC",
     {m: f"{ROOT}/data/{M}/gdx_hormone_csb177/raw/{m}/Normalized_TIC/Normalized-TIC_curated_csb177_{m}.txt" for m in ("neg", "pos")}),
    ("cyp2c38ko_liver_20260609", "Cyp2c38 knockout liver", "TIC",
     {m: f"{ROOT}/data/{M}/cyp2c38ko_liver_20260609/raw/{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("cf453_liver_diet_20260617", "CF453 standard vs Western diet liver", "TIC",
     {m: f"{ROOT}/data/{M}/cf453_liver_diet_20260617/raw/{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("b6_38wk_liver_csb343", "38-week-old C57BL/6J liver, standard diet, CSB343 (Exp5)", "TIC",
     {m: f"{ROOT}/data/{M}/b6_38wk_liver_csb343/raw/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("pnpla3ko_liver_20250424", "Pnpla3 heterozygous knockout liver", "TIC",
     {m: f"{ROOT}/data/{M}/pnpla3ko_liver_20250424/raw/{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("transfections_hepatocytes_20250423", "Primary hepatocyte siRNA transfections, 23 April 2025", "TIC",
     {m: f"{ROOT}/data/{M}/transfections_hepatocytes_20250423/raw/{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
    ("enzyme_kd_csb334_exp2_20261111", "Primary hepatocyte enzyme knockdown, CSB334 (Exp2)", "TIC",
     {m: f"{ROOT}/data/{M}/enzyme_kd_csb334_exp2_20261111/raw/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("lipid_treatment_csb335_exp3_20261113", "Primary hepatocyte lipid treatment, CSB335 (Exp3)", "TIC",
     {m: f"{ROOT}/data/{M}/lipid_treatment_csb335_exp3_20261113/raw/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("enzyme_kd_csb336_exp4_20261119", "Primary hepatocyte knockdown, CSB336 (Exp4)", "TIC",
     {m: f"{ROOT}/data/{M}/enzyme_kd_csb336_exp4_20261119/raw/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    ("sorted_hepatocytes_exp1_20261106", "Spatially sorted hepatocytes, Exp1", "TIC",
     {m: f"{ROOT}/data/{M}/sorted_hepatocytes_exp1_20261106/raw/{m}/Normalized_TIC/Normalized-TIC_curated_TIC.txt" for m in ("neg", "pos")}),
    # The two March 2025 rounds were delivered as ONE raw MS-DIAL alignment per mode
    # (19 March wells injected 21 March, 25 March wells injected 27 March). TIC is
    # computed here exactly as the facility's tables were: each sample column divided
    # by its sum over every feature of that mode's export (checked 21 Dec 2026: the
    # tracked lipidomics_20250319transfections.csv equals raw/TIC, ratio CV 0.1%).
    ("transfections_hepatocytes_20250319", "Primary hepatocyte siRNA transfections, 19 March 2025", "TIC (computed from raw)",
     {m: (f"{ROOT}/data/{M}/transfections_hepatocytes_20250319/raw/{m}/RawData/01Data_curated.txt", "20250321_")
      for m in ("neg", "pos")}),
    ("transfections_hepatocytes_20250325", "Primary hepatocyte siRNA transfections, 25 March 2025", "TIC (computed from raw)",
     {m: (f"{ROOT}/data/{M}/transfections_hepatocytes_20250319/raw/{m}/RawData/01Data_curated.txt", "20250327_")
      for m in ("neg", "pos")}),
    ("xx_vs_xo_20260619", "XX vs XO liver", "TIC",
     {m: f"{ROOT}/data/{M}/xx_vs_xo_20260619/raw/{m}/Normalized_TIC/Normalized-TIC_curated.txt" for m in ("neg", "pos")}),
]

# The export orders these sample columns by group; the table orders them by mouse number.
COLUMNS_BY_MOUSE = {"cyp2c38ko_liver_20260609"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def convert(src, table_out, injections_out, raw_prefix=None, by_mouse=False):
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
    if by_mouse:
        samples = [j for j in range(first, len(header)) if get("File type", j) == "Sample"]
        order = sorted(samples, key=lambda j: int(re.search(r"\d+", header[j]).group()))
        cols = [order[samples.index(j)] if j in samples else j for j in range(len(header))]
        header, body = [header[j] for j in cols], [[r[j] for j in cols] for r in body]
    with open(table_out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(body)
    return len(body), len(header) - first


def main():
    os.makedirs(OUT, exist_ok=True)
    manifest = []
    for exp, desc, norm, sources in EXPERIMENTS:
        d = os.path.join(SUP, exp)
        os.makedirs(d, exist_ok=True)
        for mode in ("neg", "pos"):
            src, prefix = sources[mode] if isinstance(sources[mode], tuple) else (sources[mode], None)
            if not os.path.isfile(src):
                sys.exit(f"missing source for {exp} {mode}: {src}")
            t = os.path.join(OUT, f"{exp}_{mode}.csv")
            inj = os.path.join(d, f"{exp}_{mode}_injections.csv")
            n_feat, n_col = convert(src, t, inj, prefix, exp in COLUMNS_BY_MOUSE)
            manifest.append([exp, desc, mode, norm, n_feat, n_col,
                             os.path.relpath(src, ROOT), sha256(src), os.path.relpath(t, ROOT), sha256(t)])
            print(f"{exp:40s} {mode}  {norm:4s} {n_feat:5d} features  {n_col:3d} columns")
    with open(os.path.join(SUP, "manifest.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["experiment", "description", "ion_mode", "normalisation", "n_features", "n_intensity_columns",
                    "source", "source_sha256", "output", "output_sha256"])
        w.writerows(manifest)


if __name__ == "__main__":
    main()
