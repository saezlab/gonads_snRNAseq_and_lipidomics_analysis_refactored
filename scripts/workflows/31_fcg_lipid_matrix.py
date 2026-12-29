#!/usr/bin/env python3
"""Workflow 31: rebuild the FCG liver lipid matrix from the facility export.

Run from the repository root:
    python3 -I scripts/workflows/31_fcg_lipid_matrix.py --output=FRESH_DIRECTORY
    python3 -I scripts/workflows/31_fcg_lipid_matrix.py --from-dedup --output=FRESH_DIRECTORY

Since 22 December 2026 the FCG analyses read the deduplicated matrix of 1,069
lipids, ../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv. The second
command builds it from the Workflow 49 table, with the ontology filter and the
naming described below; --promote writes it to that path. The rest of this text
describes the first command and the earlier matrix of 1,254 lipids.

Input: ../misc/data/metabolomics/Normalized-mTIC_curated_pos-and-neg-mode.csv, the
lipidomics facility's curated MS-DIAL export (CSB126). In that export the
facility had already
  - normalised each sample to its total ion count (mTIC),
  - merged the negative- and positive-mode alignments into one table, and
  - curated the features, keeping one ion per lipid (the export has no
    repeated lipid name; "Avg QC" is the pooled-QC mean used for that choice).
None of those three steps can be rerun here: the per-mode raw alignments were
not delivered.

This workflow performs the remaining steps that turn the export into the
1,254-species matrix every FCG lipid analysis read until 22 December 2026
(../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv):
  1. drop 18 MS-DIAL ontologies that are not part of the analysed lipidome
     (acylcarnitines, bile acids, sulfonolipids, sphingoid bases, acylated
     and artefact classes; listed in EXCLUDED_ONTOLOGIES),
  2. name each feature by its most resolved annotation (the text after "|"),
     written CLASS(chains), e.g. "PI 36:2|PI 18:0_18:2" -> "PI(18:0_18:2)",
  3. keep the 48 sx42 samples (43 FCG and 5 wild-type male livers), samples
     as rows.

It then compares the result with the tracked matrix, lipid by lipid and sample
by sample. Both files are rounded copies of the same values: the export CSV
keeps three significant figures, and the tracked matrix keeps ten decimal
places (so values below about 1e-8 carry fewer digits). A cell agrees when the
two differ by no more than both roundings allow: 0.5% of the value plus 5e-11.
The export is the tracked values rounded half-up wherever the matrix keeps
enough digits to tell.

Outputs (fresh --output directory; the promoted copy lives in
results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipid_matrix_provenance/):
  fcg_lipid_matrix_rebuilt.csv   the rebuilt 48 x 1,254 matrix
  fcg_lipid_feature_ledger.csv   every export feature with its fate
  fcg_lipid_matrix_check.csv     per-lipid agreement with the tracked matrix
  fcg_lipid_matrix_summary.csv   headline counts
  input_sha256.csv               inputs and their SHA-256
Standard library only.
"""
import argparse, csv, hashlib, os, re, sys

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P = argparse.ArgumentParser()
P.add_argument("--output", required=True)
P.add_argument("--from-dedup", action="store_true",
               help="build the matrix from the Workflow 49 table data/metabolomics/"
                    "fcg_liver_csb126_merged.csv (one row per compound) instead of the facility's "
                    "merged export (one row per name); added 21 Dec 2026")
P.add_argument("--promote", action="store_true",
               help="with --from-dedup: also write ../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv")
A = P.parse_args()
out = os.path.abspath(A.output)
for bad in ("results/current", "results/figure_panels", "data", "scripts", "docs"):
    if out == os.path.join(R, bad) or out.startswith(os.path.join(R, bad) + os.sep):
        sys.exit(f"--output must be a fresh directory outside {bad}/")
if os.path.exists(out) and os.listdir(out):
    sys.exit("--output must be a fresh (empty or absent) directory")
os.makedirs(out, exist_ok=True)

EXPORT = "../misc/data/metabolomics/Normalized-mTIC_curated_pos-and-neg-mode.csv"
TRACKED = "../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv"
EXCLUDED_ONTOLOGIES = {
    "CAR": "acylcarnitine",
    "ASM": "acyl sphingomyelin",
    "SL": "sulfonolipid", "SL-2O": "sulfonolipid",
    "DGGA": "diacylglyceryl glucuronide",
    "PMeOH": "phosphatidylmethanol (extraction artefact)",
    "PEtOH": "phosphatidylethanol (extraction artefact)",
    "LNAPE": "N-acyl lysophosphatidylethanolamine",
    "HBMP": "hemi-bis(monoacylglycero)phosphate",
    "Cer_EOS": "acylceramide", "Cer_EODS": "acylceramide",
    "BA": "bile acid conjugate", "BA1": "bile acid conjugate",
    "NATau": "N-acyl taurine",
    "Sph": "sphingoid base", "DHSph": "sphingoid base", "PhytoSph": "sphingoid base",
    "VAE": "vitamin A ester",
}


def lipid_name(raw):
    name = raw.split("|")[-1].strip()
    m = re.match(r"^(\S+) (.+)$", name)
    return f"{m.group(1)}({m.group(2)})" if m else name


def sha(path):
    h = hashlib.sha256()
    with open(os.path.join(R, path), "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


DEDUP = "data/metabolomics/fcg_liver_csb126_merged.csv"
if A.from_dedup:
    # Same steps as below (ontology exclusion, CLASS(chains) naming, the 48 sx42 livers
    # in the tracked matrix's row order), applied to the deduplicated table.
    with open(os.path.join(R, DEDUP), newline="") as f:
        rows = list(csv.DictReader(f))
    with open(os.path.join(R, TRACKED), encoding="utf-8", newline="") as f:
        t = list(csv.reader(f))
    order = [row[0] for row in t[1:]]
    t_names = t[0][1:]
    assert sorted(order) == sorted(c for c in rows[0] if c.startswith("sx42-")), "sample sets differ"
    ledger, kept = [], []
    for r in rows:
        ont = r["ontology"]
        fate = "excluded_ontology" if ont in EXCLUDED_ONTOLOGIES else "kept"
        name = lipid_name(r["lipid"])
        ledger.append({"ion_mode": r["ion_mode"], "alignment_id": r["alignment_id"], "lipid_annotation": r["lipid"],
                       "lipid": name if fate == "kept" else "", "ontology": ont, "adduct": r["adduct"],
                       "avg_qc": r["avg_qc"], "n_features_merged": r["n_features_merged"], "fate": fate,
                       "reason": EXCLUDED_ONTOLOGIES.get(ont, "")})
        if fate == "kept":
            kept.append((name, [r[s_] for s_ in order]))
    names = [n for n, _ in kept]
    assert len(set(names)) == len(names), "two kept features share a name"
    kept.sort(key=lambda x: t_names.index(x[0]) if x[0] in t_names else len(t_names))
    names = [n for n, _ in kept]
    with open(os.path.join(out, "fcg_lipid_matrix_dedup.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["Unnamed: 0"] + names)
        for j, s_ in enumerate(order):
            w.writerow([s_] + [v[j] for _, v in kept])
    with open(os.path.join(out, "fcg_lipid_matrix_dedup_ledger.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ledger[0]), lineterminator="\n")
        w.writeheader(); w.writerows(ledger)
    gone = sorted(set(t_names) - set(names)); new = sorted(set(names) - set(t_names))
    with open(os.path.join(out, "fcg_lipid_matrix_dedup_vs_tracked.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(["lipid", "status"])
        for n in t_names:
            w.writerow([n, "kept" if n in set(names) else "removed_as_duplicate"])
        for n in new:
            w.writerow([n, "new_name"])
    summary = [("dedup_table_lipids", len(rows)), ("excluded_ontology", len(rows) - len(kept)),
               ("matrix_lipids", len(names)), ("tracked_matrix_lipids", len(t_names)),
               ("tracked_lipids_removed_as_duplicates", len(gone)), ("new_names", len(new)), ("samples", len(order))]
    with open(os.path.join(out, "fcg_lipid_matrix_dedup_summary.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(["measure", "value"]); w.writerows(summary)
    for k, v in summary:
        print(f"{k}: {v}")
    assert not new, ("names not in the tracked matrix", new[:5])
    if A.promote:
        dest = os.path.join(R, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv")
        with open(os.path.join(out, "fcg_lipid_matrix_dedup.csv"), "rb") as a, open(dest, "wb") as b:
            b.write(a.read())
        print("promoted", os.path.relpath(dest, R))
    sys.exit(0)

with open(os.path.join(R, EXPORT), encoding="utf-8-sig", newline="") as f:
    rows = list(csv.DictReader(f))
header = list(rows[0].keys())
samples = [c for c in header if c.startswith("sx42-")]
assert len(samples) == 48, len(samples)
assert len({r["Metabolite name"] for r in rows}) == len(rows), "export repeats a lipid name"

ledger, kept = [], []
for r in rows:
    ont = r["Ontology"]
    fate = "excluded_ontology" if ont in EXCLUDED_ONTOLOGIES else "kept"
    name = lipid_name(r["Metabolite name"])
    ledger.append({"alignment_id": r["Alignment ID"], "export_name": r["Metabolite name"],
                   "lipid": name if fate == "kept" else "", "ontology": ont,
                   "adduct": r["Adduct type"], "avg_qc": r["Avg QC"], "fate": fate,
                   "reason": EXCLUDED_ONTOLOGIES.get(ont, "")})
    if fate == "kept":
        kept.append((name, [float(r[s]) for s in samples]))
names = [n for n, _ in kept]
assert len(set(names)) == len(names), "two kept features share a name"

with open(os.path.join(out, "fcg_lipid_matrix_rebuilt.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow([""] + names)
    for j, s in enumerate(samples):
        w.writerow([s] + [repr(v[j]) for _, v in kept])

with open(os.path.join(out, "fcg_lipid_feature_ledger.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(ledger[0]))
    w.writeheader(); w.writerows(ledger)

# Compare with the tracked matrix, by lipid name and sample.
with open(os.path.join(R, TRACKED), encoding="utf-8", newline="") as f:
    t = list(csv.reader(f))
t_names, t_rows = t[0][1:], {row[0]: row[1:] for row in t[1:]}
assert sorted(t_rows) == sorted(samples), "sample sets differ"
missing = sorted(set(t_names) - set(names)); extra = sorted(set(names) - set(t_names))
rebuilt = dict(kept)
check, worst = [], (0.0, "", "")
for k, n in enumerate(t_names):
    if n not in rebuilt:
        continue
    rels = []
    for j, s in enumerate(samples):
        a, b = rebuilt[n][j], float(t_rows[s][k])
        rel = abs(a - b) / abs(b) if b else (0.0 if a == b else float("inf"))
        rels.append((rel, abs(a - b) <= 0.005 * abs(b) + 5e-11))
        if rel > worst[0]:
            worst = (rel, n, s)
    mx = max(r for r, _ in rels)
    check.append({"lipid": n, "max_relative_difference": f"{mx:.3g}",
                  "samples_beyond_rounding": sum(not ok for _, ok in rels),
                  "samples_on_ten_decimal_rounding": sum(ok and r > 0.005 for r, ok in rels)})
with open(os.path.join(out, "fcg_lipid_matrix_check.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(check[0]))
    w.writeheader(); w.writerows(check)

beyond = [c for c in check if c["samples_beyond_rounding"]]
summary = [
    ("export_features", len(rows)),
    ("excluded_ontology_features", sum(l["fate"] == "excluded_ontology" for l in ledger)),
    ("excluded_ontologies", len({l["ontology"] for l in ledger if l["fate"] != "kept"})),
    ("kept_lipids", len(names)),
    ("samples", len(samples)),
    ("tracked_matrix_lipids", len(t_names)),
    ("lipids_only_in_tracked", len(missing)),
    ("lipids_only_in_rebuilt", len(extra)),
    ("lipids_within_export_rounding", len(check) - len(beyond)),
    ("lipids_with_a_value_beyond_rounding", len(beyond)),
    ("cells_beyond_rounding", sum(c["samples_beyond_rounding"] for c in check)),
    ("cells_agreeing_only_on_ten_decimal_rounding", sum(c["samples_on_ten_decimal_rounding"] for c in check)),
    ("largest_relative_difference", f"{worst[0]:.3g} ({worst[1]}, {worst[2]})"),
]
with open(os.path.join(out, "fcg_lipid_matrix_summary.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["measure", "value"]); w.writerows(summary)
with open(os.path.join(out, "input_sha256.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["path", "sha256"])
    for p in (EXPORT, TRACKED, "scripts/workflows/31_fcg_lipid_matrix.py"):
        w.writerow([p, sha(p)])

for k, v in summary:
    print(f"{k}: {v}")
assert not missing and not extra, ("name sets differ", missing[:5], extra[:5])
# 13 December 2026 run: one cell (PI(38:7), sx42-30: export 1.51e-07, tracked
# 1.52e-07; 0.66%) differs beyond rounding; every other cell agrees. More than a
# handful would mean the export and the matrix are no longer the same data.
assert len(beyond) <= 1, ("values differ beyond rounding", [c["lipid"] for c in beyond][:10])
print(f"Wrote Workflow 31 outputs to {out}")
