#!/usr/bin/env python3
"""Workflow 49: one deduplicated lipid table per experiment, in one format.

No likely duplicate lipid species appear anywhere in the paper, and every lipid
analysis reads its input from one place.

Input, per experiment (built by
scripts/maintenance/build_lipidomics_inputs.py):
  data/metabolomics/<experiment>_{neg,pos}.csv  MS-DIAL curated export, verbatim
  ../misc/data/metabolomics/<experiment>/<experiment>_{neg,pos}_injections.csv  which intensity column is QC / blank / sample
  ../misc/data/metabolomics/<experiment>/<experiment>_samples.csv  facility column -> sample ID used by the analyses

Rule: scripts/core/lipid_feature_dedup.py (one compound, one row; values from the
most intense QC ion, under that ion's own MS-DIAL name).
Internal standards, isotope-labelled, unannotated and non-lipid features (a nucleotide
sugar and a plasticiser, reviewed by hand) are removed.

Output, per experiment (written to --output; --promote copies the merged table into
data/metabolomics/ and the rest into ../misc/data/metabolomics/):
  <experiment>_merged.csv          one row per lipid, the common format:
      lipid, class, ion_mode, adduct, metabolite_name, name_from_metabolite_name,
      alignment_id, rt_min, mz, formula, ontology, avg_qc, qc_cv_percent,
      n_features_merged, then one column per sample (sample_id), values verbatim
  <experiment>_feature_ledger.csv  every export feature with its fate and, for a
      duplicate, the feature it was folded into
and a summary across experiments, lipid_feature_dedup_summary.csv.

Run from the repository root:
  python3 -I scripts/workflows/49_lipid_feature_dedup.py --output=results/runs/lipid_dedup_YYYYMMDD [--promote]
"""
import argparse, csv, hashlib, os, re, statistics, sys

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(R, "scripts", "core"))
import lipid_feature_dedup as D  # noqa: E402

csv.field_size_limit(10 ** 9)
SRC = os.path.join(R, "..", "misc", "data", "metabolomics")
TABLES = os.path.join(R, "data", "metabolomics")
P = argparse.ArgumentParser()
P.add_argument("--output", required=True)
P.add_argument("--promote", action="store_true", help="also copy the tables into data/ and ../misc/data/metabolomics/")
A = P.parse_args()
out = os.path.abspath(A.output)
if os.path.exists(out) and os.listdir(out):
    sys.exit("--output must be a fresh (empty or absent) directory")
os.makedirs(out, exist_ok=True)


def lipid_class(annotation):
    if annotation in D.OTHERS_LIPID_CLASS:
        return D.OTHERS_LIPID_CLASS[annotation]
    a = annotation.split(" ", 1)[0]
    return a


def read_mode(exp, mode):
    inj = list(csv.DictReader(open(os.path.join(SRC, exp, f"{exp}_{mode}_injections.csv"))))
    qc = [r["column"] for r in inj if r["class"].upper().startswith("QC") or r["file_type"].upper() == "QC"]
    with open(os.path.join(TABLES, f"{exp}_{mode}.csv"), newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not qc:
        sys.exit(f"{exp} {mode}: no QC columns")
    feats = []
    for i, r in enumerate(rows):
        q = [float(r[c]) for c in qc]
        m = statistics.mean(q)
        feats.append(dict(id=f"{mode}:{r['Alignment ID']}", row=r, name=r["Metabolite name"], formula=r["Formula"].strip(),
                          adduct=r["Adduct type"].strip(), rt=float(r["Average Rt(min)"]), mz=r["Average Mz"],
                          avg_qc=m, qc_cv=100 * statistics.stdev(q) / m if m > 0 and len(q) > 1 else float("nan"),
                          ontology=r.get("Ontology", ""), alignment_id=r["Alignment ID"]))
    return feats


summary = []
for exp in sorted(d for d in os.listdir(SRC) if os.path.isfile(os.path.join(SRC, d, f"{d}_samples.csv"))):
    samples = list(csv.DictReader(open(os.path.join(SRC, exp, f"{exp}_samples.csv"))))
    feats = read_mode(exp, "neg") + read_mode(exp, "pos")
    for s in samples:
        for f in feats:
            if s["column"] not in f["row"]:
                sys.exit(f"{exp}: sample column {s['column']} missing in {f['id']}")
            break
    feats, n_pairs = D.deduplicate(feats)
    unreviewed = sorted({f["name"] for f in feats
                         if (f["fate"] == "kept" or f["fate"].startswith("duplicate"))
                         and f["ontology"] == "Others" and f["name"] not in D.OTHERS_LIPID_CLASS})
    if unreviewed:
        sys.exit(f"{exp}: ontology 'Others' not yet reviewed (add to NON_LIPID_PREFIXES or OTHERS_LIPID_CLASS "
                 f"in scripts/core/lipid_feature_dedup.py): {unreviewed}")
    byid = {f["id"]: f for f in feats}
    merged = {}
    for f in feats:
        if f["fate"].startswith("duplicate"):
            merged[f["duplicate_of"]] = merged.get(f["duplicate_of"], 0) + 1
    kept = sorted((f for f in feats if f["fate"] == "kept"), key=lambda f: (lipid_class(f["lipid"]), f["lipid"]))
    names = [f["lipid"] for f in kept]
    assert len(set(names)) == len(names), (exp, "two kept lipids share a name")
    lipids = os.path.join(out, f"{exp}_merged.csv")
    with open(lipids, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["lipid", "class", "ion_mode", "adduct", "metabolite_name", "name_from_metabolite_name", "alignment_id",
                    "rt_min", "mz", "formula", "ontology", "avg_qc", "qc_cv_percent", "n_features_merged"]
                   + [s["sample_id"] for s in samples])
        for f in kept:
            w.writerow([f["lipid"], lipid_class(f["lipid"]), f["mode"], f["adduct"], f["name"], byid[f["name_from"]]["name"],
                        f["alignment_id"], f["rt"], f["mz"], f["formula"], f["ontology"], f"{f['avg_qc']:.6g}",
                        f"{f['qc_cv']:.3g}", 1 + merged.get(f["id"], 0)] + [f["row"][s["column"]] for s in samples])
    ledger = os.path.join(out, f"{exp}_feature_ledger.csv")
    with open(ledger, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["ion_mode", "alignment_id", "metabolite_name", "adduct", "rt_min", "formula", "avg_qc", "fate",
                    "duplicate_of_ion_mode", "duplicate_of_alignment_id", "duplicate_of_metabolite_name", "reported_as"])
        for f in sorted(feats, key=lambda f: (f["mode"], int(f["alignment_id"]))):
            d = byid.get(f["duplicate_of"]) if f["duplicate_of"] else None
            w.writerow([f["mode"], f["alignment_id"], f["name"], f["adduct"], f["rt"], f["formula"], f"{f['avg_qc']:.6g}",
                        f["fate"], d["mode"] if d else "", d["alignment_id"] if d else "", d["name"] if d else "",
                        f["lipid"] if f["fate"] == "kept" else (d["lipid"] if d else "")])
    c = {k: sum(f["fate"] == k for f in feats) for k in
         ("kept", "duplicate_same_name_lower_QC", "duplicate_coeluting_lower_QC", "internal_standard", "isotope_labelled",
          "non_lipid", "unannotated")}
    renamed = sum(f["name_from"] != f["id"] for f in kept)
    summary.append(dict(experiment=exp, features=len(feats), **c, named_from_partner=renamed,
                        cross_mode_offset_pairs=n_pairs, samples=len(samples)))
    print(f"{exp:38s} features {len(feats):5d}  kept {c['kept']:5d}  same-name {c['duplicate_same_name_lower_QC']:4d}  "
          f"co-eluting {c['duplicate_coeluting_lower_QC']:4d}  IS {c['internal_standard']:3d}  renamed {renamed:3d}")
    if A.promote:
        for p, dest in ((lipids, TABLES), (ledger, os.path.join(SRC, exp))):
            with open(p, "rb") as a, open(os.path.join(dest, os.path.basename(p)), "wb") as b:
                b.write(a.read())

with open(os.path.join(out, "lipid_feature_dedup_summary.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(summary[0]), lineterminator="\n")
    w.writeheader(); w.writerows(summary)
if A.promote:
    with open(os.path.join(out, "lipid_feature_dedup_summary.csv"), "rb") as a, open(os.path.join(SRC, "lipid_feature_dedup_summary.csv"), "wb") as b:
        b.write(a.read())
print("wrote", out)
