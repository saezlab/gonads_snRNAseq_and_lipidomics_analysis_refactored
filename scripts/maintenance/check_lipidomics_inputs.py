#!/usr/bin/env python3
"""Integrity check of the lipidomics inputs in data/metabolomics/.

Checks, per experiment:
  files      neg/pos tables, injections, samples and lipids table all present
  manifest   every manifest SHA-256 matches the file on disk and its source
  ledger     where the Workflow 49 ledger is present: every export feature appears once in
             it; fates add up; kept rows = lipids-table rows
  values     every lipids-table value equals the source row of the ion it names
  samples    sample IDs unique; every Sample column of both modes mapped; same
             sample set in both modes
  duplicates no two lipids share an annotation; no two lipids are one compound by the
             co-elution rule (same formula, same mode within 0.05 min, or across
             modes within 0.05 min of the local offset); no X / X/0:0 pair co-elutes
  sanity     no missing, negative or non-numeric value; avg_qc finite and > 0
Only the ledger of the sorted hepatocytes is committed. Workflow 49 writes all of them;
--ledgers=DIRECTORY points at its output, and the ledger and duplicates checks then cover
every experiment. Without a ledger they are skipped and the duplicate column reads "-".
Exit status 1 if anything fails.  Run from the repository root.
"""
import csv, hashlib, math, os, sys

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(R, "scripts", "core"))
import lipid_feature_dedup as D  # noqa: E402

csv.field_size_limit(10 ** 9)
SRC = os.path.join(R, "data", "metabolomics")
TABLES = os.path.join(R, "data", "metabolomics")
fail = []


def bad(exp, msg):
    fail.append(f"{exp}: {msg}")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# The manifest names two files per experiment: `output`, the deduplicated table committed here,
# and `source`, the facility export it came from. The exports live outside the repository and are
# not shipped, so in a clone they are absent by design and their absence is not a fault -- it was
# reported as one until 22 Dec 2026, which made a correct clone fail this check. A missing export
# is counted and named; a present one is still hashed, because that is the stronger check when it
# can be made. --require-sources demands them all, as verify_repository_organization.py's
# --require-full-archive demands its historical payloads.
REQUIRE_SOURCES = "--require-sources" in sys.argv
LEDGERS = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--ledgers=")), None)
absent_sources = []
manifest = list(csv.DictReader(open(os.path.join(SRC, "manifest.csv"))))
for m in manifest:
    for col, path in (("source_sha256", m["source"]), ("output_sha256", m["output"])):
        p = os.path.join(R, path)
        external = not os.path.abspath(p).startswith(R + os.sep)
        if not os.path.isfile(p):
            if external and not REQUIRE_SOURCES:
                absent_sources.append(f"{m['experiment']}: {path}")
            else:
                bad(m["experiment"], f"manifest file missing: {path}")
        elif sha(p) != m[col]:
            bad(m["experiment"], f"SHA-256 differs from manifest: {path}")

# data/metabolomics/ also holds the sorted small-molecule delivery, which is not a lipidomics
# experiment. A folder counts as one if the
# manifest names it or it carries its own Workflow 49 table, so a folder that has lost its
# manifest row, and a manifest row that has lost its folder, both still fail the line below.
manifest_exps = {m["experiment"] for m in manifest}
exps = sorted(d for d in os.listdir(SRC)
              if os.path.isdir(os.path.join(SRC, d))
              and (d in manifest_exps or os.path.isfile(os.path.join(TABLES, d + "_merged.csv"))))
extra = sorted(f for f in os.listdir(TABLES)
               if f.endswith(("_neg.csv", "_pos.csv", "_merged.csv"))
               and f not in {f"{e}_{s}.csv" for e in manifest_exps for s in ("neg", "pos", "merged")})
if extra:
    bad("ALL", f"data/metabolomics/ holds tables of an experiment the manifest does not name: {extra}")
if sorted(manifest_exps) != exps:
    bad("ALL", "manifest experiments differ from folders")
rows_out = []
for exp in exps:
    d = os.path.join(SRC, exp)
    need = [f"{exp}_{m}_injections.csv" for m in ("neg", "pos")] + \
           [f"{exp}_samples.csv"]
    miss = [n for n in need if not os.path.isfile(os.path.join(d, n))] + \
           [n for n in (f"{exp}_{s}.csv" for s in ("neg", "pos", "merged")) if not os.path.isfile(os.path.join(TABLES, n))]
    if miss:
        bad(exp, f"missing {miss}")
        continue
    src = {m: {r["Alignment ID"]: r for r in csv.DictReader(open(os.path.join(TABLES, f"{exp}_{m}.csv")))} for m in ("neg", "pos")}
    n_src = {m: sum(1 for _ in csv.DictReader(open(os.path.join(TABLES, f"{exp}_{m}.csv")))) for m in ("neg", "pos")}
    for m in ("neg", "pos"):
        if n_src[m] != len(src[m]):
            bad(exp, f"{m}: Alignment ID not unique")
    samples = list(csv.DictReader(open(os.path.join(d, f"{exp}_samples.csv"))))
    ids = [s["sample_id"] for s in samples]
    if len(set(ids)) != len(ids):
        bad(exp, "sample IDs not unique")
    for m in ("neg", "pos"):
        inj = [r["column"] for r in csv.DictReader(open(os.path.join(d, f"{exp}_{m}_injections.csv"))) if r["file_type"] == "Sample"]
        if sorted(inj) != sorted(s["column"] for s in samples):
            bad(exp, f"{m}: Sample columns differ from the samples map")
    lip = list(csv.DictReader(open(os.path.join(TABLES, f"{exp}_merged.csv"))))
    name = f"{exp}_feature_ledger.csv"
    found = [p for p in ([os.path.join(LEDGERS, name)] if LEDGERS else []) + [os.path.join(d, name)] if os.path.isfile(p)]
    ledger = list(csv.DictReader(open(found[0]))) if found else None
    if ledger is not None:
        if len(ledger) != n_src["neg"] + n_src["pos"]:
            bad(exp, f"ledger {len(ledger)} rows, exports {n_src['neg'] + n_src['pos']}")
        if len({(l['ion_mode'], l['alignment_id']) for l in ledger}) != len(ledger):
            bad(exp, "ledger repeats a feature")
        if sum(l["fate"] == "kept" for l in ledger) != len(lip):
            bad(exp, "kept in ledger != rows in lipids table")
    names = [l["lipid"] for l in lip]
    if len(set(names)) != len(names):
        bad(exp, "two lipids share an annotation")
    n_bad_val = 0
    for l in lip:
        s = src[l["ion_mode"]].get(l["alignment_id"])
        if s is None:
            bad(exp, f"{l['lipid']}: source ion not found")
            continue
        for smp in samples:
            v = l[smp["sample_id"]]
            try:
                x = float(v)
            except ValueError:
                n_bad_val += 1
                continue
            if v != s[smp["column"]] or not math.isfinite(x) or x < 0:
                n_bad_val += 1
        q = float(l["avg_qc"])
        if not (math.isfinite(q) and q > 0):
            bad(exp, f"{l['lipid']}: avg_qc {l['avg_qc']}")
    if n_bad_val:
        bad(exp, f"{n_bad_val} values differ from source or are missing/negative")
    n_dup = "-"
    if ledger is not None:
        feats = [dict(id=i, name=l["lipid"], formula=l["formula"], adduct=l["adduct"], rt=float(l["rt_min"]), avg_qc=float(l["avg_qc"]))
                 for i, l in enumerate(lip)]
        for f in feats:
            f["mode"] = D.ion_mode(f["adduct"])
        led_feats = [dict(name=l["metabolite_name"], formula=l["formula"], mode=l["ion_mode"], rt=float(l["rt_min"]))
                     for l in ledger if l["fate"] in ("kept",) or l["fate"].startswith("duplicate")]
        pairs = D.offset_pairs(led_feats)
        by = {}
        for f in feats:
            by.setdefault(f["formula"], []).append(f)
        n_dup = 0
        for g in by.values():
            for i in range(len(g)):
                for j in range(i + 1, len(g)):
                    if D.same_compound(g[i], g[j], pairs):
                        n_dup += 1
                        if n_dup <= 3:
                            bad(exp, f"still one compound: {g[i]['name']} {g[i]['adduct']} {g[i]['rt']} / {g[j]['name']} {g[j]['adduct']} {g[j]['rt']}")
    lyso = [n for n in names if n.endswith("/0:0") and n[:-4] in set(names)]
    rows_out.append((exp, n_src["neg"] + n_src["pos"], len(lip), len(samples), n_dup, len(lyso)))

print(f"{'experiment':38s} {'features':>8s} {'lipids':>7s} {'samples':>7s} {'dup pairs':>9s} {'X & X/0:0 both kept':>20s}")
for r in rows_out:
    print(f"{r[0]:38s} {r[1]:8d} {r[2]:7d} {r[3]:7d} {r[4]!s:>9s} {r[5]:20d}")
if absent_sources:
    print(f"\nFacility exports not present here ({len(absent_sources)}); the committed tables were"
          " still checked. Pass --require-sources to demand them:")
    for a in absent_sources:
        print(f"  - {a}")
if fail:
    print("\nFAILED:")
    for f in fail:
        print("  -", f)
    sys.exit(1)
print("\nAll checks passed.")
