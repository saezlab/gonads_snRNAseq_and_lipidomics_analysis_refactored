#!/usr/bin/env python3
"""Is any feature counted twice, anywhere in the paper?

James, 21 December 2026: "please can you check for this issue across the paper",
"including the mouse multiome from today". The issue is the one found in CSB336:
MS-DIAL writes a lyso lipid "LPC 18:0" in negative mode and "LPC 18:0/0:0" in
positive, where "/0:0" only says the sn-2 position is vacant. They are one compound,
so a table holding both counts it twice. The same table can also hold one lipid as
several adducts, or the same annotation in both ion modes.

This script does not fix anything. It reports, per dataset:
  n_rows            rows carrying a usable feature name
  n_unique          distinct canonical names
  lyso_pairs        species present BOTH as X(a:b) and as X(a:b/0:0)
  repeated_names    canonical names appearing on more than one row
and prints the offending names so each can be judged by hand. A dataset that is
already merged and deduplicated should report 0 and 0.

Usage: python scripts/reports/audit_duplicate_features.py [out.md]
"""
import csv, os, re, sys, glob

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

def canonical(raw):
    """wp1_canonical_lipid(), as scripts/core/cyp2c38_reference.R defines it."""
    label = str(raw).strip()
    label = label.split("|")[-1].strip()
    m = re.match(r"^([^\s()]+)\s+(.+)$", label)
    return f"{m.group(1)}({m.group(2)})" if m else label

def species(name):
    """Drop the trailing '/0:0' that only marks a vacant sn-2 position."""
    return re.sub(r"/0:0\)$", ")", name)

SKIP = re.compile(r"^(IS[\s|_]|Unknown|w/o MS2|RIKEN)", re.I)

def read_names(path):
    """Return the feature names of a delimited table, whatever its dialect."""
    with open(path, encoding="latin1", newline="") as fh:
        head = fh.readline()
        if not head:
            return []
        delim = ";" if head.count(";") > head.count(",") and head.count(";") > head.count("\t") else (
                "\t" if head.count("\t") > head.count(",") else ",")
        fh.seek(0)
        # MS-DIAL curated exports carry four banner lines before the header.
        rows = list(csv.reader(fh, delimiter=delim))
    if not rows:
        return []
    header_i = 0
    for i, r in enumerate(rows[:6]):
        if any(c.strip().lstrip("\ufeff") in ("Metabolite name", "lipid", "Lipid", "canonical_lipid") for c in r):
            header_i = i
            break
    header = [c.strip().lstrip("\ufeff") for c in rows[header_i]]
    col = next((header.index(c) for c in ("Metabolite name", "canonical_lipid", "lipid", "Lipid") if c in header), None)
    if col is None:
        return []
    out = []
    for r in rows[header_i + 1:]:
        if len(r) <= col:
            continue
        v = r[col].strip()
        if v and not SKIP.match(v):
            out.append(v)
    return out

def audit(path):
    names = read_names(path)
    if not names:
        return None
    canon = [canonical(n) for n in names]
    spec = [species(c) for c in canon]
    have = set(canon)
    lyso = sorted({species(c) for c in canon
                   if c.endswith("/0:0)") and species(c) in have})
    seen, repeated = set(), set()
    for c in canon:
        if c in seen:
            repeated.add(c)
        seen.add(c)
    return dict(rows=len(names), unique=len(set(canon)), unique_species=len(set(spec)),
                lyso=lyso, repeated=sorted(repeated))

TARGETS = []
# The facility deliveries, the three per-cohort merged tables and the legacy per-class tables,
# named apart from the deduplicated Workflow 49 tables that now share data/metabolomics/ with them:
# a deduplicated table is expected to report 0 and 0, so auditing it says nothing.
for pat in ("data/metabolomics/*/raw/**/*.csv", "data/metabolomics/*/raw/**/*.txt",
            "data/metabolomics/*/lipidomics_*.csv", "data/metabolomics/*.csv",
            # The one published human lipid matrix, named by its folder rather than by a
            # wildcard over data/published/: that folder holds every third-party dataset,
            # so a wildcard would pull unrelated tables into this audit as it grows.
            "data/metabolomics/for_bubbles*/*.csv", "data/published/ST000915/*lipid*.csv",
            "results/current/**/*lipid_effects.csv"):
    TARGETS += sorted(glob.glob(os.path.join(ROOT, pat), recursive=True))

def main():
    out = []
    out.append("# Is any feature counted twice? (audit, 21 December 2026)\n")
    out.append("`lyso_pairs`: species present both as `X(a:b)` and as `X(a:b/0:0)` - one compound, two rows.\n")
    out.append("`repeated`: a canonical name on more than one row, usually several adducts of one lipid.\n")
    out.append("| dataset | rows | unique names | unique species | lyso pairs | repeated |")
    out.append("|---|---|---|---|---|---|")
    detail = []
    for p in TARGETS:
        try:
            a = audit(p)
        except Exception as exc:                      # a table this reader cannot parse
            detail.append(f"\n## {os.path.relpath(p, ROOT)}\n\nCOULD NOT READ: {exc}\n")
            continue
        if a is None:
            continue
        rel = os.path.relpath(p, ROOT)
        flag = " ⚠" if (a["lyso"] or a["repeated"]) else ""
        out.append(f"| `{rel}` | {a['rows']} | {a['unique']} | {a['unique_species']} | "
                   f"{len(a['lyso'])}{flag} | {len(a['repeated'])} |")
        if a["lyso"] or a["repeated"]:
            detail.append(f"\n## {rel}\n")
            if a["lyso"]:
                detail.append(f"\nBoth spellings ({len(a['lyso'])}): " + ", ".join(a["lyso"]) + "\n")
            if a["repeated"]:
                detail.append(f"\nRepeated names ({len(a['repeated'])}): "
                              + ", ".join(a["repeated"][:40])
                              + (" ..." if len(a["repeated"]) > 40 else "") + "\n")
    text = "\n".join(out) + "\n" + "".join(detail)
    dest = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "misc_audit_duplicate_features.md")
    with open(dest, "w") as fh:
        fh.write(text)
    print(text[:4000])
    print("\nwrote", dest)

if __name__ == "__main__":
    main()
