#!/usr/bin/env python3
"""Every lipidome in the paper is handled the same way, with the FCG panel as the reference.

check_lipidomics_inputs.py checks the deduplicated tables themselves. This script checks the
other half: that the analysis actually *reads* them, and that nothing quietly goes back to a
facility export or a pre-deduplication merge. It was written on 22 December 2026 after the
CF453 lipids were found to have slipped through the Workflow 49 re-run.

Two checks:

  datasets   Every lipidomics experiment folder in ../misc/data/metabolomics/ appears in manifest.csv, in
             lipid_feature_dedup_summary.csv and in lipid_crosswalk.csv; exactly one
             experiment is the crosswalk's reference, and it is the FCG panel; every other
             experiment's crosswalk rows carry a status from the known set.

  consumers  Every string literal in scripts/ that names a facility export, a legacy
             per-class table or a pre-deduplication facility merge is accounted for in
             docs/provenance/lipid_raw_read_allowlist.csv, which records, per file, how many
             such literals it holds and why they are allowed. A new raw read in a file that is
             already listed changes its count and so fails too: the count is the point.

An allowlist row with status `open` names a real gap that is recorded but not yet closed.
Those are printed in their own section and fail the check, so the repository does not drift
into treating them as settled. Pass --allow-open to see everything else green while they are
being worked on; the reasons name the gap letters of the lipid intake audit.

Exit status 1 if anything fails. Run from the repository root.
"""
import csv
import os
import re
import sys

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SRC = os.path.join(R, "..", "misc", "data", "metabolomics")
TABLES = os.path.join(R, "data", "metabolomics")
ALLOWLIST = os.path.join(R, "docs", "provenance", "lipid_raw_read_allowlist.csv")
REFERENCE = "fcg_liver_csb126"

csv.field_size_limit(10 ** 9)

# A literal naming a facility export, a legacy per-class table or a pre-deduplication merge.
# The deduplicated intake tables are data/metabolomics/<experiment>_merged.csv. The rest is
# under ../misc/data/metabolomics/:
# a delivery is under <experiment>/raw/, and the legacy tables are the loose merges and the
# per-class for_bubbles folders at the root. A literal naming <experiment>_*.csv
# is the Workflow 49 intake and is never a hit.
RAW = re.compile(
    r'''["']([^"'\n]*?(?:(?:data|support)/metabolomics/[^"'\n]*?/raw[^"'\n]*'''
    r'''|../misc/data/metabolomics/for_bubbles[^"'\n]*'''
    r'''|(?:data|support)/metabolomics/[^"'\n]*?lipidomic[^"'\n]*'''
    r'''|(?:data|support)/metabolomics/Normalized-mTIC_curated[^"'\n]*'''
    r'''|Lipid_data_file_JPC_cleaned\.csv'''
    r'''|Normalized-m?TIC_curated[^"'\n]*'''
    r'''|01Data_curated\.txt'''
    r'''|RawData_curated_raw\.txt))["']'''
)
STATUSES = {"reference", "rt_matched_same_name", "rt_matched_renamed", "not_in_fcg",
            "name_conflict", "conflict_target_taken", "name_untestable"}

ALLOW_OPEN = "--allow-open" in sys.argv
fail = []
open_gaps = []


def bad(msg):
    fail.append(msg)


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


# --- datasets ---------------------------------------------------------------------------
manifest = {r["experiment"] for r in read(os.path.join(SRC, "manifest.csv"))}
# ../misc/data/metabolomics/ also holds the legacy per-class tables (for_bubbles*/) and the sorted
# small-molecule delivery, which are not lipidomics experiments. A folder counts as one if the
# manifest names it or it carries its own Workflow 49 table, so a folder that has lost its
# manifest row, and a manifest row that has lost its folder, both still fail below.
folders = sorted(d for d in os.listdir(SRC)
                 if os.path.isdir(os.path.join(SRC, d))
                 and (d in manifest or os.path.isfile(os.path.join(TABLES, d + "_merged.csv"))))
dedup = {r["experiment"]: r for r in read(os.path.join(SRC, "lipid_feature_dedup_summary.csv"))}
crosswalk = {}
for row in read(os.path.join(SRC, "lipid_crosswalk.csv")):
    crosswalk.setdefault(row["experiment"], []).append(row["status"])

for name, have in (("manifest.csv", manifest), ("lipid_feature_dedup_summary.csv", set(dedup)),
                   ("lipid_crosswalk.csv", set(crosswalk))):
    missing = sorted(set(folders) - have)
    extra = sorted(have - set(folders))
    if missing:
        bad(f"{name}: no entry for {missing}")
    if extra:
        bad(f"{name}: names an experiment with no folder: {extra}")

references = sorted(e for e, s in crosswalk.items() if "reference" in s)
if references != [REFERENCE]:
    bad(f"lipid_crosswalk.csv: the reference experiment should be [{REFERENCE}], found {references}")
for exp, statuses in sorted(crosswalk.items()):
    unknown = sorted(set(statuses) - STATUSES)
    if unknown:
        bad(f"{exp}: unknown crosswalk status {unknown}")
    if exp != REFERENCE and "reference" in statuses:
        bad(f"{exp}: carries reference rows but is not the reference experiment")
    if exp in dedup and len(statuses) != int(dedup[exp]["kept"]):
        bad(f"{exp}: {len(statuses)} crosswalk rows but {dedup[exp]['kept']} kept in the dedup summary")

# --- consumers --------------------------------------------------------------------------
found = {}
for dirpath, _, filenames in os.walk(os.path.join(R, "scripts")):
    for filename in sorted(filenames):
        if not filename.endswith((".R", ".py")):
            continue
        path = os.path.join(dirpath, filename)
        if os.path.abspath(path) == os.path.abspath(__file__):
            continue  # this file carries the pattern itself
        rel = os.path.relpath(path, R)
        with open(path, errors="replace") as fh:
            for number, line in enumerate(fh, 1):
                if line.lstrip().startswith("#"):
                    continue
                for literal in RAW.findall(line):
                    found.setdefault(rel, []).append((number, literal))

allowed = {r["path"]: r for r in read(ALLOWLIST)}
for rel in sorted(allowed):
    if rel not in found:
        bad(f"{ALLOWLIST}: lists {rel}, which no longer holds a raw lipid read -- remove the row")

for rel, literals in sorted(found.items()):
    row = allowed.get(rel)
    if row is None:
        bad(f"{rel}: {len(literals)} raw lipid read(s), none allowed. Either read the "
            f"Workflow 49 table data/metabolomics/<experiment>_merged.csv, or add a "
            f"row to {os.path.relpath(ALLOWLIST, R)} saying why the raw export is right here. "
            f"First: line {literals[0][0]}, {literals[0][1]}")
        continue
    if int(row["literals"]) != len(literals):
        bad(f"{rel}: {len(literals)} raw lipid read(s), allowlist records {row['literals']}. "
            f"Lines: {', '.join(str(n) for n, _ in literals)}")
    if row["status"] not in ("ok", "open"):
        bad(f"{rel}: allowlist status {row['status']!r} is not ok or open")
    if row["status"] == "open":
        open_gaps.append((rel, row["category"], row["reason"]))

# --- report ------------------------------------------------------------------------------
print(f"{'experiment':38s} {'kept':>6s} {'crosswalk':>9s}  reference")
for exp in folders:
    kept = dedup.get(exp, {}).get("kept", "-")
    print(f"{exp:38s} {kept:>6s} {len(crosswalk.get(exp, [])):9d}  {'self' if exp == REFERENCE else REFERENCE}")
print(f"\n{len(found)} script(s) hold {sum(len(v) for v in found.values())} raw lipid read(s); "
      f"{len(allowed)} allowed by {os.path.relpath(ALLOWLIST, R)}.")

if open_gaps:
    print(f"\nRecorded but not closed ({len(open_gaps)}):")
    for rel, category, reason in open_gaps:
        print(f"  - {rel} [{category}]\n      {reason}")

if fail:
    print("\nFAILED:")
    for message in fail:
        print("  -", message)
    sys.exit(1)
if open_gaps and not ALLOW_OPEN:
    print("\nFAILED: the gaps above are open. Close them, or pass --allow-open.")
    sys.exit(1)
print("\nAll checks passed.")
