#!/usr/bin/env python3
"""22 Dec 2026, task 28/30: copy a re-run's outputs over the release files they replace.

Only files that already exist in the destination are overwritten, so a run can never add stray
files to a release, and release files the run does not write are left alone. Both are listed,
so nothing is promoted silently. Nothing is deleted.

Usage (repository root):
  promote_run_20261222.py RUN_DIR DEST_DIR [--map RUN_SUBPATH=DEST_SUBPATH ...] [--dry-run]
  --map  a run file or folder that the release keeps under another relative path
         (e.g. Fig3FG_matched_ULM.csv=fig3fg_matched/Fig3FG_matched_ULM.csv)
Refuses a destination outside results/current or results/revision_controls.
"""
import argparse
import filecmp
import os
import shutil
import sys

P = argparse.ArgumentParser()
P.add_argument("run")
P.add_argument("dest")
P.add_argument("--map", action="append", default=[])
P.add_argument("--dry-run", action="store_true")
A = P.parse_args()
run, dest = os.path.normpath(A.run), os.path.normpath(A.dest)
if not dest.startswith(("results/current/", "results/revision_controls/")):
    sys.exit("destination must be under results/current/ or results/revision_controls/")
if not (os.path.isdir(run) and os.path.isdir(dest)):
    sys.exit("RUN_DIR and DEST_DIR must both exist")
maps = [m.split("=", 1) for m in A.map]


def target(rel):
    for a, b in maps:
        if rel == a or rel.startswith(a.rstrip("/") + "/"):
            return b + rel[len(a):]
    return rel


copied, same, no_counterpart = [], [], []
run_targets = set()
for root, _, files in os.walk(run):
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), run)
        t = target(rel)
        run_targets.add(t)
        d = os.path.join(dest, t)
        if not os.path.isfile(d):
            no_counterpart.append(rel)
        elif filecmp.cmp(os.path.join(run, rel), d, shallow=False):
            same.append(t)
        else:
            copied.append(t)
            if not A.dry_run:
                shutil.copyfile(os.path.join(run, rel), d)
if not copied and not same:
    sys.exit(f"nothing promoted: none of the {len(no_counterpart)} files in {run} has a counterpart in {dest}")
not_written = []
for root, _, files in os.walk(dest):
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), dest)
        if rel not in run_targets:
            not_written.append(rel)
verb = "would copy" if A.dry_run else "copied"
print(f"{verb} {len(copied)}, identical {len(same)}, run files with no release counterpart {len(no_counterpart)}, "
      f"release files the run does not write {len(not_written)}")
for t in sorted(copied):
    print(f"  {verb}: {t}")
for r in sorted(no_counterpart):
    print(f"  not promoted (no counterpart): {r}")
for r in sorted(not_written):
    print(f"  left as is (not in run): {r}")
