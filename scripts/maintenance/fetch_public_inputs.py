#!/usr/bin/env python3
"""Download public input files listed in data/external/public_downloads.csv and check them.

    python3 scripts/maintenance/fetch_public_inputs.py --list
    python3 scripts/maintenance/fetch_public_inputs.py --set=GSE328206 --output=FOLDER

A file already in FOLDER with the right SHA-256 is kept. A file whose bytes differ from the listed
SHA-256 is removed and the script stops. The commands that read each set are in data/external/README.md.
"""
import argparse
import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

LIST = Path(__file__).resolve().parents[2] / "data/external/public_downloads.csv"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--set")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    rows = list(csv.DictReader(open(LIST, encoding="utf-8")))
    if args.list or not args.set:
        for name in dict.fromkeys(row["set"] for row in rows):
            part = [row for row in rows if row["set"] == name]
            print(f"{name}\t{len(part)} files\t{sum(int(row['bytes']) for row in part) / 1e6:.1f} MB\t{part[0]['used_by']}")
        return
    part = [row for row in rows if row["set"] == args.set]
    if not part or args.output is None:
        sys.exit("Name a set from --list and an --output folder.")
    args.output.mkdir(parents=True, exist_ok=True)
    for row in part:
        target = args.output / row["file"]
        target.parent.mkdir(parents=True, exist_ok=True)
        if not (target.exists() and sha256(target) == row["sha256"]):
            partial = target.with_name(target.name + ".part")
            request = urllib.request.Request(row["url"], headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(request, timeout=120) as source, open(partial, "wb") as handle:
                while block := source.read(1 << 20):
                    handle.write(block)
            if sha256(partial) != row["sha256"]:
                partial.unlink()
                sys.exit(f"{row['url']} no longer has the listed SHA-256.")
            partial.replace(target)
        print(target)


if __name__ == "__main__":
    main()
