"""Fail when a saved PDF under results/ contains no page.

R's `pdf()` device closes happily on a file where nothing was ever drawn. What
it leaves behind is a structurally valid PDF -- xref, trailer and `%%EOF` all
present -- whose page tree reads `/Type /Pages /Kids [ ] /Count 0`. At 8 x 10
inches that is 3,611 bytes of device preamble and no figure. It opens without
error, hashes like any other file, and survives every byte-ledger check in this
repository, because a ledger records that a file has not changed, not that it
was ever worth keeping.

That is how two figures went missing without anyone noticing:

  * `variance_explained_pheatmap.pdf` was empty from the day it entered the
    repository (December 2025) until December 2026 -- through a layout freeze
    and three whole-repository re-runs. See
    `docs/corrections/2026-12-23_variance_explained_pheatmap_no_page.md`.
  * `lipid_only_summary_heatmap.pdf` was written empty hours after that note was
    filed, on 23 December 2026, by the identical mechanism.

The correction note closed by observing that "no validator in the repository
opens a committed PDF" and that "a page-count assertion over the tracked PDFs
would have caught this in December 2025". This is that assertion. Run it over a
results tree; it exits non-zero if anything in there has no page.

Usage:
    PYTHONPATH=scripts/maintenance python3 scripts/maintenance/check_pdf_outputs.py
    PYTHONPATH=scripts/maintenance python3 scripts/maintenance/check_pdf_outputs.py --root results/current
"""
import argparse
import json
import re
import sys
from pathlib import Path

from repository_paths import ROOT

PAGES_DICT = re.compile(rb"/Type\s*/Pages\b[^>]*")
COUNT = re.compile(rb"/Count\s+(\d+)")
PAGE_OBJ = re.compile(rb"/Type\s*/Page[^s]")
COMPRESSED = re.compile(rb"/ObjStm|/XRef")

# Read enough to reach the page tree without pulling whole rasterised figures
# into memory. R's device writes it in the first few hundred bytes; the biggest
# page tree in this repository sits well inside this window.
PROBE_BYTES = 4 * 1024 * 1024


def inspect(path: Path) -> str | None:
    """Return a one-line reason the PDF is unusable, or None when it is fine."""
    size = path.stat().st_size
    if size == 0:
        return "zero bytes"

    with path.open("rb") as fh:
        head = fh.read(PROBE_BYTES)

    if b"%PDF" not in head[:1024]:
        return "no %PDF header"

    tree = PAGES_DICT.search(head)
    if tree:
        count = COUNT.search(tree.group(0))
        if count and int(count.group(1)) == 0:
            return "no page (/Count 0) -- the device was closed with nothing drawn on it"
        return None

    # No page tree in the probe window. Only call that broken when there is also
    # no page object and no compressed cross-reference that could hold one, so
    # that unusual-but-valid producers are not failed on a guess.
    if not PAGE_OBJ.search(head) and not COMPRESSED.search(head):
        if size <= PROBE_BYTES:
            return "no page tree and no page object"
    return None


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, default=ROOT / "results",
                   help="Tree to scan (default: results/)")
    p.add_argument("--json", action="store_true", help="Print the full report as JSON")
    args = p.parse_args()

    root = args.root if args.root.is_absolute() else ROOT / args.root
    if not root.is_dir():
        p.error(f"Not a directory: {root}")

    broken, scanned = [], 0
    for path in sorted(root.rglob("*.pdf")):
        if not path.is_file():
            continue
        scanned += 1
        try:
            reason = inspect(path)
        except OSError as exc:
            reason = f"unreadable: {exc}"
        if reason:
            rel = path.relative_to(ROOT) if path.is_relative_to(ROOT) else path
            broken.append(dict(path=str(rel), bytes=path.stat().st_size, reason=reason))

    summary = dict(passed=not broken, root=str(root.relative_to(ROOT) if root.is_relative_to(ROOT) else root),
                   scanned=scanned, broken=len(broken), files=broken)
    if args.json:
        print(json.dumps(summary, indent=2))
    else:
        print(json.dumps({k: summary[k] for k in ("passed", "root", "scanned", "broken")}, indent=2))
        for row in broken:
            print(f"  BROKEN  {row['path']}  ({row['bytes']} bytes): {row['reason']}", file=sys.stderr)
    return int(bool(broken))


if __name__ == "__main__":
    raise SystemExit(main())
