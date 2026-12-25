#!/usr/bin/env python3
"""Render the assembled supplementary figures to PNG and publish them to Dropbox.

A main figure passes through Illustrator, so a human has to be in that loop. A
supplementary figure never does: ``assemble_supplementary_figures.py`` builds
``results/figure_panels/full_supp_figures/FigureS<n>.pdf`` from the repository's
own panels, and the only thing standing between that PDF and the manuscript
Google Doc is a PNG. Until now James made all 26 of those by hand, every round.
This tool makes them, says which ones Dropbox is missing, and -- only when
asked in so many words -- uploads them.

    # 1. what would change (writes nothing to Dropbox, ever)
    python3 scripts/maintenance/publish_supp_figure_pngs.py check

    # 2. actually upload the ones that differ
    python3 scripts/maintenance/publish_supp_figure_pngs.py publish --yes

``refresh_doc_figures.py --figure allsupp`` then pushes them into the Doc. That
tool reads Dropbox, not this cache, so the chain stays
repo PDF -> Dropbox PNG -> Doc with one authority at each step.

THE EXPORT SETTINGS -- measured, not chosen
-------------------------------------------
The 26 PNGs James exported by hand are a single convention, and it is exactly
poppler's ``pdftoppm -png -r 200 -singlefile``:

    1700 px wide (612 pt page at 200 dpi), 8-bit RGB, no alpha, no interlace,
    pHYs 7874 px/m (200 dpi), chunks IHDR/pHYs/IDAT/IEND and nothing else.

Measured 25 December 2026 against all 26 files in Dropbox: re-rendering the
committed PDFs with that one command reproduced 23 of them byte for byte,
sha256 for sha256. The three that differed (S8, S10, S14) differed because the
*PDF* had been rebuilt since James last exported, which is the staleness this
tool exists to find. So the settings are not a guess and the tool is not
allowed to drift from them: if a render stops matching, suspect the renderer,
not the convention.

The height is whatever the PDF page is -- the supplementary pages grow
downwards -- so it is never fixed here. ``-r 200`` sets both axes and poppler
rounds the page to whole pixels.

WHAT IT WILL NOT DO
-------------------
* It never touches the main figures. They sit in the same ``script_png/``
  folder since 25 December 2026, under names of their own
  (``FCGL_Fig<N>.png``), and the Stop hook keeps them current from
  ``results/figure_panels/full_main_figures/``. Nothing here reads or writes a
  name that is not ``FigureS<N>.png``.
* It never deletes or renames anything in Dropbox. A file there that the repo
  no longer produces is reported and left alone.
* It never writes to the ``.ai`` files or to ``results/figure_panels/``; the
  PNGs are built in a cache outside the repository.
* ``check`` makes no Dropbox write of any kind, and ``publish`` is a dry run
  unless ``--yes`` is given.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from refresh_doc_figures import (
    DROPBOX_DIR,
    ROOT,
    png_size,
    rclone,
    sha256,
)

SUPP_PDF_DIR = ROOT / "results" / "figure_panels" / "full_supp_figures"
# script_png, not supp_png: James folded the two folders into one on
# 25 December 2026, so every PNG the Doc shows is in one place and its
# name says which figure it is.
SUPP_DROPBOX_DIR = f"{DROPBOX_DIR}/script_png"
PDF_NAME = "FigureS{n}.pdf"
PNG_NAME = "FigureS{n}.png"

# Measured from the 26 hand-made exports; see THE EXPORT SETTINGS above.
RENDER_DPI = 200
RENDERER = "pdftoppm"
RENDERER_MEASURED = "poppler 22.12.0"

CACHE_DEFAULT = Path.home() / ".cache" / "fcgl_supp_png"
STATE_NAME = "render_state.json"

FIGURE_PDF = re.compile(r"^FigureS(\d+)\.pdf$")
FIGURE_PNG = re.compile(r"^FigureS(\d+)\.png$")


# --------------------------------------------------------------------------
# The repository side


def figures_on_disk() -> list[int]:
    """Every FigureS<n>.pdf the assembler has produced, in numeric order.

    Read from the folder rather than hard-coded: the supplement has been
    renumbered three times already (docs/handoffs/*renumbering*), and a tool
    that carried its own idea of how many there are would quietly skip the new
    ones.
    """
    if not SUPP_PDF_DIR.is_dir():
        sys.exit(
            f"{SUPP_PDF_DIR.relative_to(ROOT)} does not exist. Build the pages "
            "first:\n  python3 scripts/reports/assemble_supplementary_figures.py"
        )
    numbers = sorted(
        int(match.group(1))
        for match in (FIGURE_PDF.match(path.name) for path in SUPP_PDF_DIR.iterdir())
        if match
    )
    if not numbers:
        sys.exit(f"no FigureS<n>.pdf in {SUPP_PDF_DIR.relative_to(ROOT)}")
    expected = list(range(1, len(numbers) + 1))
    if numbers != expected:
        print(
            f"NOTE: the supplementary PDFs are {numbers}, not a run from 1 to "
            f"{len(numbers)}. Renumbering may be half done; this tool follows "
            "the files it finds.\n"
        )
    return numbers


def chosen(args, available: list[int]) -> list[int]:
    if args.figure in (None, "all"):
        return list(available)
    wanted: list[int] = []
    for piece in str(args.figure).split(","):
        piece = piece.strip().lstrip("Ss")
        if not piece.isdigit():
            sys.exit(f"--figure takes 'all', a number, or a list like 'S8,S10,S14' (got {piece!r})")
        number = int(piece)
        if number not in available:
            sys.exit(f"there is no FigureS{number}.pdf; available: {available}")
        wanted.append(number)
    return sorted(dict.fromkeys(wanted))


# --------------------------------------------------------------------------
# Rendering


def render_state(cache: Path) -> dict:
    path = cache / STATE_NAME
    if path.exists():
        try:
            return json.loads(path.read_text())
        except json.JSONDecodeError:
            pass  # a truncated cache is not worth an error; just re-render
    return {"renderer": "", "dpi": RENDER_DPI, "figures": {}}


def save_render_state(cache: Path, state: dict) -> None:
    (cache / STATE_NAME).write_text(json.dumps(state, indent=1, sort_keys=True) + "\n")


def renderer_version() -> str:
    try:
        done = subprocess.run([RENDERER, "-v"], capture_output=True, text=True, timeout=60)
    except FileNotFoundError:
        sys.exit(
            f"{RENDERER} not found. The supplementary PNGs are poppler's output "
            f"({RENDERER_MEASURED}); install poppler-utils rather than substituting "
            "another renderer, or the exports stop matching the ones already in Dropbox."
        )
    text = (done.stderr or done.stdout or "").strip().splitlines()
    return text[0].strip() if text else "unknown"


def render(numbers: list[int], cache: Path, force: bool = False) -> dict[int, Path]:
    """Render each figure whose source PDF has changed; return every PNG path.

    A figure is re-rendered only when its PDF's sha256 differs from the one
    recorded for the PNG sitting in the cache -- the same "fingerprint, then
    decide" shape the panels Stop hook uses, so the common case costs nothing.
    """
    cache.mkdir(parents=True, exist_ok=True)
    state = render_state(cache)
    version = renderer_version()
    if state.get("renderer") and state["renderer"] != version:
        print(f"NOTE: renderer changed, {state['renderer']!r} -> {version!r}; re-rendering all.")
        force = True
    if version != RENDERER_MEASURED and RENDERER_MEASURED.split()[-1] not in version:
        print(
            f"NOTE: this is {version}, and the PNGs in Dropbox were made with "
            f"{RENDERER_MEASURED}. The pages will be right, but the bytes may "
            "differ from the hand-made exports, so everything may read as stale once.\n"
        )
    state["renderer"] = version
    state["dpi"] = RENDER_DPI

    out: dict[int, Path] = {}
    stale: list[tuple[int, Path, Path, str]] = []
    reused = 0
    for n in numbers:
        pdf = SUPP_PDF_DIR / PDF_NAME.format(n=n)
        png = cache / PNG_NAME.format(n=n)
        if not pdf.is_file():
            sys.exit(f"{pdf} is missing; run the supplementary assembler first")
        source = sha256(pdf)
        kept = state["figures"].get(str(n), {})
        out[n] = png
        if (not force and png.exists()
                and kept.get("pdf_sha256") == source
                and kept.get("png_sha256") == sha256(png)):
            reused += 1
            continue
        stale.append((n, pdf, png, source))

    def one(job: tuple[int, Path, Path, str]) -> tuple[int, str]:
        _, pdf, png, _ = job
        done = subprocess.run(
            [RENDERER, "-png", "-r", str(RENDER_DPI), "-singlefile",
             str(pdf), str(png.with_suffix(""))],
            capture_output=True, text=True, timeout=900,
        )
        if done.returncode != 0 or not png.exists():
            return job[0], (done.stderr or done.stdout).strip().splitlines()[-1:] or ["no output"]
        return job[0], ""

    # Each page is an independent pdftoppm process, so the 26 of them are a
    # wall-clock second in parallel against twenty seconds one after another.
    failures = []
    if stale:
        with ThreadPoolExecutor(max_workers=min(8, len(stale))) as pool:
            for n, problem in pool.map(one, stale):
                if problem:
                    failures.append((n, problem))
    if failures:
        for n, problem in failures:
            print(f"{RENDERER} failed on {PDF_NAME.format(n=n)}: {problem}")
        sys.exit(f"{len(failures)} page(s) did not render; nothing was published")
    for n, _, png, source in stale:
        width, height = png_size(png)
        state["figures"][str(n)] = {
            "pdf_sha256": source,
            "png_sha256": sha256(png),
            "png_px": [width, height],
            "rendered_at": _dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        }
    rendered = [n for n, _, _, _ in stale]
    save_render_state(cache, state)
    if rendered:
        print(f"rendered at {RENDER_DPI} dpi: "
              f"{', '.join('S%d' % n for n in rendered)}  ({reused} unchanged)")
    else:
        print(f"nothing to render: all {reused} source PDFs are unchanged since the last render")
    return out


# --------------------------------------------------------------------------
# The Dropbox side


def remote_hashes() -> dict[str, str]:
    """name -> Dropbox content hash for everything in script_png, in one call."""
    done = subprocess.run(
        [rclone(), "lsjson", SUPP_DROPBOX_DIR, "--hash", "--files-only"],
        capture_output=True, text=True, timeout=900,
    )
    if done.returncode != 0:
        sys.exit(f"cannot list {SUPP_DROPBOX_DIR}: "
                 f"{(done.stderr or done.stdout).strip().splitlines()[-1:]}")
    return {
        entry["Name"]: (entry.get("Hashes") or {}).get("dropbox") or "NOHASH"
        for entry in json.loads(done.stdout)
    }


def local_hashes(cache: Path) -> dict[str, str]:
    """Dropbox-format hashes of the rendered PNGs, in one call.

    Dropbox's hash is not sha256, so the comparison has to be made in its
    currency; rclone computes it locally for a whole directory at once.
    """
    done = subprocess.run(
        [rclone(), "hashsum", "dropbox", str(cache)],
        capture_output=True, text=True, timeout=900,
    )
    if done.returncode != 0:
        sys.exit(f"cannot hash {cache}: "
                 f"{(done.stderr or done.stdout).strip().splitlines()[-1:]}")
    out = {}
    for line in done.stdout.splitlines():
        digest, _, name = line.strip().partition("  ")
        if FIGURE_PNG.match(name.strip()):
            out[name.strip()] = digest
    return out


def compare(numbers: list[int], available: list[int], cache: Path) -> tuple[list[dict], list[str]]:
    """Which of `numbers` differ in Dropbox, and what Dropbox holds that
    `available` -- every figure the repository still builds -- does not."""
    remote = remote_hashes()
    local = local_hashes(cache)
    rows = []
    for n in numbers:
        name = PNG_NAME.format(n=n)
        png = cache / name
        width, height = png_size(png)
        mine, theirs = local.get(name), remote.get(name)
        if mine is None:
            sys.exit(f"{png} was not rendered; this is a bug, re-run with --force")
        if theirs is None:
            state = "MISSING"
        elif theirs == "NOHASH":
            state = "UNKNOWN"
        elif theirs == mine:
            state = "CURRENT"
        else:
            state = "STALE"
        rows.append({
            "figure": n, "name": name, "state": state,
            "png_px": [width, height], "bytes": png.stat().st_size,
            "local_hash": mine, "remote_hash": theirs,
        })
    still_built = set(available)
    extra = sorted(
        name for name in remote
        if FIGURE_PNG.match(name)
        and int(FIGURE_PNG.match(name).group(1)) not in still_built
    )
    return rows, extra


def report(rows: list[dict], extra: list[str]) -> list[dict]:
    for row in rows:
        detail = {
            "CURRENT": "Dropbox holds exactly these bytes",
            "STALE": "the repository's PDF now renders to something else",
            "MISSING": "not in Dropbox at all",
            "UNKNOWN": "Dropbox returned no hash for it",
        }[row["state"]]
        px = f"{row['png_px'][0]}x{row['png_px'][1]} px"
        print(f"Figure S{row['figure']:<3d} {row['state']:<8} {px:<14}"
              f"{row['bytes']:>9,} bytes   {detail}")
    if extra:
        print(f"\nIn Dropbox but no longer produced by the repository: {', '.join(extra)}")
        print("  Left alone -- this tool never deletes. Remove them by hand if a "
              "renumbering orphaned them.")
    return [row for row in rows if row["state"] in ("STALE", "MISSING", "UNKNOWN")]


# --------------------------------------------------------------------------
# Commands


def cmd_render(args) -> int:
    cache = Path(args.cache)
    render(chosen(args, figures_on_disk()), cache, force=args.force)
    print(f"PNGs are in {cache}")
    return 0


def cmd_check(args) -> int:
    cache = Path(args.cache)
    available = figures_on_disk()
    numbers = chosen(args, available)
    render(numbers, cache, force=args.force)
    print()
    rows, extra = compare(numbers, available, cache)
    needs = report(rows, extra)
    print()
    if not needs:
        print(f"Every supplementary PNG in Dropbox matches the repository's PDFs "
              f"({len(rows)} checked). Nothing to publish.")
        return 0
    which = ",".join("S%d" % row["figure"] for row in needs)
    print(f"Dropbox is behind the repository for {len(needs)} of {len(rows)}: {which}")
    print(f"  python3 {Path(__file__).relative_to(ROOT)} publish --figure {which} --yes")
    print("  (leave --yes off for a dry run; nothing above has been written anywhere)")
    return 0


def cmd_publish(args) -> int:
    if not SUPP_DROPBOX_DIR.endswith("/script_png"):
        sys.exit(f"refusing to publish to {SUPP_DROPBOX_DIR}: this tool only ever "
                 "writes to the script_png folder")
    cache = Path(args.cache)
    available = figures_on_disk()
    numbers = chosen(args, available)
    render(numbers, cache, force=args.force)
    print()
    rows, extra = compare(numbers, available, cache)
    needs = report(rows, extra)
    print()
    if not needs:
        print("Nothing to publish.")
        return 0
    if not args.yes:
        print(f"DRY RUN -- nothing was written. {len(needs)} file(s) would be copied "
              f"to {SUPP_DROPBOX_DIR}:")
        for row in needs:
            print(f"  {row['name']}  ({row['state'].lower()})")
        print("\nRe-run with --yes to upload. Writing to James's Dropbox is his call.")
        return 0
    uploaded, failed = [], []
    for row in needs:
        done = subprocess.run(
            [rclone(), "copyto", str(cache / row["name"]),
             f"{SUPP_DROPBOX_DIR}/{row['name']}", "--checksum", "--retries", "5"],
            capture_output=True, text=True, timeout=1800,
        )
        if done.returncode == 0:
            uploaded.append(row["name"])
            print(f"pushed: {row['name']}")
        else:
            failed.append(row["name"])
            print(f"ERROR uploading {row['name']}: "
                  f"{(done.stderr or done.stdout).strip().splitlines()[-1:]}")
    print(f"\nuploaded {len(uploaded)}, failed {len(failed)}")
    if uploaded:
        print("Now push them into the Doc:")
        print("  python3 scripts/maintenance/refresh_doc_figures.py check --doc BEFORE.json")
    return 1 if failed else 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    sub = parser.add_subparsers(dest="command", required=True)

    def common(p):
        p.add_argument("--figure", default="all",
                       help="'all', a number, or a list: S8,S10,S14")
        p.add_argument("--cache", default=str(CACHE_DEFAULT),
                       help=f"where the PNGs are built (default {CACHE_DEFAULT})")
        p.add_argument("--force", action="store_true",
                       help="re-render even when the source PDF has not changed")
        return p

    p = common(sub.add_parser("render", help="render the PDFs that changed; no network"))
    p.set_defaults(func=cmd_render)

    p = common(sub.add_parser("check", help="report which Dropbox PNGs are stale; writes nothing"))
    p.set_defaults(func=cmd_check)

    p = common(sub.add_parser("publish", help="upload the stale PNGs (needs --yes)"))
    p.add_argument("--yes", action="store_true",
                   help="actually write to Dropbox; without it this is a dry run")
    p.set_defaults(func=cmd_publish)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
