#!/usr/bin/env python3
"""Refresh the figure images in the manuscript Google Doc from the Dropbox PNGs.

All 26 PNGs sit together in ``.../resubmission/Figures/script_png``:
``FCGL_Fig1.png`` ... ``FCGL_Fig6.png``, rendered by the Stop hook from
``results/figure_panels/full_main_figures/Figure<N>.pdf``, and
``FigureS1.png`` ... ``FigureS20.png``, rendered by
``publish_supp_figure_pngs.py`` from ``full_supp_figures/FigureS<N>.pdf``.
They were in two folders until 25 December 2026, when the supplementary PNGs
were folded in with the main ones: both sets come out of the repository by
script, so one folder says so. This tool pushes those PNGs into the manuscript
Google Doc so that none of the 26 has to be pasted by hand.

Figures are named the way the Doc names them: ``--figure 3`` for a main figure,
``--figure S14`` for a supplementary one. ``all`` still means the six main
figures and nothing else; ``allsupp`` means S1-S20 and ``everything`` means
both. A list or a range works anywhere one figure does: ``--figure S4-S9``,
``--figure 3,S14,S17``.

WHAT THIS SCRIPT CAN AND CANNOT DO
----------------------------------
There are no Google credentials on this machine. The only route to the Doc is
the Google Docs MCP connector, which only a Claude session can call. So this
script does every part that can be done locally -- reading Dropbox through
rclone, minting share links, deciding what is stale, computing the correct
image geometry, building the exact API requests, and verifying the result --
and the Claude session makes the two connector calls. Each step is a separate
subcommand so that nothing is done on trust.

TYPICAL SESSION (a new Figure 3 png has been dropped in that folder)
----------------------------------------------------------------------
    # 1. read the Doc; the harness saves the full JSON to a file
    #    read_doc(documentId=DOC_ID, suggestionsViewMode="SUGGESTIONS_INLINE")
    python3 scripts/maintenance/refresh_doc_figures.py check --doc BEFORE.json

    # 2. build the request, then send it with update_doc(writeMode="EDIT")
    python3 scripts/maintenance/refresh_doc_figures.py plan --figure 3 --doc BEFORE.json

    # 3. read the Doc again into AFTER.json, then
    python3 scripts/maintenance/refresh_doc_figures.py verify \\
        --before BEFORE.json --after AFTER.json --figure 3 --commit-record

``check`` on its own (no ``--doc``) answers from the record alone and says so.
``--figure all`` works everywhere ``--figure N`` does. Re-running is safe: a
figure that is already current is reported and skipped.

THE ASPECT-RATIO RULE -- the most important thing in this file
---------------------------------------------------------------
Google's ``replaceImage`` keeps the frame the old image occupied and offers
only ``CENTER_CROP``. It cannot rescale. So if the new PNG is not the same
shape as the frame, the swap silently CROPS the artwork -- no error, just a
figure with its edges cut off. Because figure images are written as direct
edits, there is no tracked suggestion in which to catch that.

Therefore: when the proportions do not match, this tool REFUSES to swap. It
prints both ratios and the height the frame should have, and stops.

Do not "fix" that refusal by forcing the write. The supported way through is
``plan --resize``, which does not crop: it removes the old image and inserts
the new one at the corrected height, in the same paragraph at the same index,
so the picture keeps its proportions. That path touches document indices, so
it is guarded by the revision id and must be verified afterwards.

The rule is not relaxed for the supplementary figures -- it matters MORE there.
They are taller and narrower than the main figures, and the repository rebuilds
them whenever a panel changes, so their height moves without anybody deciding
it should. Measured 25 December 2026: Figure S14 grew from 1700x1560 to
1700x2121 px when its panels changed, which is 26.45% off the frame in the Doc.
A plain swap would have thrown away a quarter of that figure.

SCOPE -- read this before widening anything
-------------------------------------------
Direct (non-suggestion) edits are authorised for *figure images only*: main
and supplementary figure PNGs are the one exception to the no-direct-editing
rule. Legends, captions, prose and citations remain tracked
suggestions, always, and the reviewer letter is out of scope entirely. This
script only ever touches inline image objects. If a figure cannot be refreshed
without changing surrounding structure, it refuses and says so.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import re
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path

DOC_ID = "10LRdD_AYZuzE88dNd87RdQFUhnewAr-kBXCQAYw_1Cs"
DROPBOX_DIR = (
    "dropbox:postdoc/manuscripts/ms_fourcoregenotypesliver/"
    "fcgl_firstsubmission/resubmission/Figures"
)
PNG_NAME = "FCGL_Fig{n}.png"
FIGURES = (1, 2, 3, 4, 5, 6)

# The supplementary PNGs sit in script_png with the six main ones, rendered
# from the repository by publish_supp_figure_pngs.py. They had their own
# supp_png/ folder until 25 December 2026, when they were folded into
# script_png; the 20 names cannot collide with the six FCGL_Fig<N>.png. The
# panels/ subfolder was deleted earlier that day, when whole main figures began
# to be assembled from the repository and the per-panel copies the .ai files
# linked stopped being part of any chain.
SUPP_DROPBOX_DIR = f"{DROPBOX_DIR}/script_png"

# A main figure can be read from one of three places in that folder, and the
# choice is the whole question of which authority the Doc follows. "" is the
# top level, where a PNG exported from the .ai by hand was dropped, and it
# stays the default so every command already in use means what it did. The two
# subfolders were made on 25 December 2026, when the script-assembled figures
# went into the Doc in place of the hand exports and both were kept side by
# side: script_png holds the renders of
# results/figure_panels/full_main_figures/Figure<N>.pdf, illustrator_png a copy
# of the hand exports as they stood that day. Nothing here ever writes to
# Dropbox; this only decides which of the three a push reads.
# Later the same day the six top-level PNGs were deleted and the .ai files moved out of the way,
# so "" names a folder that no longer holds any main figure. It is kept only so an old command
# fails with a clear message instead of a missing file, and the default is now script_png: the
# Doc's source is the repository. The hand exports went with the artwork into graveyard/ when the
# Illustrator chain was archived, and are reachable only to put the Doc back to them.
MAIN_SOURCES = ("script_png", "graveyard/illustrator_png", "")
_MAIN_SOURCE = "script_png"
SUPP_PNG_NAME = "FigureS{n}.png"
SUPP_FIGURES = tuple(range(1, 21))

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "docs" / "doc_main_figure_images.json"
# Kept apart from the main record, and written one line per figure: 19 entries
# in the main record's spread-out form would be hundreds of lines nobody reads.
SUPP_RECORD = ROOT / "docs" / "doc_supp_figure_images.json"

# Below this relative difference the frame already matches the artwork and
# replaceImage crops nothing. Above it, see THE ASPECT-RATIO RULE above.
RATIO_TOLERANCE = 0.003

# A main figure's legend runs on from its number ("Figure 3: Gonadal sex ...").
# A supplementary one is a line of its own ("Figure S14") with the lettered
# caption in the paragraphs below, so it is matched whole. The two cannot
# collide: the main pattern needs a digit straight after "Figure".
LEGEND = re.compile(r"^\s*Figure\s*(\d+)\s*:")
SUPP_LEGEND = re.compile(r"^Figure\s*S\s*(\d+)$")
# What a figure's PNG is called, as stamped into an image's sourceUri.
STAMPED = re.compile(r"/((?:FCGL_Fig|FigureS)\d+\.png)(?:[?#]|$)")


# --------------------------------------------------------------------------
# Which figure is which
#
# A figure is named by a short id: "3" for a main figure, "S14" for a
# supplementary one -- the names the Doc itself uses, so what is typed, what is
# printed and what is recorded are all the same string.


def is_supp(fig: str) -> bool:
    return fig.startswith("S")


def png_name(fig: str) -> str:
    return SUPP_PNG_NAME.format(n=fig[1:]) if is_supp(fig) else PNG_NAME.format(n=fig)


def dropbox_dir(fig: str) -> str:
    if is_supp(fig):
        return SUPP_DROPBOX_DIR
    if not _MAIN_SOURCE:
        sys.exit("--main-source '' is the top of the Figures folder, which has held no "
                 "FCGL_Fig<N>.png since it was emptied on 25 December 2026. Use "
                 "script_png (the repository's assembly, the default) or graveyard/illustrator_png "
                 "(the last hand exports).")
    return f"{DROPBOX_DIR}/{_MAIN_SOURCE}"


def fig_order(fig: str) -> tuple[int, int]:
    """Main figures first, then supplementary, both in numeric order."""
    return (1, int(fig[1:])) if is_supp(fig) else (0, int(fig))


# --------------------------------------------------------------------------
# Dropbox


def rclone() -> str:
    for candidate in (Path.home() / ".local/bin/rclone", "rclone"):
        found = shutil.which(str(candidate))
        if found:
            return found
    sys.exit("rclone not found; expected ~/.local/bin/rclone")


_PREFETCHED: set[str] = set()


def prefetch(figures: list[str], cache: Path) -> None:
    """Fetch every PNG a run will look at, in one rclone call per folder.

    One call per figure was tolerable for six and is not for thirty-two: each
    costs about a second of handshake whatever the file size. rclone still
    compares and transfers exactly what it would have one at a time, so this is
    the same fetch, batched. A failure here is not fatal: only the names this
    actually brought down are treated as fresh, and ``dropbox_png`` fetches any
    other file itself, with its own retries.
    """
    cache.mkdir(parents=True, exist_ok=True)
    folders: dict[str, list[str]] = {}
    for fig in figures:
        folders.setdefault(dropbox_dir(fig), []).append(png_name(fig))
    for folder, names in folders.items():
        # Anchored with a leading slash: a main figure's six names exist in
        # script_png and again in graveyard/illustrator_png, and an unanchored
        # filter would descend into every subfolder looking for them.
        includes = [arg for name in names for arg in ("--include", f"/{name}")]
        done = subprocess.run(
            [rclone(), "copy", folder, str(cache), "--transfers", "8", *includes],
            capture_output=True, text=True, timeout=1800,
        )
        if done.returncode == 0:
            _PREFETCHED.update(name for name in names if (cache / name).exists())


def dropbox_png(fig: str, cache: Path, tries: int = 3) -> Path:
    """Copy this figure's PNG out of Dropbox into cache, return the local path.

    Dropbox rate-limits a burst of calls and rclone then exits non-zero, so a
    failure here is usually transient. Retry a little, then say plainly what
    went wrong rather than dying in a traceback halfway through a run.
    """
    cache.mkdir(parents=True, exist_ok=True)
    name = png_name(fig)
    if name in _PREFETCHED and (cache / name).exists():
        return cache / name  # brought down by prefetch() in this run
    folder = dropbox_dir(fig)
    last = ""
    for attempt in range(tries):
        if attempt:
            time.sleep(2 * attempt)
        done = subprocess.run(
            [rclone(), "copy", f"{folder}/{name}", str(cache)],
            capture_output=True, text=True, timeout=900,
        )
        if done.returncode == 0 and (cache / name).exists():
            return cache / name
        last = (done.stderr or done.stdout or "").strip().splitlines()[-1:] or [""]
        last = last[0]
    sys.exit(
        f"could not fetch {name} from Dropbox after {tries} tries: {last}\n"
        f"  (if this persists, check the file really is at {folder}/)"
    )


def share_link(fig: str) -> str:
    """Mint (or re-fetch) the Dropbox share link, in the form Google accepts.

    Always re-minted rather than read from the record: Dropbox issues a NEW
    rlkey if a file is deleted and re-uploaded instead of overwritten, which
    would silently invalidate a stored link. Minting is idempotent for a file
    that is merely overwritten, so this costs nothing and removes the trap.
    """
    out = subprocess.run(
        [rclone(), "link", f"{dropbox_dir(fig)}/{png_name(fig)}"],
        check=True, capture_output=True, text=True, timeout=300,
    ).stdout.strip().splitlines()[-1].strip()
    # Google's insertInlineImage rejects "&dl=0"; it accepts "&raw=1".
    return re.sub(r"[?&]dl=0$", "", out) + "&raw=1"


def png_size(path: Path) -> tuple[int, int]:
    with path.open("rb") as handle:
        head = handle.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        sys.exit(f"{path} is not a PNG")
    return struct.unpack(">II", head[16:24])


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# --------------------------------------------------------------------------
# The Doc


def load_doc(path: Path) -> dict:
    data = json.loads(Path(path).read_text())
    doc = data.get("content", data)
    if doc.get("documentId") != DOC_ID:
        sys.exit(
            f"{path} is document {doc.get('documentId')}, not the manuscript "
            f"({DOC_ID}). Read the right document."
        )
    if doc.get("suggestionsViewMode") != "SUGGESTIONS_INLINE":
        sys.exit(
            f"{path} was read as {doc.get('suggestionsViewMode')}. Indices are "
            "only true in SUGGESTIONS_INLINE; re-read with that mode."
        )
    return doc


def body(doc: dict) -> list:
    return doc["tabs"][0]["documentTab"]["body"]["content"]


def all_images(doc: dict) -> list[dict]:
    """Every inline image, in document order, with its frame and provenance."""
    objects = doc["tabs"][0]["documentTab"].get("inlineObjects", {})
    out = []
    for element in body(doc):
        if "paragraph" not in element:
            continue
        for piece in element["paragraph"].get("elements", []):
            if "inlineObjectElement" not in piece:
                continue
            oid = piece["inlineObjectElement"]["inlineObjectId"]
            embedded = (
                objects.get(oid, {})
                .get("inlineObjectProperties", {})
                .get("embeddedObject", {})
            )
            size = embedded.get("size", {})
            out.append({
                "objectId": oid,
                "startIndex": piece.get("startIndex"),
                "endIndex": piece.get("endIndex"),
                "width": size.get("width", {}).get("magnitude"),
                "height": size.get("height", {}).get("magnitude"),
                "sourceUri": embedded.get("imageProperties", {}).get("sourceUri"),
                "contentUri": embedded.get("imageProperties", {}).get("contentUri"),
                "crop": embedded.get("imageProperties", {}).get("cropProperties"),
                "paragraphStart": element.get("startIndex"),
                "paragraphEnd": element.get("endIndex"),
            })
    return out


def paragraph_text(element: dict) -> str:
    """The paragraph as it reads with every suggestion accepted.

    A renumbering is a tracked suggestion, so the raw runs of a legend hold the
    old and the new number side by side ("Figure 43:"). Runs marked for
    deletion are therefore left out, and the figure is found by its new number.
    """
    if "paragraph" not in element:
        return ""
    return "".join(
        piece["textRun"]["content"]
        for piece in element["paragraph"].get("elements", [])
        if "textRun" in piece and not piece["textRun"].get("suggestedDeletionIds")
    )


def legend_figure(element: dict) -> str | None:
    """The figure id this paragraph is the legend of, or None."""
    text = paragraph_text(element)
    match = LEGEND.match(text)
    if match:
        return match.group(1) if int(match.group(1)) in FIGURES else None
    match = SUPP_LEGEND.match(text.strip())
    if match:
        return f"S{int(match.group(1))}" if int(match.group(1)) in SUPP_FIGURES else None
    return None


def unnumbered_legends(doc: dict) -> list[str]:
    """Supplementary legends in the Doc that this tool does not know about.

    The supplement has been renumbered three times. A tool that silently
    ignored a "Figure S27" would leave the new figure out of every run, so it
    is reported instead.
    """
    out = []
    for element in body(doc):
        match = SUPP_LEGEND.match(paragraph_text(element).strip())
        if match and int(match.group(1)) not in SUPP_FIGURES:
            out.append(f"S{int(match.group(1))}")
    return sorted(dict.fromkeys(out), key=lambda s: int(s[1:]))


def locate_figures(doc: dict) -> dict[str, dict]:
    """Map figure id -> its image, by the legend that sits beneath it.

    Keyed on document structure, never on a remembered objectId: the id changes
    whenever anybody replaces the image, so trusting it would
    make the tool quietly address the wrong picture.
    """
    content = body(doc)
    found: dict[str, dict] = {}
    by_id = {image["objectId"]: image for image in all_images(doc)}
    for i, element in enumerate(content):
        number = legend_figure(element)
        if number is None or i == 0:
            continue
        # The image sits in its own paragraph above the legend, but not always
        # immediately above it: Figure 6, for one, has a blank paragraph in
        # between. Walk up past empty paragraphs to the first one with content.
        images: list = []
        for j in range(i - 1, max(i - 5, -1), -1):
            above = content[j]
            images = [
                piece for piece in above.get("paragraph", {}).get("elements", [])
                if "inlineObjectElement" in piece
            ]
            if images or paragraph_text(above).strip():
                break
        if len(images) != 1 or paragraph_text(above).strip():
            continue  # not an image-only paragraph; leave it alone
        oid = images[0]["inlineObjectElement"]["inlineObjectId"]
        if number in found:
            sys.exit(
                f"Figure {number} has more than one image-above-legend in the "
                "document; refusing to guess which is the figure."
            )
        image = dict(by_id[oid])
        image["legend"] = paragraph_text(element).strip()[:90]
        found[number] = image
    return found


def snapshot_text(doc: dict) -> str:
    """Character-level body text, images as U+FFFC, for before/after comparison."""
    out: list[str] = []

    def walk(content: list) -> None:
        for element in content:
            if "paragraph" in element:
                for piece in element["paragraph"].get("elements", []):
                    if "textRun" in piece:
                        out.append(piece["textRun"]["content"])
                    elif "inlineObjectElement" in piece:
                        out.append("\ufffc")
                    elif "pageBreak" in piece:
                        out.append("\f")
                    elif "horizontalRule" in piece:
                        out.append("\u2015")
                    elif "footnoteReference" in piece:
                        out.append("\u2042")
                    else:
                        out.append("?")
            elif "table" in element:
                for row in element["table"]["tableRows"]:
                    for cell in row["tableCells"]:
                        walk(cell["content"])
            elif "tableOfContents" in element:
                walk(element["tableOfContents"]["content"])

    for tab in doc["tabs"]:
        walk(tab["documentTab"]["body"]["content"])
    return "".join(out)


# --------------------------------------------------------------------------
# Record


def read_record(supp: bool = False) -> dict:
    path = SUPP_RECORD if supp else RECORD
    if path.exists():
        return json.loads(path.read_text())
    return {
        "document": DOC_ID,
        "dropbox": SUPP_DROPBOX_DIR if supp else DROPBOX_DIR,
        "figures": {},
    }


def write_record(record: dict, supp: bool = False) -> None:
    path = SUPP_RECORD if supp else RECORD
    path.parent.mkdir(parents=True, exist_ok=True)
    if not supp:
        # Two spaces and a closing newline, which is how the file is committed.
        # It used to be written at indent=1 and with no final newline, so every
        # push rewrote all hundred lines and the real change - one hash, one
        # object id - was buried in a hundred-line diff (25 December 2026).
        path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
        return
    # Twenty-six figures in the main record's one-key-per-line form would be
    # five hundred lines, and nobody would ever read it. One line per figure,
    # in figure order, stays scannable and is still ordinary JSON.
    figures = record.get("figures", {})
    keys = sorted(figures, key=fig_order)
    lines = [
        "{",
        f' "document": {json.dumps(record["document"])},',
        f' "dropbox": {json.dumps(record["dropbox"])},',
        ' "figures": {',
    ]
    for i, key in enumerate(keys):
        entry = json.dumps(figures[key], sort_keys=True, separators=(", ", ": "))
        lines.append(f"  {json.dumps(key)}: {entry}" + ("," if i < len(keys) - 1 else ""))
    lines += [" }", "}"]
    path.write_text("\n".join(lines) + "\n")


# --------------------------------------------------------------------------
# Staleness


def assess(fig: str, image: dict | None, png: Path, record: dict) -> dict:
    """Decide whether the Doc's figure matches the current Dropbox PNG."""
    width, height = png_size(png)
    digest = sha256(png)
    kept = record["figures"].get(fig, {})
    result = {
        "figure": fig,
        "png_px": [width, height],
        "png_sha256": digest,
        "png_ratio": width / height,
    }
    if image is None:
        result["state"] = "NOT FOUND"
        result["geometry_ok"] = False
        result["detail"] = (
            "no image-only paragraph directly above the "
            + ("'Figure SN' legend line" if is_supp(fig) else "'Figure N:' legend")
        )
        return result

    result["objectId"] = image["objectId"]
    result["doc_frame"] = [round(image["width"], 4), round(image["height"], 4)]
    frame_ratio = image["width"] / image["height"]
    result["doc_ratio"] = frame_ratio
    result["correct_height_pt"] = round(image["width"] * height / width, 4)
    result["ratio_diff_pct"] = (result["png_ratio"] - frame_ratio) / frame_ratio * 100
    result["geometry_ok"] = abs(result["ratio_diff_pct"]) <= RATIO_TOLERANCE * 100

    pushed_sha = kept.get("png_sha256")
    pushed_oid = kept.get("objectId")
    # An image carries the file it was inserted from. If that names a different
    # figure's PNG, the Doc is showing the wrong picture however well the frame
    # fits -- found on 25 Dec 2026, where the image under "Figure S19" had been
    # inserted from FigureS20.png.
    stamped = STAMPED.search(image.get("sourceUri") or "")
    wrong_source = stamped and stamped.group(1) != png_name(fig)
    if wrong_source:
        result["state"] = "UNKNOWN"
        result["detail"] = (
            f"the Doc's image was inserted from {stamped.group(1)}, not "
            f"{png_name(fig)}: either the Doc shows the wrong artwork, or only "
            f"the link it was pushed from was wrong. `plan` re-pushes "
            f"{png_name(fig)} and settles it"
        )
    elif not kept:
        result["state"] = "UNKNOWN"
        result["detail"] = (
            "never pushed by this tool, so what the Doc holds is unrecorded; "
            "run `plan` to push the current PNG and establish the baseline"
        )
    elif pushed_oid != image["objectId"]:
        result["state"] = "UNKNOWN"
        result["detail"] = (
            f"the Doc's image is {image['objectId']}, not the {pushed_oid} this "
            "tool last pushed: somebody replaced it by hand since"
        )
    elif pushed_sha != digest:
        result["state"] = "STALE"
        result["detail"] = (
            "the Dropbox PNG has changed since this tool last pushed it "
            f"({pushed_sha[:12]} -> {digest[:12]})"
        )
    else:
        result["state"] = "CURRENT"
        result["detail"] = "the Doc holds exactly the bytes now in Dropbox"

    if not result["geometry_ok"]:
        # Proportions are decisive on their own: a frame whose ratio does not
        # match the artwork cannot be showing that artwork undistorted.
        if result["state"] == "CURRENT":
            result["state"] = "STALE"
        result["detail"] += (
            f"; the Doc frame is {result['ratio_diff_pct']:+.2f}% off the PNG's "
            f"proportions, so the picture is cropped or squeezed -- correct "
            f"height is {result['correct_height_pt']} pt at width "
            f"{result['doc_frame'][0]} pt"
        )
    return result


# --------------------------------------------------------------------------
# Commands


ALL_MAIN = [str(n) for n in FIGURES]
ALL_SUPP = [f"S{n}" for n in SUPP_FIGURES]
FIGURE_WORDS = {
    None: ALL_MAIN,          # the old default: the six main figures
    "all": ALL_MAIN,         # unchanged, deliberately -- scripts and habits rely on it
    "allmain": ALL_MAIN,
    "allsupp": ALL_SUPP,
    "everything": ALL_MAIN + ALL_SUPP,
}
FIGURE_TOKEN = re.compile(r"^(S?)(\d+)$", re.I)


def one_figure(token: str) -> str:
    match = FIGURE_TOKEN.match(token.strip())
    if not match:
        sys.exit(
            f"--figure: cannot read {token!r}. Use 3, S14, a list (3,S14), a "
            "range (S4-S9), or one of " + ", ".join(w for w in FIGURE_WORDS if w)
        )
    supp, number = match.group(1).upper() == "S", int(match.group(2))
    if supp and number not in SUPP_FIGURES:
        sys.exit(f"--figure: there is no Figure S{number} (S1-S{max(SUPP_FIGURES)})")
    if not supp and number not in FIGURES:
        sys.exit(f"--figure must be one of {FIGURES} or 'all'")
    return f"S{number}" if supp else str(number)


def chosen(args) -> list[str]:
    """Figure ids to act on, in document order, from --figure.

    ``all`` still means exactly the six main figures: changing that would
    silently widen every command anybody has already typed. The supplement has
    its own word.
    """
    if args.figure in FIGURE_WORDS:
        return list(FIGURE_WORDS[args.figure])
    wanted: list[str] = []
    for piece in str(args.figure).split(","):
        piece = piece.strip()
        if not piece:
            continue
        if "-" in piece.strip("-"):
            start, _, stop = piece.partition("-")
            first, last = one_figure(start), one_figure(stop)
            if is_supp(first) != is_supp(last):
                sys.exit(f"--figure: {piece!r} crosses from main to supplementary")
            lo, hi = fig_order(first)[1], fig_order(last)[1]
            if lo > hi:
                sys.exit(f"--figure: {piece!r} counts backwards")
            prefix = "S" if is_supp(first) else ""
            wanted += [f"{prefix}{n}" for n in range(lo, hi + 1)]
        else:
            wanted.append(one_figure(piece))
    if not wanted:
        sys.exit("--figure: nothing selected")
    return sorted(dict.fromkeys(wanted), key=fig_order)


def suggest_word(figures: list[str]) -> str:
    """The shortest --figure value that names exactly these figures."""
    if len(figures) == 1:
        return figures[0]
    for word, members in FIGURE_WORDS.items():
        if word and sorted(figures, key=fig_order) == members:
            return word
    return ",".join(figures)


def cmd_check(args) -> int:
    figures = chosen(args)
    records = {supp: read_record(supp) for supp in {is_supp(f) for f in figures}}
    doc = load_doc(Path(args.doc)) if args.doc else None
    located = locate_figures(doc) if doc else {}
    if doc:
        main = sum(1 for key in located if not is_supp(key))
        print(f"Doc revision {doc['revisionId'][:28]}...  "
              f"{len(all_images(doc))} inline images, "
              f"{main} main figures and {len(located) - main} supplementary "
              "located by legend")
        unexpected = unnumbered_legends(doc)
        if unexpected:
            print(f"  NOTE: legends outside S1-S{max(SUPP_FIGURES)} in the Doc: "
                  f"{', '.join(unexpected)}. Renumbering may be half done.")
    else:
        print("No --doc given: answering from the record and Dropbox only. "
              "The Doc itself was NOT consulted.")
    print()
    needs, mismatched = [], []
    cache = Path(args.cache)
    prefetch(figures, cache)
    # Pad the id to the widest in this run, so "S1" and "S19" line up. With the
    # six main figures the width is 1 and the layout is the one it always was.
    pad = max(len(fig) for fig in figures)
    for fig in figures:
        record = records[is_supp(fig)]
        label = f"Figure {fig:<{pad}}"
        png = dropbox_png(fig, cache)
        result = assess(fig, located.get(fig) if doc else None, png, record)
        if not doc:
            kept = record["figures"].get(fig, {})
            if not kept:
                print(f"{label}  UNKNOWN    never pushed by this tool")
            elif kept.get("png_sha256") == result["png_sha256"]:
                print(f"{label}  UNCHANGED  the Dropbox PNG is the one last pushed "
                      f"({result['png_sha256'][:12]}); the Doc was not consulted")
            else:
                print(f"{label}  CHANGED    the Dropbox PNG differs from the one last "
                      f"pushed ({kept['png_sha256'][:12]} -> {result['png_sha256'][:12]})")
                needs.append(fig)
            continue
        print(f"{label}  {result['state']:<10} {result['detail']}")
        if result["state"] in ("STALE", "UNKNOWN"):
            needs.append(fig)
        if not result["geometry_ok"] and result["state"] != "NOT FOUND":
            mismatched.append(fig)
    print()
    if not doc:
        if needs:
            print(f"The PNG changed for {', '.join('Figure %s' % f for f in needs)}. "
                  "Re-run with --doc <read_doc output> to confirm against the "
                  "document, then `plan`.")
        else:
            print("Re-run with --doc <read_doc output> to confirm against the document.")
        return 0
    if mismatched:
        which = (", ".join(mismatched) if len(mismatched) > 8
                 else ", ".join("Figure %s" % f for f in mismatched))
        print(f"Aspect-ratio mismatch on {which}: "
              "a plain swap would CROP these. `plan` refuses them unless you "
              "pass --resize, which re-inserts at the correct height instead.")
    if needs:
        if len(needs) > 8:  # 19 "Figure Sn"s is a wall, not a list
            print(f"Needs a refresh ({len(needs)} of {len(figures)}): {', '.join(needs)}")
        else:
            print(f"Needs a refresh: {', '.join('Figure %s' % f for f in needs)}")
        print(f"  python3 {Path(__file__).relative_to(ROOT)} plan "
              f"--figure {suggest_word(needs)} --doc {args.doc}")
    elif figures == ALL_MAIN:
        print("Every main figure in the Doc matches the PNG now in Dropbox.")
    else:
        print(f"Every figure checked ({len(figures)}) matches the PNG now in Dropbox.")
    return 0


def cmd_plan(args) -> int:
    figures = chosen(args)
    records = {supp: read_record(supp) for supp in {is_supp(f) for f in figures}}
    doc = load_doc(Path(args.doc))
    located = locate_figures(doc)
    cache = Path(args.cache)
    requests: list[dict] = []
    notes: list[dict] = []
    refused: list[str] = []
    prefetch(figures, cache)

    for fig in figures:
        image = located.get(fig)
        png = dropbox_png(fig, cache)
        result = assess(fig, image, png, records[is_supp(fig)])
        if image is None:
            print(f"Figure {fig}: REFUSED -- {result['detail']}")
            refused.append(fig)
            continue
        if result["state"] == "CURRENT" and not args.force:
            print(f"Figure {fig}: already current, skipping "
                  f"({result['objectId']}, {result['doc_frame'][1]} pt)")
            continue

        if result["geometry_ok"]:
            link = share_link(fig)
            requests.append({"replaceImage": {
                "imageObjectId": image["objectId"],
                "uri": link,
                "imageReplaceMethod": "CENTER_CROP",
            }})
            how = "replaceImage (keeps the frame and its place in the document)"
            height = round(image["height"], 4)
            method = "replaceImage"
        elif not args.resize:
            print(
                f"Figure {fig}: REFUSED -- aspect-ratio mismatch.\n"
                f"            Doc frame {result['doc_frame'][0]} x "
                f"{result['doc_frame'][1]} pt, ratio {result['doc_ratio']:.5f}\n"
                f"            PNG {result['png_px'][0]} x {result['png_px'][1]} px,  "
                f"ratio {result['png_ratio']:.5f} "
                f"({result['ratio_diff_pct']:+.2f}%)\n"
                f"            Correct frame: {result['doc_frame'][0]} x "
                f"{result['correct_height_pt']} pt.\n"
                f"            replaceImage can only CENTER_CROP, so swapping "
                f"here would cut the artwork's edges off.\n"
                f"            Pass --resize to delete and re-insert at the "
                f"correct height instead (no crop)."
            )
            refused.append(fig)
            continue
        else:
            # Several resizes can share one payload because an inline image is
            # exactly one character: the delete and the insert cancel out, so
            # every later figure's index is still true when its turn comes.
            # Refuse rather than guess if that ever stops holding.
            span = image["endIndex"] - image["startIndex"]
            if span != 1:
                print(f"Figure {fig}: REFUSED -- its image spans {span} characters, "
                      "not 1; a batched resize would move the indices of every "
                      "figure after it. Plan this one on its own.")
                refused.append(fig)
                continue
            link = share_link(fig)
            requests.append({"deleteContentRange": {"range": {
                "startIndex": image["startIndex"], "endIndex": image["endIndex"]}}})
            requests.append({"insertInlineImage": {
                "location": {"index": image["startIndex"]},
                "uri": link,
                "objectSize": {
                    "width": {"magnitude": image["width"], "unit": "PT"},
                    "height": {"magnitude": result["correct_height_pt"], "unit": "PT"},
                },
            }})
            how = (f"--resize: delete + insert at {result['correct_height_pt']} pt "
                   f"(frame was {result['doc_frame'][1]} pt, wrong shape for this PNG)")
            height = result["correct_height_pt"]
            method = "delete+insert"

        print(f"Figure {fig}: {result['state']} -> {how}")
        print(f"            {link}")
        notes.append({
            "figure": fig, "objectId_before": image["objectId"], "url": link,
            "png_sha256": result["png_sha256"], "png_px": result["png_px"],
            "width_pt": round(image["width"], 4), "height_pt": height,
            "method": method,
        })

    if not requests:
        print("\nNothing to do." if not refused else
              f"\nNothing planned; refused: {refused}")
        return 1 if refused else 0

    payload = {
        "documentId": DOC_ID,
        "requests": requests,
        "writeControl": {"requiredRevisionId": doc["revisionId"], "writeMode": "EDIT"},
    }
    out = Path(args.out)
    out.write_text(json.dumps(payload, indent=1) + "\n")
    out.with_suffix(".notes.json").write_text(json.dumps(notes, indent=1) + "\n")
    print(f"\nWrote {out}")
    print("Send its documentId / requests / writeControl with the Google Docs "
          "connector's update_doc, then run `verify`.")
    print("requiredRevisionId makes a concurrent edit fail the call rather than "
          "race it. If it is rejected, re-read the Doc and run `plan` again.")
    if refused:
        print(f"Still refused, and not in this plan: {refused}")
    return 0


def cmd_verify(args) -> int:
    before = load_doc(Path(args.before))
    after = load_doc(Path(args.after))

    text_before, text_after = snapshot_text(before), snapshot_text(after)
    print(f"body text: {len(text_before)} -> {len(text_after)} characters")
    if text_before == text_after:
        print("  identical, character for character   OK")
        text_ok = True
    else:
        text_ok = False
        i = 0
        while i < min(len(text_before), len(text_after)) and text_before[i] == text_after[i]:
            i += 1
        print(f"  CHANGED, first difference at character {i}")
        print(f"    before: {text_before[i:i + 160]!r}")
        print(f"    after : {text_after[i:i + 160]!r}")
        print("  (another editor may have been working at the same time; check "
              "that the difference is nowhere near a figure)")

    located_before = locate_figures(before)
    located_after = locate_figures(after)
    ids_before = {image["objectId"] for image in all_images(before)}
    ids_after = {image["objectId"] for image in all_images(after)}
    print(f"\ninline images: {len(ids_before)} -> {len(ids_after)}")
    print(f"  removed: {sorted(ids_before - ids_after)}")
    print(f"  added  : {sorted(ids_after - ids_before)}")
    untouched = sorted(ids_before & ids_after)
    print(f"  untouched: {len(untouched)} of {len(ids_before)}")

    figures = chosen(args)
    records = {supp: read_record(supp) for supp in {is_supp(f) for f in figures}}
    touched: set[bool] = set()
    cache = Path(args.cache)
    ok = True
    print()
    for fig in figures:
        record = records[is_supp(fig)]
        was, now = located_before.get(fig), located_after.get(fig)
        if now is None:
            print(f"Figure {fig}: FAILED -- no longer locatable beneath its legend")
            ok = False
            continue
        # replaceImage KEEPS the objectId, so the id alone cannot tell whether
        # the picture changed. Google re-hosts every new image under a fresh
        # contentUri, and a push also stamps sourceUri, so compare all three.
        def fingerprint(image: dict) -> tuple:
            return (image["objectId"], image.get("sourceUri"), image.get("contentUri"))

        if was and fingerprint(was) == fingerprint(now):
            # Untouched by this write: no need to go to Dropbox for it at all.
            print(f"Figure {fig}: unchanged ({now['objectId']})")
            continue
        png = dropbox_png(fig, cache)
        width, height = png_size(png)
        digest = sha256(png)
        want = round(now["width"] * height / width, 2)
        got = round(now["height"], 2)
        # Judge by the same relative rule `plan` uses, so the two never
        # disagree about the same figure. An absolute point threshold would
        # be stricter on a tall figure than a short one for no good reason.
        off_pct = (want - got) / got * 100
        shape_ok = abs(off_pct) <= RATIO_TOLERANCE * 100
        ok = ok and shape_ok
        if was and was["objectId"] == now["objectId"]:
            print(f"Figure {fig}: replaced in place, {now['objectId']} "
                  "(replaceImage keeps the id)")
        else:
            print(f"Figure {fig}: {was['objectId'] if was else '?'} -> {now['objectId']}")
        print(f"            frame {round(now['width'], 4)} x {got} pt; this PNG "
              f"wants {want} pt ({off_pct:+.3f}%)  "
              f"{'OK' if shape_ok else 'WRONG SHAPE'}")
        crop = now.get("crop") or {}
        worst = max((abs(v) for v in crop.values()), default=0.0)
        print(f"            crop {crop if crop else '{}'}"
              + (f"  -> at most {worst * 100:.3f}% a side" if crop else
                 "   (empty means nothing was cut off)"))
        print(f"            sourceUri {now['sourceUri']}")
        if args.commit_record:
            touched.add(is_supp(fig))
            record["figures"][fig] = {
                "objectId": now["objectId"],
                "width_pt": round(now["width"], 4),
                "height_pt": got,
                "png": png_name(fig),
                "png_px": [width, height],
                "png_sha256": digest,
                "source": _MAIN_SOURCE or "(top level)",
                "url": now["sourceUri"],
                "pushed_revision": after["revisionId"],
                "pushed_at": _dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                "legend": now.get("legend", ""),
            }
    if args.commit_record:
        for supp in sorted(touched):
            write_record(records[supp], supp)
            print(f"\nRecorded in {(SUPP_RECORD if supp else RECORD).relative_to(ROOT)}")
        if not touched:
            print("\nNothing changed, so no record was written.")
    print("\nVERIFIED" if ok and text_ok else "\nCHECK THE WARNINGS ABOVE")
    return 0 if (ok and text_ok) else 1


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    sub = parser.add_subparsers(dest="command", required=True)
    cache_default = str(Path.home() / ".cache" / "fcgl_main_png")
    figure_help = ("3, S14, a list (3,S14), a range (S4-S9), or one of "
                   "all (the six main figures), allsupp (S1-S20), everything")

    p = sub.add_parser("check", help="report which Doc figures are stale; writes nothing")
    p.add_argument("--doc", help="read_doc JSON, SUGGESTIONS_INLINE")
    p.add_argument("--figure", default="all", help=figure_help)
    p.add_argument("--cache", default=cache_default)
    p.add_argument("--main-source", default="script_png", choices=MAIN_SOURCES, help="which copy of the main PNGs to read: script_png (the default, rendered from the repository's assembled Figure<N>.pdf), graveyard/illustrator_png (the last hand exports from the .ai) or the top level of the Figures folder, which no longer holds any figure. Ignored for supplementary figures.")
    p.set_defaults(func=cmd_check)

    p = sub.add_parser("plan", help="build the update_doc requests for a refresh")
    p.add_argument("--doc", required=True, help="read_doc JSON, SUGGESTIONS_INLINE")
    p.add_argument("--figure", default="all", help=figure_help)
    p.add_argument("--out", default="refresh_requests.json")
    p.add_argument("--cache", default=cache_default)
    p.add_argument("--force", action="store_true",
                   help="include figures that already look current")
    p.add_argument("--main-source", default="script_png", choices=MAIN_SOURCES, help="which copy of the main PNGs to read: script_png (the default, rendered from the repository's assembled Figure<N>.pdf), graveyard/illustrator_png (the last hand exports from the .ai) or the top level of the Figures folder, which no longer holds any figure. Ignored for supplementary figures.")
    p.add_argument("--resize", action="store_true",
                   help="on an aspect-ratio mismatch, delete and re-insert at "
                        "the correct height instead of refusing (never crops)")
    p.set_defaults(func=cmd_plan)

    p = sub.add_parser("verify", help="confirm the write changed the image and nothing else")
    p.add_argument("--before", required=True)
    p.add_argument("--after", required=True)
    p.add_argument("--figure", default="all", help=figure_help)
    p.add_argument("--cache", default=cache_default)
    p.add_argument("--main-source", default="script_png", choices=MAIN_SOURCES, help="which copy of the main PNGs to read: script_png (the default, rendered from the repository's assembled Figure<N>.pdf), graveyard/illustrator_png (the last hand exports from the .ai) or the top level of the Figures folder, which no longer holds any figure. Ignored for supplementary figures.")
    p.add_argument("--commit-record", action="store_true",
                   help="store what was pushed, so `check` can be exact next time")
    p.set_defaults(func=cmd_verify)

    args = parser.parse_args()
    global _MAIN_SOURCE
    _MAIN_SOURCE = getattr(args, "main_source", "script_png")
    # One flat cache keyed by file name, so the three sources would overwrite
    # each other's FCGL_Fig1.png and a run would silently push the wrong bytes.
    # A source given without an explicit --cache gets its own directory.
    if args.cache == cache_default:
        args.cache = f"{cache_default}_{_MAIN_SOURCE}"
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
