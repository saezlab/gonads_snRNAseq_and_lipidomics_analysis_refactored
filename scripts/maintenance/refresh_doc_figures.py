#!/usr/bin/env python3
"""Refresh the six main figure images in the manuscript Google Doc from Dropbox.

James keeps ``FCGL_Fig1.png`` ... ``FCGL_Fig6.png`` current in the Dropbox
``.../resubmission/Figures`` folder, exported from the matching ``.ai`` file.
This tool pushes those PNGs into the manuscript Google Doc so he does not have
to paste them by hand.

WHAT THIS SCRIPT CAN AND CANNOT DO
----------------------------------
There are no Google credentials on this machine. The only route to the Doc is
the Google Docs MCP connector, which only a Claude session can call. So this
script does every part that can be done locally -- reading Dropbox through
rclone, minting share links, deciding what is stale, computing the correct
image geometry, building the exact API requests, and verifying the result --
and the Claude session makes the two connector calls. Each step is a separate
subcommand so that nothing is done on trust.

TYPICAL SESSION (James: "I dropped a new Figure 3 png in that folder")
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
figure with its edges cut off. Because James has granted direct edits for
figure images, there is no tracked suggestion for him to catch that in.

Therefore: when the proportions do not match, this tool REFUSES to swap. It
prints both ratios and the height the frame should have, and stops.

Do not "fix" that refusal by forcing the write. The supported way through is
``plan --resize``, which does not crop: it removes the old image and inserts
the new one at the corrected height, in the same paragraph at the same index,
so the picture keeps its proportions. That path touches document indices, so
it is guarded by the revision id and must be verified afterwards.

SCOPE -- read this before widening anything
-------------------------------------------
James authorised direct (non-suggestion) edits for *figure images only*
(24 Dec 2026: "im happy for main and supp figure pngs to be exceptions to the
no-direct-editing rule"). Legends, captions, prose and citations remain tracked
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

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "docs" / "doc_main_figure_images.json"

# Below this relative difference the frame already matches the artwork and
# replaceImage crops nothing. Above it, see THE ASPECT-RATIO RULE above.
RATIO_TOLERANCE = 0.003

LEGEND = re.compile(r"^\s*Figure\s*(\d+)\s*:")


# --------------------------------------------------------------------------
# Dropbox


def rclone() -> str:
    for candidate in (Path.home() / ".local/bin/rclone", "rclone"):
        found = shutil.which(str(candidate))
        if found:
            return found
    sys.exit("rclone not found; expected ~/.local/bin/rclone")


def dropbox_png(n: int, cache: Path, tries: int = 3) -> Path:
    """Copy FCGL_Fig<n>.png out of Dropbox into cache and return the local path.

    Dropbox rate-limits a burst of calls and rclone then exits non-zero, so a
    failure here is usually transient. Retry a little, then say plainly what
    went wrong rather than dying in a traceback halfway through a run.
    """
    cache.mkdir(parents=True, exist_ok=True)
    name = PNG_NAME.format(n=n)
    last = ""
    for attempt in range(tries):
        if attempt:
            time.sleep(2 * attempt)
        done = subprocess.run(
            [rclone(), "copy", f"{DROPBOX_DIR}/{name}", str(cache)],
            capture_output=True, text=True, timeout=900,
        )
        if done.returncode == 0 and (cache / name).exists():
            return cache / name
        last = (done.stderr or done.stdout or "").strip().splitlines()[-1:] or [""]
        last = last[0]
    sys.exit(
        f"could not fetch {name} from Dropbox after {tries} tries: {last}\n"
        f"  (if this persists, check the file really is at {DROPBOX_DIR}/)"
    )


def share_link(n: int) -> str:
    """Mint (or re-fetch) the Dropbox share link, in the form Google accepts.

    Always re-minted rather than read from the record: Dropbox issues a NEW
    rlkey if a file is deleted and re-uploaded instead of overwritten, which
    would silently invalidate a stored link. Minting is idempotent for a file
    that is merely overwritten, so this costs nothing and removes the trap.
    """
    name = PNG_NAME.format(n=n)
    out = subprocess.run(
        [rclone(), "link", f"{DROPBOX_DIR}/{name}"],
        check=True, capture_output=True, text=True, timeout=300,
    ).stdout.strip().splitlines()[-1].strip()
    # Google's insertInlineImage rejects "&dl=0"; it accepts "&raw=1".
    return re.sub(r"[?&]dl=0$", "", out) + "&raw=1"


def png_size(path: Path) -> tuple[int, int]:
    head = path.open("rb").read(24)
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
    if "paragraph" not in element:
        return ""
    return "".join(
        piece["textRun"]["content"]
        for piece in element["paragraph"].get("elements", [])
        if "textRun" in piece
    )


def locate_main_figures(doc: dict) -> dict[int, dict]:
    """Map figure number -> its image, by the legend that sits beneath it.

    Keyed on document structure, never on a remembered objectId: the id changes
    whenever anybody replaces the image, James included, so trusting it would
    make the tool quietly address the wrong picture.
    """
    content = body(doc)
    found: dict[int, dict] = {}
    by_id = {image["objectId"]: image for image in all_images(doc)}
    for i, element in enumerate(content):
        match = LEGEND.match(paragraph_text(element))
        if not match:
            continue
        number = int(match.group(1))
        if number not in FIGURES or i == 0:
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


def read_record() -> dict:
    if RECORD.exists():
        return json.loads(RECORD.read_text())
    return {"document": DOC_ID, "dropbox": DROPBOX_DIR, "figures": {}}


def write_record(record: dict) -> None:
    RECORD.parent.mkdir(parents=True, exist_ok=True)
    RECORD.write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")


# --------------------------------------------------------------------------
# Staleness


def assess(n: int, image: dict | None, png: Path, record: dict) -> dict:
    """Decide whether the Doc's figure n matches the current Dropbox PNG."""
    width, height = png_size(png)
    digest = sha256(png)
    kept = record["figures"].get(str(n), {})
    result = {
        "figure": n,
        "png_px": [width, height],
        "png_sha256": digest,
        "png_ratio": width / height,
    }
    if image is None:
        result["state"] = "NOT FOUND"
        result["geometry_ok"] = False
        result["detail"] = "no image-only paragraph directly above the 'Figure N:' legend"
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
    if not kept:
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


def chosen(args) -> list[int]:
    if args.figure in (None, "all"):
        return list(FIGURES)
    n = int(args.figure)
    if n not in FIGURES:
        sys.exit(f"--figure must be one of {FIGURES} or 'all'")
    return [n]


def cmd_check(args) -> int:
    record = read_record()
    doc = load_doc(Path(args.doc)) if args.doc else None
    located = locate_main_figures(doc) if doc else {}
    if doc:
        print(f"Doc revision {doc['revisionId'][:28]}...  "
              f"{len(all_images(doc))} inline images, "
              f"{len(located)} main figures located by legend")
    else:
        print("No --doc given: answering from the record and Dropbox only. "
              "The Doc itself was NOT consulted.")
    print()
    needs, mismatched = [], []
    cache = Path(args.cache)
    for n in chosen(args):
        png = dropbox_png(n, cache)
        result = assess(n, located.get(n) if doc else None, png, record)
        if not doc:
            kept = record["figures"].get(str(n), {})
            if not kept:
                print(f"Figure {n}  UNKNOWN    never pushed by this tool")
            elif kept.get("png_sha256") == result["png_sha256"]:
                print(f"Figure {n}  UNCHANGED  the Dropbox PNG is the one last pushed "
                      f"({result['png_sha256'][:12]}); the Doc was not consulted")
            else:
                print(f"Figure {n}  CHANGED    the Dropbox PNG differs from the one last "
                      f"pushed ({kept['png_sha256'][:12]} -> {result['png_sha256'][:12]})")
                needs.append(n)
            continue
        print(f"Figure {n}  {result['state']:<10} {result['detail']}")
        if result["state"] in ("STALE", "UNKNOWN"):
            needs.append(n)
        if not result["geometry_ok"] and result["state"] != "NOT FOUND":
            mismatched.append(n)
    print()
    if not doc:
        if needs:
            print(f"The PNG changed for {', '.join('Figure %d' % n for n in needs)}. "
                  "Re-run with --doc <read_doc output> to confirm against the "
                  "document, then `plan`.")
        else:
            print("Re-run with --doc <read_doc output> to confirm against the document.")
        return 0
    if mismatched:
        print(f"Aspect-ratio mismatch on {', '.join('Figure %d' % n for n in mismatched)}: "
              "a plain swap would CROP these. `plan` refuses them unless you "
              "pass --resize, which re-inserts at the correct height instead.")
    if needs:
        which = str(needs[0]) if len(needs) == 1 else "all"
        print(f"Needs a refresh: {', '.join('Figure %d' % n for n in needs)}")
        print(f"  python3 {Path(__file__).relative_to(ROOT)} plan "
              f"--figure {which} --doc {args.doc}")
    else:
        print("Every main figure in the Doc matches the PNG now in Dropbox.")
    return 0


def cmd_plan(args) -> int:
    record = read_record()
    doc = load_doc(Path(args.doc))
    located = locate_main_figures(doc)
    cache = Path(args.cache)
    requests: list[dict] = []
    notes: list[dict] = []
    refused: list[int] = []

    for n in chosen(args):
        image = located.get(n)
        png = dropbox_png(n, cache)
        result = assess(n, image, png, record)
        if image is None:
            print(f"Figure {n}: REFUSED -- {result['detail']}")
            refused.append(n)
            continue
        if result["state"] == "CURRENT" and not args.force:
            print(f"Figure {n}: already current, skipping "
                  f"({result['objectId']}, {result['doc_frame'][1]} pt)")
            continue

        if result["geometry_ok"]:
            link = share_link(n)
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
                f"Figure {n}: REFUSED -- aspect-ratio mismatch.\n"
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
            refused.append(n)
            continue
        else:
            link = share_link(n)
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

        print(f"Figure {n}: {result['state']} -> {how}")
        print(f"            {link}")
        notes.append({
            "figure": n, "objectId_before": image["objectId"], "url": link,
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

    located_before = locate_main_figures(before)
    located_after = locate_main_figures(after)
    ids_before = {image["objectId"] for image in all_images(before)}
    ids_after = {image["objectId"] for image in all_images(after)}
    print(f"\ninline images: {len(ids_before)} -> {len(ids_after)}")
    print(f"  removed: {sorted(ids_before - ids_after)}")
    print(f"  added  : {sorted(ids_after - ids_before)}")
    untouched = sorted(ids_before & ids_after)
    print(f"  untouched: {len(untouched)} of {len(ids_before)}")

    record = read_record()
    cache = Path(args.cache)
    ok = True
    print()
    for n in chosen(args):
        was, now = located_before.get(n), located_after.get(n)
        if now is None:
            print(f"Figure {n}: FAILED -- no longer locatable beneath its legend")
            ok = False
            continue
        # replaceImage KEEPS the objectId, so the id alone cannot tell whether
        # the picture changed. Google re-hosts every new image under a fresh
        # contentUri, and a push also stamps sourceUri, so compare all three.
        def fingerprint(image: dict) -> tuple:
            return (image["objectId"], image.get("sourceUri"), image.get("contentUri"))

        if was and fingerprint(was) == fingerprint(now):
            # Untouched by this write: no need to go to Dropbox for it at all.
            print(f"Figure {n}: unchanged ({now['objectId']})")
            continue
        png = dropbox_png(n, cache)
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
            print(f"Figure {n}: replaced in place, {now['objectId']} "
                  "(replaceImage keeps the id)")
        else:
            print(f"Figure {n}: {was['objectId'] if was else '?'} -> {now['objectId']}")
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
            record["figures"][str(n)] = {
                "objectId": now["objectId"],
                "width_pt": round(now["width"], 4),
                "height_pt": got,
                "png": PNG_NAME.format(n=n),
                "png_px": [width, height],
                "png_sha256": digest,
                "url": now["sourceUri"],
                "pushed_revision": after["revisionId"],
                "pushed_at": _dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                "legend": now.get("legend", ""),
            }
    if args.commit_record:
        write_record(record)
        print(f"\nRecorded in {RECORD.relative_to(ROOT)}")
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

    p = sub.add_parser("check", help="report which Doc figures are stale; writes nothing")
    p.add_argument("--doc", help="read_doc JSON, SUGGESTIONS_INLINE")
    p.add_argument("--figure", default="all")
    p.add_argument("--cache", default=cache_default)
    p.set_defaults(func=cmd_check)

    p = sub.add_parser("plan", help="build the update_doc requests for a refresh")
    p.add_argument("--doc", required=True, help="read_doc JSON, SUGGESTIONS_INLINE")
    p.add_argument("--figure", default="all")
    p.add_argument("--out", default="refresh_requests.json")
    p.add_argument("--cache", default=cache_default)
    p.add_argument("--force", action="store_true",
                   help="include figures that already look current")
    p.add_argument("--resize", action="store_true",
                   help="on an aspect-ratio mismatch, delete and re-insert at "
                        "the correct height instead of refusing (never crops)")
    p.set_defaults(func=cmd_plan)

    p = sub.add_parser("verify", help="confirm the write changed the image and nothing else")
    p.add_argument("--before", required=True)
    p.add_argument("--after", required=True)
    p.add_argument("--figure", default="all")
    p.add_argument("--cache", default=cache_default)
    p.add_argument("--commit-record", action="store_true",
                   help="store what was pushed, so `check` can be exact next time")
    p.set_defaults(func=cmd_verify)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
