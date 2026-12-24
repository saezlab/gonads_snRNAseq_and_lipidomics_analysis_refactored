# Refreshing the main figures in the manuscript Google Doc

`refresh_doc_figures.py` pushes the six main-figure PNGs from Dropbox into the
manuscript Google Doc, so James does not have to paste them by hand.

It exists to serve one sentence: *"I dropped a revised figure png into that
folder — push it to the Doc."*

---

## Where everything lives

| What | Where |
| --- | --- |
| Manuscript Doc | `10LRdD_AYZuzE88dNd87RdQFUhnewAr-kBXCQAYw_1Cs` |
| PNGs | `dropbox:…/fcgl_firstsubmission/resubmission/Figures/FCGL_Fig<N>.png` |
| Illustrator originals | `FCGL_Fig<N>.ai`, same folder, **read-only — never write** |
| Record of what was pushed | `docs/doc_main_figure_images.json` |
| Dropbox access | `~/.local/bin/rclone` — the only route |

The PNGs sit at the **top level** of the `Figures` folder, beside the `.ai`
files, each exported within seconds of its `.ai` being saved. There is no
`main_png/` subfolder and none should be created. The `panels/` subfolder
belongs to the Stop hook; do not write there.

## Running it

The script cannot reach Google itself — there are no credentials on this
machine, and the Docs MCP connector is callable only from a Claude session. So
the script does everything local and hands the session two connector calls.

```sh
# 1. Claude: read_doc(documentId=…, suggestionsViewMode="SUGGESTIONS_INLINE")
#    The harness saves the full JSON to a file; call it BEFORE.json.
python3 scripts/maintenance/refresh_doc_figures.py check --doc BEFORE.json

# 2. Build the requests, then send them with update_doc(writeMode="EDIT")
python3 scripts/maintenance/refresh_doc_figures.py plan --figure 3 --doc BEFORE.json

# 3. Claude: read_doc again into AFTER.json
python3 scripts/maintenance/refresh_doc_figures.py verify \
    --before BEFORE.json --after AFTER.json --figure 3 --commit-record
```

`--figure all` works wherever `--figure N` does. `check` writes nothing, ever.
Re-running is safe: a figure already holding the current bytes is skipped.

`check` without `--doc` answers from the record alone and says so plainly
rather than pretending to have looked.

---

## The aspect-ratio rule — do not work around this

Google's `replaceImage` keeps the frame the old image occupied and offers only
`CENTER_CROP`. **It cannot rescale.** If the new PNG is a different shape from
the frame, the swap silently crops the artwork — no error, no warning, just a
figure with its edges cut off.

### Worked example: Figure 1, 24 Dec 2026

The Doc frame was 451.28 × 579 pt. The re-exported `FCGL_Fig1.png` is
2475 × 3138 px and wants 572.16 pt at that width — **1.19% out**.

A plain `replaceImage` would have centre-cropped about **14.6 px off each
side**. Measuring the PNG's ink bounding box showed a **1-pixel white margin on
one side and none at all on the other**, so every one of those 14.6 px would
have come out of real ink. Delete-and-reinsert at the corrected 572.16 pt was
used instead, and the resulting image reports an empty `cropProperties`:
nothing was cut off.

The lesson for a future session: **do not reason that a small mismatch is
harmless because figures usually carry white margin.** These do not. Measure
the ink bounding box before you talk yourself into a crop, and prefer
`--resize`, which cannot crop at all.

So **`plan` refuses an aspect-ratio mismatch** and prints both ratios and the
correct height. Because James has granted direct edits for figure images, there
is no tracked suggestion for him to catch a cropped figure in — the refusal is
the only safety net. Do not "fix" it by forcing the write.

The supported way through is `plan --resize`, which never crops: it deletes the
old image and inserts the new one at the corrected height, in the same
paragraph at the same index. That path moves document indices, so it is guarded
by `requiredRevisionId` and must be verified afterwards.

---

## How staleness is decided

The authority is the Dropbox PNG, never the Doc.

1. `check` fetches the current PNG and takes its **sha256** and pixel size.
2. It compares that against what the record says this tool last pushed, *and*
   checks that the Doc still holds the objectId that was pushed.
3. Independently, it compares the Doc frame's proportions against the PNG's. A
   frame of the wrong shape cannot be showing that artwork undistorted, so that
   alone marks a figure stale.

States: `CURRENT` (the Doc holds exactly these bytes), `STALE` (the PNG changed,
or the frame is the wrong shape), `UNKNOWN` (never pushed by this tool, or
somebody replaced the image by hand since), `NOT FOUND`.

**Why not compare pixels?** That would be stronger, and it was tried. The Doc's
images are served from a Google `contentUri` that returns HTTP 403 without a
browser session, and the Doc is too large for Drive to export (`File too large
for export` — about 17 MB against a 10 MB export limit). So the Doc's actual
image bytes cannot be read with the tools available. Comparing modification
times was rejected as too weak. The sha256 record is the next best thing and is
exact from the first push onwards.

A figure never pushed by this tool reads `UNKNOWN`, which is honest rather than
reassuring. **As at 24 Dec 2026 there are none: all six were pushed and
recorded, so `check` is now exact for every figure.**

If a figure ever falls back to `UNKNOWN` — somebody pastes one by hand — these
would settle it directly, and none is available today: an authenticated fetch
of `contentUri` (a browser session, or Drive scopes this connector does not
carry), a Drive export once the Doc is under the 10 MB limit, or James saving a
local copy of the Doc and pointing the script at its `word/media/` images.

The practical answer is to push it: one `plan --figure N` run records the
sha256 and `check` is exact again.

---

## Failure modes

**A deleted-and-re-uploaded PNG gets a new `rlkey`.** Dropbox keeps the share
link stable when a file is *overwritten*, but mints a brand-new `rlkey` when a
file is deleted and re-uploaded. A stored link would then 404. The script
therefore **re-mints the link with `rclone link` on every run** and never trusts
the stored URL. Keep it that way. Ask James to overwrite rather than
delete-then-upload where he can, but the tool copes either way.

**`&dl=0` does not work.** `rclone link` returns `…?rlkey=…&dl=0`. Google's
`insertInlineImage` rejects that form. The script rewrites it to
`…?rlkey=…&raw=1`, which Google accepts. This is the same rewrite the 26
supplementary images used.

**The link does not need to stay alive.** Google downloads the image at insert
time and serves its own copy afterwards; `sourceUri` is only a provenance
record. Revoking a Dropbox link later will not blank a figure in the Doc.

**Someone edits the Doc while you work.** Likely — several agents and James
share it. Every `plan` carries `requiredRevisionId`, so a concurrent edit makes
the call *fail* rather than race. When that happens, re-read the Doc and run
`plan` again. This happened during the first Figure 1 push and worked exactly as
intended.

**Dropbox rate-limits bursts.** A run that touches all six figures makes a
dozen rclone calls in quick succession and Dropbox will sometimes refuse one
(rclone exits non-zero). `dropbox_png` retries three times with a short backoff
and then exits with a plain message rather than a traceback. `verify` does not
go to Dropbox at all for a figure that did not change.

**`read_doc` must be `SUGGESTIONS_INLINE`.** Character indices are only true in
that view. `PREVIEW_SUGGESTIONS_ACCEPTED` gives different indices and would make
`--resize` cut the wrong character. The script refuses any other mode.

**`replaceImage` keeps the objectId.** It swaps the picture inside the existing
object, so the id is identical before and after. An early version of `verify`
compared ids and cheerfully reported "unchanged" for five figures it had just
replaced — and so recorded nothing. Change is therefore detected on
`(objectId, sourceUri, contentUri)`: Google re-hosts every new image under a
fresh `contentUri`, and a push also stamps `sourceUri`. Only `--resize`
(delete + insert) mints a new id.

**Compare hashes, never sizes or timestamps.** On 24 Dec 2026 James re-exported
all six figures. `FCGL_Fig1.png` came back at 712,098 bytes — exactly its
previous size — and its sha256 was identical too, so it was skipped rather than
pushed twice. Its `.ai` had meanwhile grown by 116 bytes, which looked like a
change the export had missed; rendering both `.ai` files at 200 dpi showed **0
differing pixels of 3.74 million**, and the byte differences sat at offsets 185
and 1334, in the PDF metadata. Illustrator rewrites save bookkeeping on every
save. A size match, a size mismatch and a timestamp all told the wrong story
there; only the content hash and the rendered pixels were right.

**Figures are found by their legend, not by a remembered id.** An inline image's
objectId changes every time anybody replaces it — James included. The script
locates each figure as "the image-only paragraph above the `Figure N:` legend",
walking up past blank paragraphs (Figure 6 has one). A remembered id is used
only to tell whether the Doc still holds what we pushed.

---

## Scope — keep it narrow

James, 24 Dec 2026: *"im happy for main and supp figure pngs to be exceptions to
the no-direct-editing rule"*.

That exception covers **image content only**. Legends, captions, prose and
citations stay tracked suggestions, always. The reviewer-response letter is out
of scope entirely. If refreshing a figure would need a paragraph moved, a page
break added or removed, or a legend edited, stop and ask — do not widen the
carve-out.

### Direct edit is the default, but a suggestion is available

The exception is a convenience, not a necessity. **`replaceImage` works in
`SUGGEST` mode**, and so does `insertInlineImage`, so either path can be a
tracked suggestion.

Proved on a throwaway Doc (created, tested, trashed): an image was inserted,
then `replaceImage` was sent with `writeControl.writeMode = "SUGGEST"`. Reading
back with `SUGGESTIONS_INLINE` showed the base
`imageProperties.sourceUri` still pointing at the *old* image, and a new
`suggestedInlineObjectPropertiesChanges` entry holding the new one, with
`contentUriSuggested` and `sourceUriSuggested` both `true` and
`sizeSuggestionState` empty (the frame is not part of the suggestion). So the
accepted document keeps the old image until James accepts.

**Default: `writeMode: "EDIT"`.** It is one string, in `cmd_plan`, in the
payload it writes out:

```python
"writeControl": {"requiredRevisionId": doc["revisionId"], "writeMode": "EDIT"},
```

`grep -n '"writeMode"' scripts/maintenance/refresh_doc_figures.py` finds it.
Change `"EDIT"` to `"SUGGEST"` and nothing else needs to change.

Note that under `SUGGEST` the `--resize` path shows both the old and the new
image until the suggestion is accepted, because a suggested deletion does not
remove anything yet. Plain `replaceImage` under `SUGGEST` does not have that
problem.

Because these are direct edits with no suggestion for James to review, `verify`
compares the whole body text before and after, character for character, and
reports anything else that moved.

## Object ids as at 24 Dec 2026

All six have been pushed by this tool and are recorded.

| Figure | objectId | Frame (pt) | Residual crop |
| --- | --- | --- | --- |
| 1 | `kix.j77qr3w9sj11` | 451.2756 × 572.1627 | none (`--resize`) |
| 2 | `kix.6htofzek31lq` | 451.2756 × 567 | 0.028% top/bottom |
| 3 | `kix.v9pkn1xpypku` | 451.2756 × 531 | 0.012% left/right |
| 4 | `kix.ec9m76lqnb9r` | 451.2756 × 558 | 0.026% left/right |
| 5 | `kix.570fosifj497` | 451.2756 × 440 | 0.001% left/right |
| 6 | `kix.kl76jy23yt9m` | 451.2756 × 589 | 0.047% top/bottom |

Figure 1 was delete-and-reinserted at the corrected height, so its frame is
exact and nothing is cropped. The other five kept frames James had set, which
are within 0.1% of their artwork; the residual crop is at most 1.5 px of a
3236 px image, and every one was checked against the figure's own ink bounding
box before writing. If you ever want those five exact too, `plan --figure all
--resize --force` would reset each frame to its PNG's true proportions.

These ids change whenever an image is replaced *by hand*;
`replaceImage` keeps them. `docs/doc_main_figure_images.json` is the live
record, and this table is only a snapshot for orientation.
