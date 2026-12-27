# Refreshing the figures in the manuscript Google Doc

`refresh_doc_figures.py` pushes the figure PNGs from Dropbox into the
manuscript Google Doc, so James does not have to paste them by hand — six main
figures and twenty-six supplementary ones.

It exists to serve one sentence: *"I dropped a revised figure png into that
folder — push it to the Doc."*

`publish_supp_figure_pngs.py` is the other half, and only the supplementary
figures have one: it makes those twenty-six PNGs from the repository's own
assembled PDFs, so nobody exports them by hand either. See
[The supplementary chain](#the-supplementary-chain) below.

---

## Where everything lives

| What | Where |
| --- | --- |
| Manuscript Doc | `10LRdD_AYZuzE88dNd87RdQFUhnewAr-kBXCQAYw_1Cs` |
| Main PNGs | `dropbox:…/resubmission/Figures/script_png/FCGL_Fig<N>.png` (default) |
| Supplementary PNGs | the same folder's `FigureS<N>.png` |
| James's hand exports | `graveyard/illustrator_png/FCGL_Fig<N>.png`, archive |
| Illustrator originals | `graveyard/illustrator_ai/FCGL_Fig<N>.ai`, archive, **read-only — never write** |
| Main sources | `results/figure_panels/full_main_figures/Figure<N>.pdf`, in the repo |
| Supplementary sources | `results/figure_panels/full_supp_figures/FigureS<N>.pdf`, in the repo |
| Record of what was pushed | `docs/doc_main_figure_images.json`, `docs/doc_supp_figure_images.json` |
| Dropbox access | `~/.local/bin/rclone` — the only route |

**The layout changed on 25 December 2026 and the old description is gone.** The
main PNGs used to sit at the top level of the `Figures` folder beside the `.ai`
files, each exported from Illustrator by hand. That day the repository began
assembling whole main figures, and James asked for those in the Doc instead:
*"pls put your script-generated figures in the manuscript google doc instead of
mine"*, then *"for now, script_png and illustrator_png please"*. He then deleted
the six top-level PNGs, moved the `.ai` files into `illustrator_ai/` and
retired `panels/` — *"no need to keep [it] in the dropbox, now that we are
assembling full figures via scripts"*.

Later the same day the supplementary PNGs were folded in with the main ones —
*"in dropbox, fold all the supp_png figures into script_png folder"* — and the
Illustrator artwork was archived, James having answered **"archive"** when
asked whether the six `.ai` files should still be kept in step.

So `Figures/` now holds two subfolders and nothing else:

- **`script_png/`** — all 32 PNGs the Doc shows: `FCGL_Fig1.png` … `FCGL_Fig6.png`
  from `full_main_figures/`, kept current by the Stop hook via
  `push_main_figures_dropbox.sh`, and `FigureS1.png` … `FigureS26.png` from
  `full_supp_figures/`, written by `publish_supp_figure_pngs.py`. The two sets
  of names cannot collide, and both come out of the repository by script, which
  is what the folder's name says.
- **`graveyard/`** — `illustrator_ai/` and `illustrator_png/`, the artwork of
  the first submission and James's last hand exports from it. Archive: the
  record of that layout and a source of borrowed geometry, nothing more.

`--main-source` still chooses where a *main* figure is read from and defaults
to **`script_png`**; `graveyard/illustrator_png` is there only so the Doc can
be put back to the hand exports with one command. The top level is no longer a
source and asking for it is an error.

The standing instruction, James, 25 December 2026: *"keeping the figures up to
date in the google doc is highest priority"*, and it is not to be asked about
first — check and push.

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

### Naming figures

`--figure` takes the names the Doc itself uses, anywhere `--figure N` works:

| Value | Means |
| --- | --- |
| `3` | main Figure 3 |
| `S14` | supplementary Figure S14 |
| `all` | the six main figures — **unchanged**, so every command already in use still means what it did |
| `allsupp` | S1–S26 |
| `everything` | all thirty-two |
| `S4-S9`, `3,S14,S20` | a range or a list |

`check` writes nothing, ever. Re-running is safe: a figure already holding the
current bytes is skipped.

`check` without `--doc` answers from the record alone and says so plainly
rather than pretending to have looked.

One `plan --figure allsupp` is one `update_doc` call with up to twenty-six
requests in it. That is safe even when some of them are `--resize`, because an
inline image is exactly one character: the delete and the insert cancel out, so
every later figure's index is still true when its turn comes. `plan` asserts
that span is 1 and refuses the figure rather than guess if it ever is not.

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
or the frame is the wrong shape), `UNKNOWN` (never pushed by this tool,
somebody replaced the image by hand since, or the image was inserted from a
different figure's PNG), `NOT FOUND`.

**An image carries the file it was inserted from**, in `sourceUri`, and that is
checked against the figure it sits under. On 25 December 2026 the image beneath
`Figure S19` turned out to have been inserted from `FigureS20.png` — same
Dropbox share link as Figure S20's own image, different hosted copy. Its frame
fits S19's artwork to six decimal places, so what is almost certainly wrong is
the stamp rather than the picture; one `plan --figure S19` settles it either
way. The check is free and it is the only one that would ever notice.

**Why not compare pixels here?** Because this tool's question is "does the Doc
hold the bytes I pushed", and the sha256 record answers that exactly from the
first push onwards. Comparing modification times was rejected as too weak.

Pixels *are* compared, by `check_doc_figures.py` — see
[CHECK_DOC_FIGURES.md](CHECK_DOC_FIGURES.md). It fetches each image from its
`imageProperties.contentUri`, which is served over plain HTTP without
credentials while it lasts (minutes), and compares it with the repository's
assembled PDF rather than with Dropbox. The Doc is still too large for Drive to
export (`File too large for export` — about 17 MB against a 10 MB limit), and
that route remains closed; `contentUri` makes it unnecessary.

The two tools answer different questions and are kept apart on purpose: this
one asks whether the Doc matches Dropbox, the other whether the Doc matches the
repository. A figure can pass one and fail the other, and which it is matters.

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

## The supplementary chain

A main figure has to pass through Illustrator, so a human is in that loop by
definition. Since 25 December 2026 neither kind passes through Illustrator:
the repository assembles both, and the two chains are the same shape.

```
repo panels ──▶ FigureN.pdf   ──▶ script_png/FCGL_FigN.png ──▶ Doc
              assemble_main_figures    the Stop hook           refresh_doc_figures
repo panels ──▶ FigureSN.pdf  ──▶ script_png/FigureSN.png  ──▶ Doc
              assemble_supplementary   publish_supp_figure_pngs refresh_doc_figures
```

Both of the supplementary steps used to be done by hand, twenty-six at a time.
Now:

```sh
# 1. render what changed and say what Dropbox is missing (writes nothing there)
python3 scripts/maintenance/publish_supp_figure_pngs.py check

# 2. upload those, and only those
python3 scripts/maintenance/publish_supp_figure_pngs.py publish --yes
```

then `refresh_doc_figures.py … --figure allsupp` as above. `publish` without
`--yes` is a dry run that names every file it would copy. The tool never
deletes anything in Dropbox and never writes inside the repository: the PNGs are built in `~/.cache/fcgl_supp_png`.

### The export settings are measured, not chosen

The 26 PNGs James exported by hand are one single convention, and it is exactly
poppler's

```sh
pdftoppm -png -r 200 -singlefile FigureSN.pdf FigureSN
```

giving **1700 px wide** (the assembler's 612 pt page at 200 dpi), **8-bit RGB,
no alpha, no interlace**, `pHYs` 7874 px/m, and the chunks `IHDR pHYs IDAT
IEND` and nothing else. Height is whatever the page is — these pages grow
downwards — so it is never fixed.

Measured on 25 December 2026 against all 26 files in Dropbox: re-rendering the
committed PDFs with that one command reproduced **23 of them byte for byte**,
sha256 for sha256. The three that did not (S8, S10, S14) differ because the
*PDF* had been rebuilt since James last exported — which is the staleness the
tool exists to find. Nothing here was chosen; if a render ever stops matching,
suspect the renderer, not the convention. The tool records the poppler version
it used and says so when it changes.

A figure is re-rendered only when its source PDF's sha256 has changed, the same
shape the panels Stop hook uses. All 26 from cold take about three seconds;
nothing-to-do takes a third of a second.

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

**Dropbox rate-limits bursts.** A run that touches every figure would make
dozens of rclone calls in quick succession and Dropbox will sometimes refuse
one (rclone exits non-zero). `check` and `plan` therefore **prefetch**: one
`rclone copy` per folder brings down every PNG the run will look at, which is
the same comparison rclone would make file by file, minus the per-call
handshake. All six main figures took 6 calls and about 6 seconds before; they
take 1 call and 2 seconds now, and all 26 supplementary ones take 4.
`dropbox_png` retries three times with a short backoff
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

**The two legends are shaped differently.** A main figure's legend runs on from
its number — `Figure 3: Gonadal sex couples…` — and is matched on that colon. A
supplementary one is a line of its own, just `Figure S14`, with the lettered
caption in the paragraphs beneath, and is matched whole. The two patterns
cannot collide, because the main one needs a digit straight after `Figure`; and
matching the supplementary legend whole is what keeps `plotted as in Figure
S1F-H.` in the prose from being mistaken for one.

**A renumbering must not pass silently.** The supplement has been renumbered
three times. `check` reports any `Figure SN` legend in the Doc outside S1–S26,
and `publish_supp_figure_pngs.py` reads the figures it works on from the folder
rather than carrying its own count, so a twenty-seventh figure shows up as work
to do instead of being skipped. If the supplement does grow, `SUPP_FIGURES` in
`refresh_doc_figures.py` is the one line to change.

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

## Records

`docs/doc_main_figure_images.json` keeps the six main figures, one key per
line, as it always has. The twenty-six supplementary ones are in
`docs/doc_supp_figure_images.json` instead, and written **one line per
figure**: in the main record's spread-out form they would be five hundred lines
nobody would read. Both are ordinary JSON and both are the live record — the
table below is only a snapshot for orientation.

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
box before writing.

There is no flag that makes those five exact. `--resize` is not a frame reset:
it only takes effect where the frame's proportions are already outside
`RATIO_TOLERANCE` (0.3%), and these five are inside it, so `plan` classes them
`geometry_ok` and swaps them with `replaceImage`, which keeps the frame James
set. `--force` does not change that either — it only stops `plan` skipping a
figure that already looks current. So `plan --figure all --resize --force`
re-plans all seven main figures and leaves every frame exactly as it is. Even
where `--resize` does fire, it keeps the frame's width and corrects the height
alone; it never resets a frame to the PNG's proportions from scratch. Making
those five exact would mean deleting and re-inserting each image by hand.

These ids change whenever an image is replaced *by hand*;
`replaceImage` keeps them. `docs/doc_main_figure_images.json` is the live
record, and this table is only a snapshot for orientation.
