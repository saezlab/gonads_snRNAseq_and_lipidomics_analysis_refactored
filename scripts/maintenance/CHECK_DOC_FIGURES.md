# Checking the manuscript Doc's figures against the repository

`check_doc_figures.py` answers one question and writes nothing: **are the
pictures the manuscript Google Doc is showing the pictures this repository
currently assembles?**

It is the monitoring half of the figure chain. `refresh_doc_figures.py` is the
pushing half and keeps its own Dropbox route; the two are deliberately
separate, because a monitor that fails the same way as the thing it monitors
is not a monitor.

```sh
# Claude: read_doc(documentId=…, suggestionsViewMode="SUGGESTIONS_INLINE")
#         The harness saves the full JSON to a file.
python3 scripts/maintenance/check_doc_figures.py check --doc DOC.json
```

Exit status 0 if every figure matches, non-zero if anything is stale, missing,
showing the wrong artwork, or cannot be identified.

---

## Why it does not use Dropbox

`refresh_doc_figures.py` decides staleness by comparing the Dropbox PNG's
SHA-256 against the one it last pushed, and it works out which figure a Doc
image is by reading the Dropbox file name out of the image's `sourceUri`. That
makes Dropbox load-bearing for **detection**, not only for delivery. A stalled
sync client, a file re-uploaded rather than overwritten, or an image inserted
by hand all leave the record describing something other than the Doc.

The reference for what a figure *is* has always been the repository's own
assembled PDF. This tool compares the Doc against those PDFs directly. The two
things it reads are the Google Docs API and the local repository.

| | `refresh_doc_figures.py check` | `check_doc_figures.py check` |
| --- | --- | --- |
| Reference | the Dropbox PNG | `full_main_figures/Figure<N>.pdf`, `full_supp_figures/FigureS<N>.pdf` |
| Doc side | `sourceUri` file name, frame size, pushed-image record | the image's own pixels, fetched from `contentUri` |
| Names a figure by | the Dropbox file name stamped in `sourceUri` | the legend paragraph above the image |
| Needs rclone | yes | no |
| Needs the push record | yes | no |
| Writes | nothing | nothing |

Neither tool is redundant. `refresh_doc_figures.py` knows whether the Doc holds
the exact bytes it pushed, which is a stronger statement where it applies;
`check_doc_figures.py` knows whether the Doc shows what the repository draws,
which is the question the manuscript is judged on.

---

## What it reads from the Doc

An inline image's `imageProperties.contentUri` is a Google-hosted copy that can
be fetched over plain HTTP with no credentials. **It is short-lived** — minutes
— so the Doc must be read and the images fetched in the same session. If the
fetch returns 403, the read is stale; re-read and run it again straight away.

There are no Google credentials on this machine, so the Doc itself is read by
the Claude session's connector and saved to a file, exactly as
`refresh_doc_figures.py` expects. That is the one part of the chain that cannot
be run unattended, and it has nothing to do with Dropbox.

---

## How an image is identified

By document structure, never by a file name.

1. **The legend.** Each figure's image sits in a paragraph of its own directly
   above its legend — `Figure 3: …` for a main figure, a bare `Figure S14` line
   for a supplementary one. The legend names the image.
2. **Tracked suggestions are resolved first.** Read in `SUGGESTIONS_INLINE`
   mode, a half-accepted renumbering reads as `Figure 4Figure 3: Gonadal sex …`
   — the inserted number and the deleted one run together, and no figure
   pattern matches the paragraph. So each legend paragraph is resolved into two
   readings from the suggestion ids on its text runs: the *accepted* text and
   the *rejected* text. The accepted text decides the number, because that is
   the numbering the repository has already moved to, and the tool says so in a
   note whenever the two disagree.
3. **Document order is corroboration only.** Figures must run in increasing
   order down the page, and a violation is reported. It is never used to name
   an image.
4. **An image with no legend above it is `UNIDENTIFIED` and fails the run.**
   The tool does not guess.
5. **Separately, every image is matched by picture alone** against all 33
   references. A figure inserted under the right legend but showing the wrong
   artwork reads perfectly in the document and is wrong on the page; only this
   catches it. A nearest neighbour is reported only when it is a real
   resemblance (at most 16 of 256 hash bits, shape within 0.5%), because the
   nearest of 33 strangers is still a stranger.

---

## How two pictures are compared

Google re-encodes and downscales every image it is given. Measured on the live
manuscript: PNG in, PNG out, but capped at 2048 px on the long side and
resampled to get there, with a filter close to a box filter. Bytes, SHA-256 and
any exact hash are therefore useless, and so is anything that cannot survive a
resample.

**Both pictures are first cropped to their ink, and this is not cosmetic.** The
repository's figure is a 612 x 792 pt letter page with the artwork inside its
margins; the picture in the Doc was rendered by the export chain cropped to the
artwork, at its own resolution. Measured 26 December 2026: the repository's
Figure 1 page is 1700 x 2200 px and the picture the Doc shows is 1638 x 2048 —
3.5% apart in proportion with nothing whatever changed, and all seven main
figures read as 3–26% the wrong shape. Cropping both to their ink makes the
comparison independent of how either side was rendered, which is the point of a
monitor that does not depend on the chain it monitors; with it the same seven
agree to better than 0.05%.

The two crop boxes are found independently, at different resolutions, on edges
Google has already resampled, so they can disagree by a pixel. Scaled to a
common canvas that becomes a sub-pixel offset, and six-point type shifted half
a pixel wrecks per-tile SSIM with nothing changed. So the canvas is softened
with a 1.8 px Gaussian before scoring: measured, that lifts the
identical-content floor from 0.52 to 0.75 and moves the quietest edit that must
be caught from 0.18 only to 0.30.

Both pictures are then rendered to a common 768 px-wide greyscale canvas and
cut into 48 px tiles, and three measures are taken.

| Measure | What it is for |
| --- | --- |
| **Aspect ratio of the artwork** | The bluntest check and the first. A wrong figure, or one the repository has rebuilt taller, almost always changes shape. Tolerance is `refresh_doc_figures.py`'s `RATIO_TOLERANCE`, so the two tools cannot disagree about the same figure. |
| **Difference hash**, 16×16 | Says "that is a different figure" and nothing else. Measured: at most 19 of 256 bits for identical content across the two render conventions, at least 92 for a figure the Doc was genuinely behind on. |
| **Tiled SSIM**, worst tile | The one that decides. Not the mean: a resampling difference is spread thinly over every tile and a real edit is concentrated in one, so taking the mean would average a genuine change into nothing. |

---

## The thresholds are measured

`check_doc_figures.py calibrate --doc DOC.json` reproduces the measurement. It
builds four populations from real material and nothing invented:

- **the live Doc's current figures** — every Doc image whose picture matches the
  repository's current build better than any earlier build of the same figure.
  This is the true noise floor: identical content that has been through
  Google's own downscaler.
- **round trip** — each reference against itself after a simulated insert.
  Needs no Doc, but it is the optimistic floor; trust the live one.
- **real small edits** — consecutive committed versions of the same figure,
  rendered, keeping only pairs whose *pixels* differ. A rebuild on a different
  pypdf writes different bytes for the same page: 34 of 164 consecutive
  committed versions were byte-different and pixel-identical, and counting
  those as edits would destroy the calibration.
- **different figures** — every pair of different figures of similar shape.

Measured on 26 December 2026 against the live manuscript Doc, worst-tile SSIM:

| Population | n | Worst | Median | Best |
| --- | --- | --- | --- | --- |
| Live Doc, figures confirmed current | 28 | **0.7519** | 1.0000 | 1.0000 |
| Live Doc, figures genuinely behind | 5 | −0.5115 | −0.2695 | **−0.1542** |

"Confirmed current" is decided without reference to any threshold: the Doc's
picture must match the repository's current build better than every earlier
build of the same figure. On the evening of 26 December that was 28 of the 33,
including all seven main figures.

The two cases the tool was built for, both deliberately small, each measured
across the same re-encoding the Doc applies:

| Change | Worst-tile SSIM | Verdict |
| --- | --- | --- |
| Figure 3B loses its `(n = …)` axis counts | **0.0289** | STALE |
| Figure 3D's RNA-seq read-out moves 8.584 pt | **0.2997** | STALE |
| Neither — the same build, re-encoded | 0.9368 | CURRENT |

So identical content never fell below 0.7519 and the quietest edit that matters
never rose above 0.2997. **The threshold is 0.55**, 0.20 below the floor and
0.25 above the loudest real edit — as near the middle of the measured gap as
makes no difference, because neither error is cheap: a false `STALE` costs one
re-push of a figure that was already right, and a missed edit costs a wrong
figure in a submitted manuscript.

The gap is 0.45 and real, but it is narrower than the numbers alone suggest,
and almost all of the 0.25 the floor gives up has gone on reconciling the two
render conventions.

If the two populations ever overlap, `calibrate` says so and names the edits
that would be missed rather than printing a threshold that looks reasonable.

### What it cannot see

Stated plainly, because a monitor trusted beyond its resolution is worse than
none:

- **A change finer than the 1.8 px softening.** The two sides are rendered by
  different tools and aligned only to about a pixel, so the picture has to be
  softened before scoring. The 8.584 pt move this was calibrated on is 24 px at
  200 dpi and is caught with room to spare; a 2 pt move is not. Nor is a
  hairline changing weight.
- **A very small change spread evenly over the whole figure** rather than
  concentrated in one place. The worst-tile statistic is what gives this tool
  its sensitivity to a local edit and it is exactly what makes a diffuse one
  invisible: measured, a p-value baseline shift touching 0.165% of Figure S6
  scored 0.9024 and passed.

`calibrate` re-measures all of this on whatever material is in the repository
at the time. When the populations overlap it says so and names the edits that
would be missed, rather than reporting a separation it has not got.

---

## States

| State | Meaning |
| --- | --- |
| `CURRENT` | The Doc's picture is the repository's assembled PDF. |
| `STALE` | Wrong shape, a different picture, or the same figure edited since it was pushed. The repository PDF's last commit and subject are printed with it: a figure that went stale minutes ago is somebody's push still in flight, one stale for days is a defect. |
| `MISSING` | No image above a legend for that figure. |
| `WRONG PICTURE` | The image under a figure's legend is recognisably a different figure. |
| `UNIDENTIFIED` | An inline image with no figure legend beneath it. Reported, never guessed. |

---

## Dependencies

Standard library, `numpy`, `Pillow` and `pdftoppm`, all already used by the
repository's figure tooling. Nothing new is pinned. No `rclone`, no Google
credentials, no network beyond the Google-hosted image fetch.
