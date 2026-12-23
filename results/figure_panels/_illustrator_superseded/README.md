# Panels superseded by James's Illustrator assemblies

Moved here on 21 December 2026 at James's request: for these panels he does not
use the file this repository renders, but a version he assembled in Illustrator
earlier. Keeping both in `results/figure_panels/FigureN/` was causing confusion
about which one is the figure.

**They are moved, not deleted.** The producing code is unchanged, so every one of
these can be regenerated; `git log --follow` on a file shows its full history. If
James comes back to any of them, move it back.

## How the list was decided

The manuscript Google Doc was exported to PDF and its six main-figure pages were
compared panel by panel against the rendered repo PDFs. Only main Figures 1-6 can
be checked this way: the supplementary figures are not in the Doc at all. The full
comparison table is in `fcgl_paper/TASKS.md`, task 20.

In nearly every case the Doc version is this repo's panel with Illustrator
furniture added - a title, a PP/PC wedge, bracket connectors to neighbouring
panels, a moved or relabelled legend. Two (1C, 2D) differ in axis wording.

## Moved

Still here on 23 December 2026: **2B, 2C and 2D only.** On 23 December 3C, 4A, 4C, 4I, 4J and
5B went back to `FigureN/`, because the repo now draws the Illustrator furniture that had been
added over them by hand, so each can be linked at 100% instead of assembled. Figure 1, 3A, 3B
and 5A had gone back earlier. The list as moved on 21 December:

Figure 1: 1B, 1C, 1D, 1E, 1F, 1G, 1H
Figure 2: 2B, 2C, 2D
Figure 3: 3A, 3B, 3C
Figure 4: 4A, 4C, 4I, 4J
Figure 5: 5A, 5B

## Deliberately NOT moved

- **5G**, and the other panels changed by commit `77165c6` on 21 December
  (**4B, 4D, 4H, 5D**). These are *newer* than the Doc, which has not been
  relinked in Illustrator since. An apparent difference in them is staleness in
  the Doc, not an Illustrator assembly. 5G was pushed to Dropbox on 21 December
  so that relinking picks it up; 4B, 4D, 4H and 5D are still pending.
- Panels that matched the Doc: all of Figure 6, 2F, 2I, 2J, 2K, 3E, 3F, 3G, 3I,
  3J, 3K, 4B, 4H, 5C, 5E, 5F, 5H, 1J, 1K.

## Follow-up still owed

`results/figure_panels/panel_manifest.csv` follows the panels to this folder.

`scripts/transfer_jobs/push_panels_dropbox.sh` globs
`results/figure_panels/Figure[1-6]/Figure[1-6]*.pdf`, so the moved panels are no
longer pushed to the Dropbox folder that the Illustrator files link to. That is
the intended effect, but it does mean a later change to one of these panels will
not reach Dropbox until it is moved back.
