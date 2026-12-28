# The gonad display labels were added but never used

Recorded 21 December 2026, while checking the six figure images James dropped into the
manuscript Google Doc.

## What is wrong

`scripts/config/plotting_themes.R` gained, on 20 December, a display layer so that no
figure prints the organ names:

```r
GONADAL_LABELS <- c("Ovaries" = "Gonadal female", "Testes" = "Gonadal male")
gonad_labels <- function(x) { ... }
```

Nothing calls `gonad_labels()`. A repository-wide search returns the definition and
nothing else. The constant that panels actually use for their scales is
`GONADAL_COLORS`, whose **names** are still `Ovaries` and `Testes`, and ggplot takes a
scale's labels from those names unless `labels =` says otherwise.

So the rule is written down but not in force: 22 tracked panel PDFs still contain the
words as rendered text.

## The 22 panels, by producer

| Producer | Panels |
| --- | --- |
| `saved_manuscript_panels` | Fig1B, Fig2C, Fig3A, Fig5B, FigS1D, FigS12A, FigS12B, FigS25B, FigS6C |
| workflow 19 | FigS2C, FigS3B, FigS5C, FigS7A, FigS8A |
| workflow 26 | FigS11A, FigS11B |
| workflow 18 | FigS2D, FigS6D |
| workflow 25 | FigS7B, FigS7C |
| workflow 07 | FigS13A |
| `MOON_MANUSCRIPT` | FigS14B |

## Where it shows and where it does not

In the assembled main figures James dropped into the Doc, the words are covered or
cropped by the Illustrator layout in Figure 1B, Figure 3A and Figure 5B — those panels
carry the text, but a reader of the assembled figure does not see it. **Figure 2C is the
exception**: "Ovaries" and "Testes" are visible twice, as the ridgeline key at the top of
the panel and again under the volcano's x axis. It is the only place in the six main
figures where a reader meets the organ names.

The supplementary proof pages print the panels as they are, so all of the supplementary
panels above show the words.

## Decision: leave it (James, 21 December 2026)

James was shown the Figure 2C finding and answered **"leave as is."** The organ names
stay in all 22 panels, and `gonad_labels()` stays in `plotting_themes.R` unused. That is
deliberate, not an oversight: the cost of the fix is a re-render of panels that are
entangled with a restyle nobody approved, and of a workflow that cannot run here. The
rest of this record is kept as the description of what the state actually is.

## Why it was not fixed on the spot

Two reasons, both about scope rather than difficulty.

1. Nine of the 22 are saved manuscript panels. Those have been stale since the
   18 December restyle and have deliberately not been refreshed (Task 23, waiting on
   James). Re-rendering one to change a label would also apply the restyle, which is a
   change nobody asked for in those panels.
2. Five come from workflow 19, whose inputs (`../original_datasets`,
   `results/runs/beyene_2020`) are off-repo and absent from this machine, so that
   workflow cannot be re-run here at all.

Figure 2C is a main-figure panel, and main-figure panels are flagged for James rather
than silently redone.

## What the fix would look like, if it is ever wanted

Pass `labels = gonad_labels` to the fill and colour scales that use `GONADAL_COLORS`,
and replace the two literal side labels in `msp_volcano`'s caller for panel 2C. The
internal factor levels, column names, contrast names (`"Testes vs Ovaries"`) and file
names all stay as they are, exactly as the comment in `plotting_themes.R` intends, so no
result, test or saved object changes — only the glyphs in the panels.
