# Figure 6 — re-run of `figure_6.R` on the deduplicated CF453 lipidome

- **Date:** 2026-12-23.
- **Producer:** `scripts/figures/figure_6.R`.
- **Promoted:** the four tables in
  `results/current/06_western_diet_and_gene_lipid_circuitry/fig6_validated_genes/`,
  with `scripts/runners/promote_run_20261222.py`.
- **Why it exists:** commits `4e02baf`, `3b64265` and `2a2e638` repointed
  `figure_6.R` at the 22 December lipid deduplication (CF453 panel 1,129 → 966
  features) on the same day, but the script was not re-run, so the four tables
  were still the 16 December run over 1,129 lipids.

## How it was run

`FCGL_FIGDIR` and `FCGL_ROOT` were pointed at symlink shadows under
`results/runs/figure6_rerun_20261223/`, so that neither the release tree nor the
untracked panel folder at `FCGL_ROOT/figure_panels` was written in place — the
hazard commit `2a2e638` describes. The script exited 0. `find` over the real
`FCGL_ROOT` afterwards listed no file newer than the pre-run stamp.

The control the section stops on still passes: the 33,810 published anchor edges
reproduce to a maximum absolute difference of 5.6e-16 on both diets. The
correlation matrix is 966 × 28, not 1,129 × 28.

## What changed

Every row of `rewiring_summary.csv` moved. `n_gained`/`n_lost`, `pct_rewired`
and `percentile`, before → after:

| Context | Gene | Before | After |
| --- | --- | --- | --- |
| female_PC | Cyp2c38 | 9/33, 3.72, 53.0 | 8/30, 3.93, 56.2 |
| female_PC | Mtmr11 | 6/23, 2.57, 32.1 | 5/18, 2.38, 27.8 |
| female_PC | Cyp2d9 | 2/6, 0.71, 2.2 | 2/6, 0.83, 2.8 |
| female_PP | Cyp2c38 | 21/32, 4.69, 66.3 | 15/29, 4.55, 64.1 |
| female_PP | Mtmr11 | 6/10, 1.42, 9.8 | 6/9, 1.55, 11.8 |
| female_PP | Cyp2d9 | 10/10, 1.77, 15.9 | 8/10, 1.86, 17.3 |
| male_PC | Cyp2c38 | 11/20, 2.75, 52.2 | 9/19, 2.90, 55.6 |
| male_PC | Mtmr11 | 11/11, 1.95, 29.2 | 9/9, 1.86, 24.9 |
| male_PC | Cyp2d9 | 3/31, 3.01, 58.8 | 1/23, 2.48, 44.1 |
| male_PP | Cyp2c38 | 28/9, 3.28, 64.5 | 22/9, 3.21, 62.8 |
| male_PP | Mtmr11 | 12/13, 2.21, 37.3 | 11/13, 2.48, 44.1 |
| male_PP | Cyp2d9 | 16/24, 3.54, 69.7 | 12/21, 3.42, 67.1 |

`n_lipids` is 966 in every row, against 1,129 before. The background the three
genes are read against moves with them: median `pct_rewired`
3.54/3.63/2.75/2.75 → 3.62/3.73/2.80/2.69 and p90 7.09/7.09/5.23/5.31 →
7.04/7.04/5.28/5.28, in the order female_PC, female_PP, male_PC, male_PP.

The other three tables: `validated_gene_edges.csv` 13,548 → 11,592 rows
(4 contexts × 3 genes × `n_lipids`); `anchor_reproduction.csv` 39,515 → 33,810
rows, matching the deduplicated `cf453_rewiring_edges.csv` it checks against;
`background_rewiring_per_gene.csv.gz` keeps its 74,720 rows with new values.

## What this does and does not change for the manuscript

The separation the section exists to test holds in direction. Cyp2c38 still sits
above the background median in all four contexts, Mtmr11 below it in three of
four, and Cyp2d9 is still the lowest of the three in female_PC. Cyp2d9's male_PC
percentile falls from 58.8 to 44.1, which weakens rather than strengthens any
reading of the negative control; its male_PP percentile, 67.1, remains the
highest of the three, as it was at 69.7.

These are descriptive counts over 7 mice per sex × diet arm against a background
distribution, not a test, and the section says so.

## Panels not promoted

`figure_6.R` also writes `Fig6B`, `Fig6C`, `Fig6D` and `Fig6E` (PDF, plus an SVG
for 6E) into `FCGL_ROOT/figure_panels`, which is outside the repository and
untracked; commit `2a2e638` deliberately stopped a verification run from
overwriting that folder, and nothing in the repository reads those five files.
They were rendered into the shadow and compared by `pdftotext` rather than
promoted. All five differ from the 1 December copies still in that folder:

- **Fig6B** prints the corrected corner counts, ♀ 28 / ♂ 221 against ♀ 39 /
  ♂ 228, and labels a different three species per direction.
- **Fig6D** is an 18-class tile grid in two columns of 9, against 20 in two of
  10. The deduplication folded FAHFA into FA (55 → 70 species) and left LPI
  below the five-species minimum, so both drop out as rows. Other class counts:
  TG 295 → 248, PC 146 → 108, PE 136 → 98, CL 70 → 59, LPC 43 → 32, PI 44 → 43,
  SM 54 → 37.
- **Fig6C** and **Fig6E** keep their content but move labels and, for 6E,
  exchange some of the displayed species and correlation pairs.

The manuscript's Figure 6 panels are drawn by
`scripts/core/cf453_revised_figure6_plots.R` into
`results/figure_panels/Figure6/`, and are not affected by this.
