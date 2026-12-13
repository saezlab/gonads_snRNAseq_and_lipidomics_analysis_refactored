# XYT-WT mice included in Workflow 08 and the S5C markers

- **Found:** 2026-12-09.
- **Fixed in:** `d5f8bd9` ("Use only the 43 FCG mice in Workflow 08 and for the S5C markers").
- **Present on `main`:** Workflow 08 yes, up to and including `38db275`. The S5C
  marker table was computed outside this repository in `figure_s5.R`.

## What was wrong

The study design uses the 43 FCG mice (21 with ovaries, 22 with testes) for
every primary analysis. The five XYT-WT males are reserved for the XYT versus
XYT-WT comparison (Figure S1E). Joint preprocessing (QC, clustering, doublet
calling, annotation, UMAP) on all 48 mice is intended and was not changed.

Two primary analyses still used all 48 mice:

- **Workflow 08 (lipid variance)** split all 48 lipid samples by gonad, so the
  five XYT-WT males were counted as gonadal males (testes n = 27 instead of 22).
- **Figure S5C markers**: `FindAllMarkers` ran on all 466,412 nuclei, including
  the XYT-WT mice.

## Effect of the fix

Workflow 08, rerun on the 43 mice:

| quantity | 48 mice (before) | 43 mice (after) |
|---|---|---|
| mean CV difference, testes − ovaries (points) | −0.157 | −0.301 |
| paired Wilcoxon p | 2.2e-07 | < 2.2e-16 |
| lipids at FDR < 0.05 | 2: FA(15:2), SHexCer(34:2;O2) | 2: FA(15:2), ST(27:0;O;S) |
| class level, paired t p | 0.086 | 0.040 |
| class level, Wilcoxon p | 0.41 | 0.15 |

Both significant lipids are more variable in ovaries, before and after.

S5C: the 43-mouse table selects the same 25 genes (710 candidates, previously
706). Only the order of Nrxn1, Nr1h5 and Bmp5 among the stellate-cell markers
changes. The other seven atlas panels are byte-identical.

## Fix and checks

`load_metadata(exclude_wt = TRUE)` in Workflow 08. The run now stops unless it
has 43 mice (21 ovaries, 22 testes) and no XYT-WT. The S5C markers are
recomputed in `00b_fcg_nucleus_exports.R` with the settings of `figure_s5.R`.
The executed all-nuclei table is kept as the reference, and `marker_check.csv`
compares the two. `--check-executed-markers` reproduces the executed table to
4e-14. Prior output bytes are recorded in `result_layout_20261120.csv`, and the
export run is hashed in `docs/provenance/fcg_nucleus_exports_20261209.csv`.

## Note for other consumers

`load_metadata()` still defaults to `exclude_wt = FALSE`. Any new primary
analysis must restrict to the 43 FCG mice explicitly.
