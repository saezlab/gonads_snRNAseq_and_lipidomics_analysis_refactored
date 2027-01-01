# Workflow 58 · The plasma steroid workbooks, turned into tracked tables

Six LC-MS/MS workbooks from the EMBL Metabolomics Core sit in
`data/metabolomics/plasma_steroids_lcms/raw`.
[Workflow 58](../../scripts/workflows/58_plasma_steroid_extraction.py) is the only script in
the repository that reads an `.xlsx` steroid file; every steroid number elsewhere comes from
the three tables it writes. `data/metabolomics/plasma_steroids_lcms/README.md` describes the
cohorts and the workbooks. Until 2 January 2027 the workbooks existed only in scratch space
and no steroid analysis was reproducible from the repository at all.

## Method

- **Sheets.** One per analyte, plus `Info`, `Internal Standards` and (2023-05-21 only)
  `Sequence`. The header row is the one carrying `Sample`; `Calculated Concentration` is
  read where the analyte was calibrated, `Area Ratio` otherwise, and the basis is recorded
  per analyte rather than assumed per workbook — it is mixed even within a workbook.
- **Animals.** A sample-name pattern per cohort (`^CSB177_\d+$` and so on) separates animals
  from blanks, QCs and calibrants.
- **Non-detects.** `n.d.`, `N/A`, `#VALUE!`, `n.a.`, an empty cell, and `< 0` — which occurs
  once, in the 2023-05-25 estriol sheet, where a calibrated concentration came out below the
  lowest standard. Any other text stops the run rather than being coerced.
- **The duplicate pair.** `20230521_..._1.xlsx` and `20230521_..._1_JC.xlsx` are compared
  cell by cell **on every run**, and the result is printed: identical in 6,881 compared cells
  across nine sheets. The `_JC` copy is used. No other workbook has a second version, so
  nothing is claimed about the rest.
- **Detection limits.** The workbooks report none. For the GDXHR table the limit is taken as
  the lowest detected peak **area** of the analyte, an upper bound on the true one; since the
  analysed quantity is a ratio to the internal standard, the limit in ratio units is
  per animal, `DL_area / IS_area_i`.

## Outputs, all tracked

| file | rows |
| --- | --- |
| `data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv` | 1,525 |
| `data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv` | 264 |
| `data/metabolomics/plasma_steroids_lcms/plasma_steroid_workbooks.csv` | 40 |

Animals: FCG 63, CF453 28, CF459 20, GDXHR 44. Detections by analyte: androstenedione 98,
corticosterone 218, DHT 136, estradiol 136, estriol 56, estrone 133, **hydroxyprogesterone 0**,
progesterone 217, testosterone 209. The two FCG runs agree exactly in all 241 shared numeric
cells and no cell is detected in one and not the other.

`--check` rebuilds everything in memory and exits non-zero if a tracked table would change.
`tests/test_plasma_steroids.R` asserts the counts above.

## Vulnerabilities

- **Hydroxyprogesterone is empty everywhere.** Kept, fully censored, so that the absence is
  visible. A future workbook with real values would change the detection counts and the test
  would say so.
- **The basis is mixed.** Nothing may compare a GDXHR area ratio with an FCG ng/mL value, and
  nothing may quote a GDXHR value as a concentration. The basis column is the guard; there is
  no unit conversion anywhere and there cannot be one, because the GDXHR run was never
  calibrated.
- **The detection limit is inferred.** It is the lowest detected area, not a measured limit.
  Workflow 59 carries a `--half-limit` sensitivity for exactly this reason.
- **CF459 is extracted but unused.** That cohort left the paper on 22 December 2026. If it
  ever returns, the rows are here; nothing reads them today.
