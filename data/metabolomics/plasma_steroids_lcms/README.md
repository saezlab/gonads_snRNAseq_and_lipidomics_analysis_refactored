# Plasma steroids, LC-MS/MS

Targeted plasma steroid panels run by the EMBL Metabolomics Core (Bernhard Drotleff,
Heidelberg) on four of the study's mouse cohorts, 2023 to 2025. `raw/` holds the delivered
workbooks exactly as received; `scripts/workflows/58_plasma_steroid_extraction.py` is the
only script that reads them, and the three tracked tables beside this file are what every
other script, figure, table and manuscript sentence uses.

## The workbooks

| file | cohort | animals | analytes |
| --- | --- | --- | --- |
| `20230521_James_Steroids_Plasma_1_JC.xlsx` | FCG, run 1 | 63 | androstenedione, corticosterone, DHT, progesterone, hydroxyprogesterone, testosterone |
| `20230521_James_Steroids_Plasma_1.xlsx` | FCG, run 1 | 63 | the same file before re-saving — see below |
| `20230525_James_Steroids_Plasma_2_JC.xlsx` | FCG, run 2 | 63 | the six above plus estradiol, estrone, estriol |
| `20231124_James_Steroids_Plasma_JC.xlsx` | CF453, standard / Western diet | 28 | androstenedione, corticosterone, DHT, testosterone, progesterone, estradiol, estrone |
| `20240716_EMBL_James_Steroids_Plasma.xlsx` | CF459 | 20 | androstenedione, corticosterone, DHT, testosterone, progesterone, estradiol |
| `20250727_EMBL_James_Steroids_Plasma_JPC.xlsx` | CSB177, gonadectomy / hormone replacement (GDXHR) | 44 | corticosterone, DHT, testosterone, progesterone, estradiol, estrone |

Each workbook has one sheet per analyte plus `Info` (the LC-MS protocol),
`Internal Standards` (the isotope-labelled standard's peak area per sample) and, in the
2023-05-21 book, `Sequence` (the injection order and, for FCG, each animal's genotype
label). An analyte sheet carries `Sample`, `Area` and `Area Ratio`, and only where that
analyte was calibrated a `Calculated Concentration`. `n.d.` means the peak was not
detected.

**The `_JC` and `_JPC` suffixes.** Only one unsuffixed/suffixed pair exists, the
2023-05-21 FCG run. Workflow 58 compares the two **cell by cell on every run**: all 6,881
compared cells of all nine sheets agree, and only the formatting differs. The `_JC` copy is
the one used and the unsuffixed original is kept so that the claim can be rechecked. The
other four workbooks were delivered in a single version each, so there is nothing to
compare them against and nothing is implied about them.

CF459 left the paper on 22 December 2026. Its workbook is kept and extracted for the
record; no analysis reads it.

## Three things every consumer has to know

1. **The GDXHR run carries no external calibration.** Its sheets have no
   `Calculated Concentration` column at all, so **every GDXHR value is a peak-area ratio to
   the isotope-labelled internal standard**. Area ratios are comparable *within* that
   cohort and are **not concentrations**: they must never be quoted in ng/mL, and they must
   never be compared in absolute terms with the FCG or CF453 runs, which are calibrated.
   The basis of every analyte of every workbook is recorded in
   `plasma_steroid_workbooks.csv`, and it is mixed even within a workbook — FCG
   corticosterone, for instance, is an area ratio while FCG testosterone is ng/mL.
2. **Hydroxyprogesterone is empty in every workbook.** No animal in any run has a value.
   It was never measured in practice, whatever the presence of the sheet suggests. It is
   kept in the long table, fully censored, so that its absence is visible rather than
   silently dropped.
3. **No limit of detection is reported anywhere.** The workbooks say only
   `n.d. = not detected`. Any analysis that needs a limit has to infer one; Workflow 59
   takes the lowest detected peak area of the analyte, which is an upper bound on the true
   limit, and says so.

## The tracked tables

| file | what it is |
| --- | --- |
| `steroids_per_mouse_long.csv` | one row per animal x analyte across FCG, CF453, CF459 and GDXHR: the value, the basis it is on, whether it was a non-detect, and for FCG the workbook's own genotype label. The two FCG runs both appear, because they are two measurements; they agree exactly in all 241 shared numeric cells and no cell is detected in one and not the other, so a consumer may take either. |
| `gdxhr_steroids_area_ratio.csv` | the GDXHR rows with what a censored analysis needs and the long table cannot carry: the raw peak area, the internal standard's area, the per-analyte detection limit in area units and the resulting per-animal limit in ratio units, joined to the cohort roster so that arm, sex, pump and recorded pump status travel with every row. |
| `plasma_steroid_workbooks.csv` | the inventory: workbook, cohort, sheet, value basis, internal standard, animals and detections, QC coefficients of variation, and the sha256 of each workbook. |

Rebuild with `python3 scripts/workflows/58_plasma_steroid_extraction.py`; check with
`--check`, which fails if a tracked table would change. `tests/test_plasma_steroids.R`
asserts the row counts, the detection counts and the GDXHR exclusion set.

## Deposit

These are targeted LC-MS/MS plasma measurements, not the untargeted lipidomics, and they
are not part of any MetaboLights submission made so far. Whether they are deposited, and
where, is open — see `docs/corrections/README.md` for the open points.
