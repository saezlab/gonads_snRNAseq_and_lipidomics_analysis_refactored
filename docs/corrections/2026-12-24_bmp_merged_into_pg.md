# BMP was deleted as a duplicate of the PG with the same formula

- **Found:** 2026-12-24, in the overnight repository audit (section S4, confirmed
  independently by the coordinator and by section A1).
- **Fixed in:** this branch, `scripts/core/lipid_feature_dedup.py`
  (`ISOMERIC_CLASS_PAIRS`), with Workflows 49 and 50 re-run and promoted.
- **Present on `main`:** no. The fault was introduced with the deduplication rule
  on 21 December 2026 and never reached `main`.

## What was wrong

Workflow 49 treats two features as one compound when they share a neutral
molecular formula and co-elute, and it judges "co-elute" against the run's own
positive-minus-negative retention-time shift, estimated as the median difference
of all cross-mode same-formula pairs near that point of the gradient.

BMP and PG are structural isomers: every BMP carries the formula of the PG with
the same total acyl composition. On this column the BMP peak follows the PG by
0.12 to 0.21 min. Near 6 min in the smaller culture runs those pairs were
numerous enough to set the median themselves, so the "shift" the rule learned
there was the PG-to-BMP distance, and the BMP was then deleted as a duplicate of
its PG.

On CSB334 the positive-mode export carries 21 BMP annotations; 8 reached the
lipid table and 13 were folded into the PG of the same acyl composition, at
differences of +0.123 to +0.183 min. The run's real shift is -0.089 min: that is
the median of its 141 same-annotation cross-mode pairs, whose per-class medians
(PC -0.102, Cer -0.089, HexCer -0.088, SM -0.092, PE -0.078, LPC -0.062,
LPE -0.047) are flat across the whole gradient and never exceed +0.10.

The same wrong shift also merged eight PI and PS features whose sum-composition
name sat about +0.15 min from its chain-resolved partner, and failed to merge
seven pairs that are one compound (`SM 32:1;O2` into `SM 18:1;O2/14:0` at
-0.072 min, `LPC 20:0/0:0` into `LPC 20:0` at -0.042 min, and others).

Two things hid it. Names could not catch it, because MS-DIAL names the two peaks
differently and correctly. Correlation across samples could not catch it either,
which is how the rule's calibration passed: BMP is made from PG, so the two
co-vary almost as tightly as one compound reported twice (median Spearman +0.78
over the 76 cross-mode BMP/PG pairs within 0.2 min, against +0.85 over 1,978
same-annotation pairs).

## Effect

Sixty-one BMP species across eight runs. No conclusion of the paper changes.

| Experiment | Lipids before | after |
| --- | --- | --- |
| `enzyme_kd_csb334_exp2_20261111` | 798 | 813 |
| `lipid_treatment_csb335_exp3_20261113` | 710 | 722 |
| `enzyme_kd_csb336_exp4_20261119` | 847 | 852 |
| `sorted_hepatocytes_exp1_20261106` | 797 | 805 |
| `transfections_hepatocytes_20250319` | 396 | 406 |
| `transfections_hepatocytes_20250325` | 396 | 406 |
| `b6_38wk_liver_csb343` | 1,502 | 1,503 |
| `xx_vs_xo_20260619` | 798 | 799 |

**Not affected.** `fcg_liver_csb126` (1,197), `cf453_liver_diet_20260617`
(1,058), `cyp2c38ko_liver_20260609` (1,120), `gdx_hormone_csb177` (1,129),
`pnpla3ko_liver_20250424` (859) and `transfections_hepatocytes_20250423` (577)
are byte-identical in both `_lipids.csv` and `_feature_ledger.csv` before and
after. The FCG lipidome of 1,069 and the CF453 count of 966 do not move, so
Figures 1, 3F, 3G, 5F and 6 do not move. `lipid_crosswalk.csv` changes rows for
the eight runs above and no other.

One bookkeeping column does move in three unaffected runs, because BMP/PG pairs
no longer anchor the shift: `cross_mode_offset_pairs` in
`lipid_feature_dedup_summary.csv` goes 291 to 290 for CF453, 300 to 295 for the
*Cyp2c38* knockout and 241 to 240 for the hormone cohort. Nothing reads it.

Guards that moved with the fix: `validation_enzyme_kd.R` 744 to 759,
`validation_lipid_treatment.R` 688 to 700, `csb336_lipidomics_fit.R` 799 to 804.

## Still to do

The published tables and panels of the eight runs have **not** been regenerated
in this note's commit. Until they are:

- `scripts/workflows/34_chain_length_cohorts.R` keeps `xo_species = 798L`, which
  matches the committed `TableS5.csv`; it must become `799L` in the same commit
  that promotes the regenerated table.
- Workflow 07 (`--enzyme-kd-only`, `--lipid-treatment-only`), Workflow 19
  (`--cohort=xo`, `sorted`, `assays`, `sirna`), Workflows 34, 36, 37, 38, 48 and
  the CSB336 reports still ship the 11-21 December runs on the pre-repair input.
  The numbers a fresh Workflow 07 run gives are recorded in
  `docs/workflow_plans/07_validation_experiments.md`.
- Panels that will change when those runs are promoted: S2B, S3B, S13A, S13B,
  S16A, S16C, S21D, S21E, and Tables S5, S15, S19 and S31.

## What the fix does not do

The shift is still estimated from same-formula pairs, with only the known
isomeric classes removed. In `sorted_hepatocytes_exp1_20261106` five PI features
are still merged into a chain-resolved PI about 0.14 min away, against a
same-annotation shift of -0.066 min for that run; every other experiment has
none left. Anchoring the estimate on same-annotation pairs alone does **not**
fix this and makes things worse elsewhere: in CSB335, CSB336 and the sorted
hepatocytes the same-annotation pairs in the 5-7.5 min window are themselves
dominated by `SL` annotations whose two peaks are 0.15-0.19 min apart, so that
variant still loses 2, 3 and 7 BMP species respectively. A robust variant that
keeps only the same-formula pairs within 0.10 min of the global same-annotation
median does clear the five, and leaves all six unaffected runs byte-identical,
but it moves three counts the 24 December record does not carry (CSB334 813 to
812, CSB336 852 to 851, sorted 805 to 807) and was therefore not applied.
