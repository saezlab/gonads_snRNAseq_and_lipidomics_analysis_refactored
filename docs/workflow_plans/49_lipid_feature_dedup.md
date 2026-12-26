# Workflow 49 · One row per lipid in every lipidomics experiment

Every lipid analysis reads its input from `data/metabolomics/<experiment>/`.
[Workflow 49](../../scripts/workflows/49_lipid_feature_dedup.py) builds one
deduplicated table per experiment from the lipidomics facility's curated
MS-DIAL exports (one per ion mode):

```sh
python3 -I scripts/workflows/49_lipid_feature_dedup.py --output=results/runs/lipid_dedup [--promote]
```

## What belongs to the facility and what this workflow adds

Peak detection, identification, normalisation (mTIC for the FCG livers, TIC
for the others) and every lipid name are the facility's and are not changed.
This workflow only decides which rows are the same lipid. Two rows are one
lipid when either

1. they carry the same annotation (the facility's own rule), or
2. they have the same molecular formula, are not a pair of isomeric lipid
   classes (BMP and PG; `ISOMERIC_CLASS_PAIRS` in the rule), and co-elute,
   although their names differ. The run's own positive-minus-negative shift is
   read only from pairs within `ANCHOR_TOL_MIN` (0.10 min) of the median over
   pairs that carry the same annotation in both modes, which are certainly one
   compound, so that isomers cannot set it:
   - in different ion modes: within 0.05 min after the run's own
     positive-minus-negative shift at that retention time;
   - in the same ion mode but as different adducts, for example `[M+Na]+` and
     `[M+NH4]+`: within 0.05 min. Two rows with the same mode and the same
     adduct are never merged.

The row with the highest mean pooled-QC intensity is kept, with its own values
and its own MS-DIAL name. A name is never taken from a merged partner
(22 December 2026). Internal standards, isotope-labelled and unannotated
features, and two reviewed non-lipids (UDP-GlcNAc and dioctyl phthalate), are
removed. The rule and its calibration are documented in
[lipid_feature_dedup.py](../../scripts/core/lipid_feature_dedup.py).

## Result

| Experiment | Lipids |
| --- | --- |
| FCG liver (`fcg_liver_csb126`) | 1,197; 1,069 after the ontology filter of [Workflow 31](31_fcg_lipid_matrix.md) (`--from-dedup`), previously 1,254 |
| Gonadectomy and hormone replacement (`gdx_hormone_csb177`) | 1,129 |
| *Cyp2c38* knockout liver | 1,120 |
| Standard/Western diet liver (`cf453`) | 1,058 |
| *Pnpla3* heterozygous knockout liver | 859 |
| CSB336, CSB334, CSB335 hepatocytes | 851, 812, 722 |
| XX versus XO liver | 799 |
| Sorted hepatocytes | 807 |
| April and March 2025 transfections | 577, 406 |
| B6 liver at 38 weeks | 1,503 |

Eight of those counts rose on 24 December 2026, when BMP and PG stopped being
merged into each other (CSB336 847, CSB334 798, CSB335 710, XX/XO 798, sorted
797, March 396, B6 1,502 before). BMP and PG are isomers, so they share a
formula; in the smaller runs those pairs were numerous enough near 6 min to
set the positive-minus-negative shift themselves, and 61 BMP species were
deleted as duplicates of their PG. The six runs not listed as changed are
byte-identical before and after.

In the FCG livers, 82 of the merges in the analysed classes are between
adducts of one ion mode and the rest are between modes.

## Outputs

`<experiment>_lipids.csv` (one row per lipid), `<experiment>_feature_ledger.csv`
(every export row and its fate, so each merge can be traced) and
`lipid_feature_dedup_summary.csv`. `--promote` copies them into
`data/metabolomics/`.

## Checks

- An independent implementation without shared code keeps the same lipids in
  all 13 experiments (checked 22 December 2026, before the isomeric classes
  were excluded and before `b6_38wk_liver_csb343` made a fourteenth; the
  exclusion has not been re-checked that way).
- Tolerances from 0.03 to 0.10 min change the number of lipids by at most
  about 1.5% (same date, same caveat).
- Pooled over all fourteen experiments with the isomeric pairs excluded
  (24 December 2026), the deviation of a cross-mode same-formula pair from its
  local shift is under 0.03 min for 3,081 pairs, 0.03-0.05 for 100, 0.05-0.10
  for 75 and 0.12 min or more for 396, so the 0.05 tolerance still sits in the
  trough.
- The workflow stops on an "Others" annotation that has not been reviewed.
