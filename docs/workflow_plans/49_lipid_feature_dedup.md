# Workflow 49 · One row per lipid in every lipidomics experiment

Every lipid analysis reads its input from `data/lipidomics/<experiment>/`.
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
2. they have the same molecular formula and co-elute, although their names
   differ:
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
| *Pnpla3* knockout liver | 859 |
| CSB336, CSB334, CSB335 hepatocytes | 847, 798, 710 |
| XX versus XO liver | 798 |
| Sorted hepatocytes | 797 |
| April and March 2025 transfections | 577, 396 |

In the FCG livers, 82 of the merges in the analysed classes are between
adducts of one ion mode and the rest are between modes.

## Outputs

`<experiment>_lipids.csv` (one row per lipid), `<experiment>_feature_ledger.csv`
(every export row and its fate, so each merge can be traced) and
`lipid_feature_dedup_summary.csv`. `--promote` copies them into
`data/lipidomics/`.

## Checks

- An independent implementation without shared code keeps the same lipids in
  all 13 experiments.
- Tolerances from 0.03 to 0.10 min change the number of lipids by at most
  about 1.5%.
- The workflow stops on an "Others" annotation that has not been reviewed.
