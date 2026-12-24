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
| `enzyme_kd_csb334_exp2_20261111` | 798 | 812 |
| `lipid_treatment_csb335_exp3_20261113` | 710 | 722 |
| `enzyme_kd_csb336_exp4_20261119` | 847 | 851 |
| `sorted_hepatocytes_exp1_20261106` | 797 | 807 |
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

One bookkeeping column moves in every run, including the six whose tables do not
change, because the anchor set is now narrowed: `cross_mode_offset_pairs` in
`lipid_feature_dedup_summary.csv` goes 385 to 370 for the FCG liver, 291 to 278
for CF453, 300 to 265 for the *Cyp2c38* knockout, 241 to 218 for the hormone
cohort, 239 to 229 for the *Pnpla3* knockout and 196 to 192 for the 23 April
round. It is the number of pairs the shift was read from; no lipid, table, panel
or claim uses it.

Guards that moved with the fix: `validation_enzyme_kd.R` 744 to 758,
`validation_lipid_treatment.R` 688 to 700, `csb336_lipidomics_fit.R` 799 to 803.

## What was regenerated

Everything downstream was re-run on the repaired tables and promoted, in the
commits that follow this note on the same branch. Each workflow was first run
from the pre-repair tree and checked against the published result, so that every
move below is the repair and nothing else: Workflow 07 (both modes), Workflow 19
(`--cohort=assays --panels=S3B`), Workflow 37 and Workflow 38 reproduce their
published tables **byte for byte** from `efd0c62`, with `FigureS13A`,
`FigureS13B`, `FigureS3B`, `Task3_dose_response.pdf` and `Task4_gate.pdf`
pixel-identical at 150 dpi, and Workflow 50 rebuilds the committed
`lipid_crosswalk.csv` byte for byte.

| what | moved |
|---|---|
| Table S5 | 798 -> 799 rows; no lipid below BH 0.05 either way; 609 matched to the FCG contrast before and after |
| Table S15 | 3,720 -> 3,790 rows; 744 -> 758 lipids per arm; BH < 0.05 per arm 338-567 -> 348-579 |
| Table S19 | all ten knockdown scores shift in the second decimal (155 -> 161 and 265 -> 273 matched lipids); none changes sign or crosses BH 0.05 |
| Table S30 | two legends only, Figure S16A 799 -> 803 lipids and Figure S21E 125 -> 126 ions; `TableS30_discrepancies.csv` byte-identical |
| Table S31 | 4,128 -> 4,200 rows; 688 -> 700 lipids per arm |
| Figure S13A | 445 -> 458 matched lipids; Scd1 rho -0.23 -> -0.22, Elovl6 +0.19 -> +0.20 |
| Figure S16A | gains a fifteenth class, **BMP** |
| Figure S21D | 38 of 107 genes (p 0.46) -> 37 of 107 (p 0.371) |
| Figure S21E | 125 -> 126 ions; rho 0.23 (p 0.009) -> 0.24 (p 0.0076); the ten concordant species unchanged |
| Figure S2B, S3B, S13B, S16C | redrawn; S3B's matched lipids 369 -> 368 |
| Figure S17C | **pixel-identical**, so it was not re-committed |
| B6 against F1 | 221 of 310 (p 0.135) -> 222 of 310 (p 0.131); `gap_sex.csv` byte-identical, so Figure 6G does not move |
| revision controls | Task 3's meta-analysis -0.139 (p 0.016) -> -0.086 (p 0.24), a prespecified negative before and after; Task 4's Cyp2c38 -4.96 -> -5.07 with its gate verdict unchanged |

**No panel changed its file name or its page size**, so every Illustrator link
updates in place. `FigureS16A.pdf` is 510 x 215 pt before and after even though
it now draws a fifteenth class.

`scripts/workflows/34_chain_length_cohorts.R` holds `xo_species = 799L`,
promoted in the same commit as the regenerated `TableS5.csv`. Workflow 34 itself
writes only to `results/runs/`, so it promotes nothing; all of its guards pass.

Two things are **not** done:

- `results/figure_panels/full_supp_figures/` still assembles the pre-repair S2,
  S3, S13, S16 and S21 panels, and `assembly.csv` still holds their old source
  hashes. Rebuilding needs pypdf 5.4.0 (`envs/python_figure_reports.txt`), which
  is not installed; the pin's own comment records that pypdf 7.x cannot assemble
  these pages at all. `results/figure_panels/panel_manifest.csv` IS up to date:
  all 155 rows hash to their file. These are layout proofs, not the artwork.
- The manuscript still says "463 of 744" where the table now gives 473 of 758,
  along with the other figures above. The Google Docs were not touched.
- Revision controls Task 2 (Workflow 36) and Task 48 (Workflow 48) were still
  re-running when this note was written. Neither writes a manuscript panel or a
  supplementary table. Their logs already give Workflow 36's two headline
  numbers, mean off-diagonal r 0.445 -> 0.450 and PC1 55.3% -> 55.7%, and
  Workflow 48's structural answers unchanged (set size 325 lipids, pairwise
  Jaccard 1.000, 5.7 effectively independent networks of 173).

## How the shift is anchored, and why a list of one class is not enough

Blocking BMP/PG alone leaves the estimator contaminated by every isomer pair
nobody has written down. With that block and nothing else, five PI features of
`sorted_hepatocytes_exp1_20261106` were still merged into a chain-resolved PI
about 0.14 min away, against a same-annotation shift of -0.066 min for that run.

Anchoring the estimate on same-annotation pairs *alone* does not fix it and is
worse elsewhere: in CSB335, CSB336 and the sorted hepatocytes the
same-annotation pairs in the 5-7.5 min window are themselves dominated by `SL`
annotations whose two peaks are 0.15-0.19 min apart, and that variant loses 2, 3
and 7 BMP species respectively.

What is in the code (`ANCHOR_TOL_MIN`, approved by James on 24 December 2026) is
both: the class block, and then the anchor set narrowed to the same-formula
pairs within 0.10 min of the run's GLOBAL same-annotation median. The global
median is well placed even where the local one is not. After it, **no run has a
single cross-mode merge that disagrees with its own same-annotation shift by
more than 0.10 min** (CSB334 21 before the repair, CSB335 13, CSB336 6, each
March round 10, sorted 15; 0 everywhere now). Every count above is identical for
a tolerance of 0.08, 0.09, 0.10, 0.11 or 0.12 min, in all fourteen experiments.
