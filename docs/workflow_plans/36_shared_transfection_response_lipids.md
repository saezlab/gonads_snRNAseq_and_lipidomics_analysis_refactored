# Workflow 36 — The shared transfection response on the lipid side (revision control, Task 2)

## What it answers

Table S20 removed the shared transfection response from the **transcript** side
of the knockdown experiments. The lipid side has had no equivalent, so every
lipid conclusion drawn from a knockdown arm still rests on a readout that could
be dominated by "this well was transfected" rather than by "this gene was
knocked down". This workflow measures that shared structure, removes it two
different ways, and re-runs the whole of Workflow 35 on each residualised
readout under the same decision rule.

It changes no manuscript panel and no supplementary table.

## Running it

From the repository root:

```
Rscript scripts/workflows/36_shared_transfection_response_lipids.R \
  --output=results/revision_controls/task02_shared_transfection_response \
  --permutations=10000 --seed=20261219
```

## The two readouts

Both are tracked and neither is recomputed here:

| Matrix | Shape | Source |
|---|---|---|
| Round 2 | 554 lipids x 5 knockdowns | `knockdown_t_table.csv`, the readout Workflow 35 and Figures 4G/5G use |
| Five-enzyme panel | 758 lipids x 5 siRNAs | `TableS15_enzyme_knockdown_lipid_effects.csv`, column `t`, the readout Figures 3G and S13A use |

The five-enzyme panel was 744 lipids when this task was fixed and run
(19-20 December 2026) and again on 23 December. It became 758 on 24 December,
when Workflow 49 stopped merging BMP into the PG of the same formula
(`docs/corrections/2026-12-24_bmp_merged_into_pg.md`). The rules did not change;
the workflow was re-run on the larger matrix and the results below are that run.

## (a) How much structure is shared

Pearson r between every pair of arms across lipids, the mean off-diagonal
entry, and the share of total variance on PC1 of the column-centred matrix,
for both matrices.

## (b) Two residualisations, reported side by side

- **PC1**: subtract the rank-1 reconstruction, removing the single strongest
  shared direction whatever it is.
- **mean**: regress each arm on the across-arm mean with an intercept and keep
  the residual, removing exactly the component common to all five arms.

Neither is obviously the right one, so both are reported beside the raw score.
Where they disagree, the disagreement is the result.

Every ULM score of Workflow 35 is then recomputed on each readout — the 5 x 769
global matrix, the 5 x 173 zonal matrix and the 5 x 5 design matrix — with the
same ULM, the same double-centring and the same permutation null. Only the
readout changes. The permutation is applied to the residualised matrix, so the
null is a null for the residualised statistic.

## (c) The prespecified chain tests

Rebuilt with the repository's own definitions (`ekd_chains` and `ekd_tests` in
`scripts/core/validation_enzyme_kd.R`): a two-sided Wilcoxon rank-sum test of
each set against its reference set, on each of the three readouts.

**On the count.** The task brief asks for "the three prespecified set tests".
The repository records **four** prespecified (siRNA, test) pairs: Cers6 to C16:0
N-acyl sphingolipids, Sgms1 to SM, Sgms1 to C16:0 N-acyl sphingolipids (a
prespecified negative control, published p = 0.581) and Scd1 to 16:1/18:1
glycerolipids. All four are reported, and the discrepancy is flagged rather than
resolved by dropping one.

## Decision rules, fixed before any result

**(b)** Identical to Workflow 35, so raw and residualised are judged by the same
standard: an arm is gene-specific if its own-gene double-centred residual has a
one-sided negative permutation p < 0.05 after Benjamini-Hochberg across the five
design arms. An arm *survives* the correction if it meets that rule on the
residualised readout. All three verdicts are reported for all five arms.

**(c)** A test survives if, on the residualised t, p < 0.05 **and** the set
median stays on the same side of the reference median as in the published test.

## Verification

The closed-form ULM is checked against every tracked decoupleR score before
anything else runs (865 zonal and 3,845 global values), and the raw chain tests
must reproduce the tracked p values. A difference above the tolerance stops the
run.

## Outputs

`reproduction_check.csv`, `input_inventory.csv`, `round2_arm_correlations.csv`,
`round2_pca.csv`, `enzyme_arm_correlations.csv`, `enzyme_pca.csv`,
`scores_global_long.csv`, `scores_zonal_long.csv`, `scores_5x5_design.csv`,
`own_gene_specificity_readouts.csv`, `prespecified_tests_readouts.csv`,
`all_statistics.csv`, `Task2_shared_structure.pdf`,
`Task2_ulm_raw_vs_residual.pdf`, `Task2_prespecified_tests.pdf`,
`sessionInfo.txt`.
