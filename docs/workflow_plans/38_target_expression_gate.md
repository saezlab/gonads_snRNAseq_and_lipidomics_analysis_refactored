# Workflow 38 — The target-expression gate, applied symmetrically (revision control, Task 4)

## What it answers

The manuscript sets one failed knockdown arm aside because the target was not
expressed in culture. If low culture expression makes an arm uninterpretable, it
has to do so for the arms that succeeded as well. This workflow applies that gate
to every arm at once and recomputes the hit rate among the arms it leaves
standing.

It also closes an audit gap: the reviewer letter quotes round-1 concordance
scores that sat in no tracked file. The round-1 lipidomics **is** tracked, so
this workflow recomputes those scores from first principles instead of quoting
them.

It changes no manuscript panel and no supplementary table.

## Running it

From the repository root:

```
Rscript scripts/workflows/38_target_expression_gate.R \
  --output=results/revision_controls/task04_target_expression_gate [--gate=5]
```

## What is computed

**Concordance** is the matched-lipid ULM of an arm against its own gene's in vivo
lipid set, produced by the same repository function that draws Figures 3F and
S14E (`fig3fg_matched_ulm` in `scripts/core/validation_fig3fg.R`). The
whole-matrix variant that Table S9 reports is computed alongside and written to
its own columns, so the two statistics are never mixed.

The round-1 lipidomics are fitted the way the other rounds were: log2
intensities, limma with one coefficient per siRNA and an additive replicate
block, each siRNA against its round's own lipidomics control. That control is
**luciferase on 19 March**, where no Neg2 lipid wells were run, and Neg2 on
25 March. The RNA side and Table S19's control CPM use Neg2 throughout, as every
other round does.

Which network supplies a gene's set is fixed by the round it was picked for: the
19 March P450s and the April Figure 3 candidates against the global network, the
25 March zonation candidates and the April Figure 5 candidates against the zonal
network of their own context.

## Decision rule, fixed before any result

**Gate**: an arm is interpretable if its control-well CPM is at least 5. The
manuscript's own 0.1 CPM threshold is reported beside it as a sensitivity.
**Hit**: matched-lipid ULM negative with nominal *p* < 0.05.

Neither threshold was revised after the hit rate was seen.

## Verification

Before anything else is reported, the workflow reproduces every tracked round-2
score it can be checked against — the two matched-lipid panel values of Figures
3F and S14E and the five whole-matrix design scores of Workflow 35. A difference
above 1e-8 stops the run. The verified run of 19 December 2026 reproduced all
seven to within 5.3e-15.

## Result

The gate removes five of the seven hits, including both Cyp2c38 arms, and the
one arm the manuscript excludes for non-expression is itself a hit. Control-well
CPM does not predict concordance (Spearman rho = 0.01 across fifteen arms), and
the Cyp2c38 arm carries the lowest off-target burden of any targeting arm in
both rounds. The Task 4 section of `results/revision_controls/REPORT.md` gives
the full tables, including the comparison against the round-1 values quoted in
the reviewer letter, which do not match either statistic recomputed here.

## Outputs

`reproduction_check.csv`, `round1_lipid_fits.csv`, `concordance_scores.csv`,
`round1_versus_letter.csv`, `arm_table.csv`, `gate_summary.csv`,
`expression_comparison.csv`, `expression_versus_concordance.csv`,
`off_target_burden.csv`, `all_statistics.csv`, `Task4_gate.pdf`,
`input_inventory.csv`, `sessionInfo.txt`.

## Off-target burden across every RNAi arm in the paper (added 19 December 2026)

Part (d) originally covered the three 2025 transfections. It now covers all 27
RNA-seq arms, by reusing the tracked genome-wide limma-versus-Neg2 tables of the
two later enzyme cohorts (Tables S20a and S20b) rather than refitting them. The
burden definition is unchanged: a gene is target-specific if it is significant
at FDR < 0.05 and its log2 fold change, after the across-arm shared component of
its own experiment is removed, exceeds 1 in absolute value. The tables are keyed
on `gene_id`; `gene_name` is not unique and keying on it silently drops arms.

Two results follow. The burden is a stable property of each siRNA rather than of
an experiment: the five genes transfected in both round 1 and round 2 keep the
identical rank order of target-specific genes across two independent
transfections (Spearman rho = 1.00), with Cyp2c38 the lowest in both (72 and 96)
and Mtmr11 next (159 and 170). And the shared component is a response to
transfection rather than to targeting: in the 19 March round the strongest
interferon induction came not from any targeting siRNA but from the
non-targeting luciferase control (median log2FC +2.22, against +0.59 to +1.43).

Significance counts depend on replicate number, which differs between
experiments, so counts are comparable within an experiment and the reproducible
ranking is the stronger evidence.
