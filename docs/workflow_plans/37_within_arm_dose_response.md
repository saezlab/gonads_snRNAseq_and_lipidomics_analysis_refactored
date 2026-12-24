# Workflow 37 — Within-arm dose-response on knockdown depth (revision control, Task 3)

## What it answers

If a knockdown's lipid change is caused by the loss of its target, deeper
knockdown in a given well should give a larger lipid change in that well. The
reviewer asks for that test. This workflow runs it on the only cohort that can
carry it, reports every model it fitted, and states plainly that the answer is
negative.

It changes no manuscript panel and no supplementary table.

## Why CSB334 only

The test needs RNA and lipids measured in **the same wells**. CSB334 is the only
round where they are: 24 wells, six arms (Neg2, Cers6, Elovl3, Elovl6, Scd1,
Sgms1), four wells each, with both salmon gene counts and the 744-lipid panel.
The March and April rounds ran RNA and lipidomics on different plates, so no
well-level pairing exists there. Those rounds are left out rather than
approximated with an arm-level average, which would answer a different question.

## Running it

From the repository root:

```
Rscript scripts/workflows/37_within_arm_dose_response.R \
  --output=results/revision_controls/task03_within_arm_dose_response
```

## The prespecified pairings

Four, taken from the repository's own enzyme chain tests
(`scripts/core/validation_enzyme_kd.R`), not constructed here:

| Arm | Lipid set | In set |
|---|---|---|
| Cers6 | C16:0 N-acyl sphingolipids, against other N-acyl-resolved sphingolipids | 10 |
| Sgms1 | SM, against all other lipids | 48 |
| Scd1 | 16:1/18:1 chain-resolved glycerolipids, against other chain-resolved glycerolipids | 304 |
| Elovl1 arm (siElovl3) | C22-C26 species, against other chain-resolved species | 263 |

**Elovl6 is deliberately absent.** It has no prespecified lipid set in the
repository or in the task brief, and choosing one after seeing the data would
break the ground rule that the plan is fixed first.

## The models

Per arm: `primary_block_adjusted` (the arm's 8 wells, plate block adjusted),
`no_block` (the same 8 wells), and `within_arm_only` (the 4 knockdown wells
alone). Pooled: a random-intercept model over all wells, the same with arm as a
fixed effect, a fixed-effect model over treated wells only, and a
DerSimonian-Laird meta-analysis of the four within-arm slopes.

The distinction that decides the task: the 8-well models include the arm's own
Neg2 controls, so their slope is the knockdown-versus-control contrast
re-expressed on a CPM axis. Only the treated-well models are within-arm
quantities. The script labels them that way in its output and its header.

## Decision rule, fixed before any result

A dose-response is present if the slope runs in the direction the knockdown
predicts **and** its 95% interval excludes zero in the within-arm models.

## Result

Negative. Within-arm knockdown depth varies 5 to 30 times less than the
knockdown effect itself, every within-arm slope reverses sign, and none is
distinguishable from zero. The two pooled within-arm estimates disagree with
each other on the same 16 wells. The Task 3 section of
`results/revision_controls/REPORT.md` gives every estimate with its interval.

## Outputs

`set_definitions.csv`, `target_expression.csv`, `well_level_data.csv`,
`dose_response_per_arm.csv`, `dose_response_pooled.csv`, `all_statistics.csv`,
`Task3_dose_response.pdf`, `input_inventory.csv`, `sessionInfo.txt`.
