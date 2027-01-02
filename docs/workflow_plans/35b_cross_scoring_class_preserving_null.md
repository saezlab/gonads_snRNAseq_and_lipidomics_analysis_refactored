# Workflow 35b — Class-preserving permutation null for Workflow 35

## What it answers

[Workflow 35](35_knockdown_network_cross_scoring.md) tests each round-2
knockdown's own-gene cross-score against a null built by permuting lipid
labels freely. Lipids of the same class move together — in the in vivo
correlation vector that supplies the ULM weights and in the knockdown
*t* vector that supplies the readout — so a free permutation breaks a real
dependency. If breaking it narrowed the null, the reported one-sided
*p* values would be anti-conservative and the Task 1 conclusion would rest on
the choice of null.

This workflow repeats the same test with the permutation restricted to within
lipid class and reports the two nulls side by side, so that the question is
settled by a number rather than an argument.

It changes no manuscript panel, no supplementary table and none of Workflow
35's outputs. It writes one file beside them.

## Running it

From the repository root:

```
Rscript scripts/workflows/35b_cross_scoring_class_preserving_null.R \
  --output=results/revision_controls/task01_knockdown_cross_scoring \
  --permutations=10000 --seed=20261219
```

The point estimates are Workflow 35's, unchanged — only the null is redrawn —
so a smaller `--permutations` changes nothing but the resolution of the
permutation *p*.

## How the class-preserving null is built

Lipid class is the token before `(` in the lipid ID, so `PI(36:2)` is `PI`
and `SM(18:1;O2/16:0)` is `SM`. The 554 measured lipids fall into 24 classes.
A draw permutes lipids only within their own class; the seven singleton classes
are therefore fixed points, which is the conservative behaviour.

Everything else follows Workflow 35: one relabelling is applied to all five
knockdowns at once, the full matrix is recomputed and double-centred inside
every draw, and the statistic is the own-gene residual of the design 5 × 5.

## Result (10,000 draws, seed 20261219)

| Gene | Own residual | Free null sd | Class null sd | sd ratio | q free | q class | Same verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Cyp2b9 | −0.715 | 0.545 | 0.463 | 0.85 | 0.124 | 0.199 | yes |
| Cyp2c38 | −2.418 | 0.549 | 0.459 | 0.83 | 2.5e−4 | 2.5e−4 | yes |
| Cyp2d9 | −2.073 | 0.670 | 0.524 | 0.78 | 2.0e−3 | 1.5e−2 | yes |
| Mtmr11 | −3.115 | 0.457 | 0.298 | 0.65 | 2.5e−4 | 2.5e−4 | yes |
| Sult3a1 | +0.406 | 0.890 | 0.646 | 0.73 | 0.676 | 0.671 | yes |

The class-preserving null is **narrower** than the free one in every arm
(sd ratio 0.65–0.85). The free permutation of Workflow 35 is therefore the
conservative choice, not the anti-conservative one that the concern
anticipated. All five verdicts are unchanged at α = 0.05. The largest move is
Cyp2d9, whose BH *q* goes from 0.0020 to 0.0147 and still passes.

Because the free null is the conservative one, the *p* values reported in the
Task 1 section of `results/revision_controls/REPORT.md` stay those of
Workflow 35; this file is the sensitivity analysis behind that choice.

## Inputs and output

Inputs are Workflow 35's, unchanged — the knockdown *t* table, the global and
the four zonal gene–lipid networks, the 173 selected zonation genes, and the
two tracked decoupleR score tables used for the reproduction check.

Output: `sensitivity_class_preserving_null.csv` in `--output`, one row per
design gene, with the columns shown above plus `n_permutations`.
