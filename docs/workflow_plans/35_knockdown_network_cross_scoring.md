# Workflow 35 — Knockdown × network cross-scoring (revision control, Task 1)

## What it answers

The Results concede that the Mtmr11 lipid response is not unique to the MTMR11
network. This workflow turns that concession into numbers: it scores every one
of the five round-2 knockdowns against every in vivo gene–lipid set the paper
defines, removes the two marginal effects that make any such matrix look
structured — "this knockdown moves a lot of lipids" and "this network is easy
to move" — and asks whether what is left on the diagonal is larger than the
off-diagonal of the same row.

It changes no manuscript panel and no supplementary table. Its outputs are
revision controls: `results/revision_controls/task01_knockdown_cross_scoring/`
and the Task 1 section of `results/revision_controls/REPORT.md`.

## Running it

From the repository root:

```
Rscript scripts/workflows/35_knockdown_network_cross_scoring.R \
  --output=results/revision_controls/task01_knockdown_cross_scoring \
  --permutations=10000 --seed=20261219
```

About 18 minutes, dominated by the permutations. `--permutations=200` gives
identical point estimates and a coarser permutation p in about 20 seconds.

## The ULM, exactly as the paper computes it

The paper's score is `decoupleR::run_ulm` with `.mor` set to the in vivo
gene–lipid Pearson *r*, run on the 554-lipid knockdown limma *t* matrix
(`scripts/core/validation_fig3fg.R`, `scripts/core/validation_global.R`).
decoupleR fits the readout on the weight vector across **every feature of the
matrix**, with weight 0 for lipids outside the set, and reports the slope's
*t* value.

This workflow reimplements that in closed form so that 10,000 permutations are
affordable, and refuses to continue unless it reproduces both tracked decoupleR
tables. On the 19 December 2026 run: 865 zonal scores, maximum absolute
difference 6.0 × 10⁻¹⁴; 3,845 global scores, 9.8 × 10⁻¹⁵.

**Two ULM variants exist in the repository and must not be mixed.** Restricting
the fit to the matched lipids instead of the whole matrix gives a different
number — for the Mtmr11 set under the Cyp2d9 knockdown, −8.31 rather than
−7.66. The matched-lipid variant is what Figures 3F–G report (Cyp2c38 −4.27,
Cyp2d9 −0.366); the whole-matrix variant is what the saved validation score
tables carry (−4.00, −0.46). Both are correct for what they are.

## Two networks, because the round-2 experiment follows up both

The round-2 round was designed against **both** the Figure 3 network and the
Figure 5 network, and the repository records which gene came from which
([07_validation_experiments.md](07_validation_experiments.md), "Method and
interpretation contracts"):

> Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive candidates are
> Sult3a1/Mtmr11 when available.

| Network | Nominated | Genes in network | Lipids per set | In the knockdown table |
|---|---|---|---|---|
| Global, **Figure 3** | Cyp2b9, Cyp2c38, Cyp2d9 | 766 | 706 | 210 |
| Zonal, **Figure 5**, per gonad × zone context | Mtmr11, Sult3a1 | 173 | 1,067 | 325 |

Every knockdown is scored against every gene set in **both** networks. The
**design matrix** takes each column from the network that nominated that gene,
so its diagonal is complete: five genes, five own-gene cells.

Cyp2b9 also has a zonal set (Ovaries periportal). That arm is reported as
**off-design** and is excluded from the BH family, because adding an arm the
experiment was not designed around would change the other genes' q values.

Each of the 173 selected zonal genes carries its complete 1,067-lipid
correlation vector in its own context network (`cormat_<context>_full_SIF.csv`);
the other nodes in those files are thresholded partners. Context counts come
from `TableS13_selected_zonation_genes.csv`: Testes pericentral 93, Testes
periportal 39, Ovaries periportal 24, Ovaries pericentral 17.

## Double-centring and the null

The same formula

```
S_resid[k, g] = S[k, g] − rowmean(k) − colmean(g) + grandmean
```

is applied twice, for two different questions.

1. **Within the 5 × 5 design matrix**, which is what the task asks to print.
   With four off-diagonal entries per row this is a description, not a test.
2. **Within each gene's design-network background** (769 or 173 columns), which
   is where z, rank and the permutation p come from.

The null is 10,000 draws. **Each draw applies one permutation of the lipid
labels to the whole knockdown t matrix** — all five knockdowns share the
permutation — so the between-knockdown correlation, which is the shared
transfection response, is preserved and only the gene–lipid pairing is broken.
The full matrix is recomputed and double-centred inside every draw, so the null
is a null for the residual, not for the raw score.

This workflow therefore tests gene–lipid pairing. It does **not** test
independence of the arms; that is the separate shared-response control.

## Decision rule

Fixed before the permutation null was run, from the paper's own validation
claim that a knockdown reverses its gene's in vivo lipid associations
(Figure 3F Cyp2d9 −0.37, Figure 3G Cyp2c38 −4.27, Figure 5F Mtmr11 −6.79 are
all stated as negative):

> A gene–lipid link counts as gene-specific if its own-gene double-centred
> residual has one-sided **negative** permutation p < 0.05 after
> Benjamini–Hochberg across the **five design arms**.

The off-design Cyp2b9 zonal arm is reported but kept out of the BH family.
Two-sided p is reported alongside but is not the criterion.

## Result of the verified run

Three of the five design arms pass: Cyp2c38 (Figure 3, residual −2.42,
q = 2.5 × 10⁻⁴), Mtmr11 (Figure 5, −3.11, q = 2.5 × 10⁻⁴) and Cyp2d9
(Figure 3, −2.07, q = 2.0 × 10⁻³). Cyp2b9 fails (q = 0.119) and Sult3a1 fails
(q = 0.676). The off-design Cyp2b9 zonal arm is p = 0.600, excluded from BH.

In the 5 × 5 design matrix, **only Cyp2c38 is the most negative cell in both its
row and its column**. Cyp2d9 wins its column but not its row, Mtmr11 wins its
row but not its column — the Cyp2d9 knockdown hits the Mtmr11 Figure 5 set
harder (−7.66) than the Mtmr11 knockdown does (−6.79) — and Cyp2b9 and Sult3a1
win neither.

The manuscript's "133 of 173 networks shift" under the Mtmr11 knockdown
reproduces exactly, as do the quoted cross-scores.

## Reading the output honestly

- The z against the own row is small everywhere — the most extreme is Mtmr11 at
  −1.31 SD — and seven of the other 172 zonal sets take a more negative
  residual than Mtmr11's own. The raw ULM score is not evidence that a lipid
  response belongs to the gene knocked down.
- Sult3a1 scores **positively** on its own Figure 5 set, and Cyp2b9 on its
  off-design zonal set. Under the fixed one-sided rule those are failures, not
  nulls; their two-sided p values (0.66 and 0.79) show they are not significant
  in either direction.
- The two nominating networks do not come out alike. Of the three Figure 3
  nominations one is specific on every reading (Cyp2c38), one passes only after
  centring (Cyp2d9) and one fails (Cyp2b9); of the two Figure 5 nominations one
  passes the null without being diagonally dominant (Mtmr11) and one fails
  (Sult3a1).
- Cyp2d9 is nominally null on its own global set (−0.46, p = 0.65) yet
  significant after double-centring, because its knockdown shifts the whole
  network positively, so zero is already below its row's expectation. That is a
  statement about the row, not a rescue of the Figure 3F claim, and should not
  be presented as one.

## Outputs

| File | Contents |
|---|---|
| `reproduction_check.csv` | this script's ULM against the tracked decoupleR scores |
| `input_inventory.csv` | every file read, with its size |
| `scores_zonal_long.csv`, `scores_zonal_wide.csv`, `scores_zonal_wide_double_centred.csv` | the full 5 × 173 matrix, raw and double-centred |
| `scores_global_long.csv`, `scores_global_wide.csv`, `scores_global_wide_double_centred.csv` | the full 5 × 769 matrix |
| `scores_5x5_design.csv` | the 5 × 5 design matrix, complete diagonal, raw and double-centred, with each column's nominating figure |
| `scores_5x5_zonal.csv`, `scores_5x5_global.csv` | the two per-network blocks |
| `own_gene_specificity.csv` | the decision table: own residual, z, rank, permutation p, BH q, verdict |
| `all_statistics.csv` | one tidy row per statistic reported |
| `Task1_cross_scoring_heatmap.pdf` | both residual matrices, own-gene cells outlined |
| `Task1_design_5x5.pdf` | the design matrix, own-gene cells outlined, columns labelled by nominating figure |
| `Task1_5x5_heatmaps.pdf` | the two per-network blocks, cells labelled with the raw ULM |
| `sessionInfo.txt` | the R environment of the run |

Figures are Arial PDFs in the manuscript panel theme.

## Note, 25 December 2026: every number above is from the 19 December run, before the lipid deduplication

The task 1 outputs were re-run three times after this plan was written — `5ba65dbd`
(deduplicated panel at the 4.4 threshold), `cefe8b30` (every lipid-affected result end to
end) and `d5b2dae9` (one voom setting everywhere) — and
`results/revision_controls/REPORT.md` followed each time. This plan did not. Read the
current values from `results/revision_controls/task01_knockdown_cross_scoring/` and from
REPORT.md, not from the sections above. What moved:

| what | in the text above | on the current panel | read from |
| --- | --- | --- | --- |
| reproduction check | 865 zonal, max diff 6.0e-14; 3,845 global, 9.8e-15 | 865 zonal, **8.9e-15**; **3,830** global, **8.4e-15** | `reproduction_check.csv` |
| whole-matrix ULM, Cyp2c38 on its own set | −4.00 | **−3.126** | `scores_5x5_design.csv` |
| whole-matrix ULM, Cyp2d9 on its own set | −0.46 | **+0.514** — the sign changes | `scores_5x5_design.csv` |
| matched-lipid ULM, Cyp2c38 | −4.27 | **−3.390** (p = 8.3e-4, 210 lipids) | `fig3fg_matched/Fig3FG_matched_ULM.csv` |
| matched-lipid ULM, Cyp2d9 | −0.366 | **+0.719** (p = 0.47) — the sign changes | the same file |
| the 173-set under si-Cyp2d9 against si-Mtmr11 | −7.66 / −6.79 | **−7.52 / −6.65** | `fcg07/zonation_network_validation_scores.csv` |
| networks shifted by si-Mtmr11 at p < 0.05 | 133 of 173 | **131 of 173** (si-Cyp2d9 139) | the same file |
| arms passing the gene-specificity rule | Cyp2c38, Mtmr11, Cyp2d9; Cyp2b9 q = 0.119, Sult3a1 q = 0.676 | still three, but **Cyp2b9 passes (q = 7.5e-3) and Cyp2d9 fails (q = 0.074)**; Cyp2c38 q = 4.7e-3, Mtmr11 q = 5.0e-4, Sult3a1 q = 0.968 | `own_gene_specificity.csv` |
| own residuals | Cyp2c38 −2.42, Mtmr11 −3.11, Cyp2d9 −2.07 | **−1.595, −2.807, −1.061**; Cyp2b9 −1.360, Sult3a1 +1.664 | the same file |
| the 5 × 5 reading | Cyp2d9 wins its column but not its row | Cyp2d9 now wins **neither**: its own cell is positive. Cyp2c38 is still the only gene dominant in both row and column, and Mtmr11 still wins its row and not its column | `scores_5x5_design.csv`, double-centred block |

The prespecified decision rule is unchanged and was not re-fixed; only the data under it
moved. Two of its five verdicts swapped, which REPORT.md records in so many words. The
rule's own preamble cites "Figure 3F Cyp2d9 −0.37 … all stated as negative" as the paper's
validation claim; on the current panel that score is positive in both ULM conventions, so
the preamble describes a claim the data no longer support. That is a manuscript question,
not a plan question, and is left open here.

**The two ULM conventions still must not be mixed.** The matched-lipid fit and the
whole-matrix fit are different numbers on purpose; the pairs above are given per convention
and are not to be reconciled. The matched-lipid score of the 173-set under si-Cyp2d9, quoted
as −8.31 above, is not exported anywhere tracked, so it has not been rechecked.
