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
gene–lipid Pearson *r*, run on the 661-lipid knockdown limma *t* matrix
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

## Two networks, because no single one holds all five genes

| Network | Genes | Lipids per set | Holds | Does not hold |
|---|---|---|---|---|
| Zonal, per gonad × zone context | 173 sex-polarised zonation-biased genes | 1,251, of which 345 are in the knockdown table | Cyp2b9, Mtmr11, Sult3a1 | Cyp2c38, Cyp2d9 |
| Global, Figure 3 | 769 genes | 828, of which 210 are in the knockdown table | Cyp2b9, Cyp2c38, Cyp2d9 | Mtmr11, Sult3a1 |

Each network is analysed end to end separately. The "5 × 5" matrices are
therefore 5 × 3 blocks with NA elsewhere, and six arms in total have an
own-gene cell.

Each of the 173 selected genes carries its complete 1,251-lipid correlation
vector in its own context network (`cormat_<context>_full_SIF.csv`); the other
nodes in those files are thresholded partners. Context counts come from
`TableS13_selected_zonation_genes.csv`: Testes pericentral 93, Testes
periportal 39, Ovaries periportal 24, Ovaries pericentral 17.

## Double-centring and the null

Within each network,

```
S_resid[k, g] = S[k, g] − rowmean(k) − colmean(g) + grandmean
```

z and rank are taken against the off-diagonal entries of that knockdown's own
row.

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
> Benjamini–Hochberg across the six arms tested.

Two-sided p is reported alongside but is not the criterion.

## Result of the verified run

Three of six arms pass: Mtmr11 (zonal, residual −3.11, q = 3.0 × 10⁻⁴),
Cyp2c38 (global, −2.42, q = 3.0 × 10⁻⁴) and Cyp2d9 (global, −2.07,
q = 2.4 × 10⁻³). Cyp2b9 fails in both networks (q = 0.143 global, 0.676 zonal)
and Sult3a1 fails (q = 0.676).

The manuscript's "133 of 173 networks shift" under the Mtmr11 knockdown
reproduces exactly, as do the quoted cross-scores.

## Reading the output honestly

- The z against the own row is small everywhere — the most extreme is Mtmr11 at
  −1.31 SD — and seven of the other 172 zonal sets take a more negative
  residual than Mtmr11's own. The raw ULM score is not evidence that a lipid
  response belongs to the gene knocked down.
- Cyp2b9 and Sult3a1 score **positively** on their own zonal sets. Under the
  fixed one-sided rule those are failures, not nulls; their two-sided p values
  (0.79 and 0.66) show they are not significant in either direction.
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
| `scores_5x5_zonal.csv`, `scores_5x5_global.csv` | the two 5 × 5 blocks |
| `own_gene_specificity.csv` | the decision table: own residual, z, rank, permutation p, BH q, verdict |
| `all_statistics.csv` | one tidy row per statistic reported |
| `Task1_cross_scoring_heatmap.pdf` | both residual matrices, own-gene cells outlined |
| `Task1_5x5_heatmaps.pdf` | the two 5 × 5 blocks, cells labelled with the raw ULM |
| `sessionInfo.txt` | the R environment of the run |

Figures are Arial PDFs in the manuscript panel theme.
