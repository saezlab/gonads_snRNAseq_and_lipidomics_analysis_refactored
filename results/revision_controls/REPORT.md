# Revision controls

Analyses run to answer the reviewers' robustness questions directly, each with its
plan and decision rule fixed before any result was printed. One section per task.
Every number traces to a script in `scripts/workflows/` and an output file in
`results/revision_controls/<task>/`; no number in this report was typed from memory.

| Task | What it asks | Script | Outputs | Status |
|---|---|---|---|---|
| 1 | Is a knockdown's lipid response specific to its own in vivo network? | `scripts/workflows/35_knockdown_network_cross_scoring.R` | `task01_knockdown_cross_scoring/` | done |
| 2 | Does the shared transfection response explain the lipid side? | — | — | not started |
| 3 | Within-arm dose-response on knockdown depth | — | — | not started |
| 4 | Target-expression gate, applied symmetrically | — | — | not started |
| 5 | Within-sex gene-lipid correlations | — | — | not started |
| 6 | Composition-adjusted and continuous zonation | — | — | not started |
| 7 | Internal-standard renormalisation | — | — | not started |
| 8 | MALDI contrasts resampled at the animal level | — | — | not started |
| 9 | Mediation: gonadal sex to enzyme to lipid | — | — | not started |
| 10 | Out-of-sample prediction across cohorts | — | — | not started |
| 11-13 | Public data (Rampersaud, Pewzner-Jung, GTEx) | — | — | awaiting go-ahead |

---

## Task 1 — Knockdown x network cross-scoring (specificity)

### Inputs

All five inputs are tracked files on the PR branch; none sits outside the repository.

| File | Shape | Supplies |
|---|---|---|
| `results/current/03_.../in_vitro_validation/knockdown_t_table.csv` | 661 lipids x 5 knockdowns | the knockdown limma t statistics |
| `results/current/03_.../mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 636,732 rows = 769 genes x 828 targets | global in vivo gene-lipid Pearson r |
| `results/current/05_.../fcg05/networks/cormat_{ova_central,Ovaries_portal,testes_central,testes_portal}_full_SIF.csv` | 21,617 / 30,566 / 121,158 / 49,721 rows | zonal in vivo Pearson r, per gonad x zone context |
| `results/current/05_.../supplementary_tables/TableS13_selected_zonation_genes.csv` | 173 rows | the sex-polarised zonation-biased genes and their contexts |
| `results/current/05_.../fcg07/zonation_network_validation_scores.csv` and `.../in_vitro_validation/global_network_validation_scores.csv` | 865 and 3,845 rows | the tracked decoupleR scores, used only to verify this script's ULM |

Context counts in Table S13: Testes pericentral 93, Testes periportal 39,
Ovaries periportal 24, Ovaries pericentral 17 — 173 genes. Each selected gene
carries its complete 1,251-lipid correlation vector in its own context network;
345 of those lipids are also in the 661-lipid knockdown table (210 for the
global network).

### Plan, fixed before results

1. **ULM definition.** The paper's score is `decoupleR::run_ulm` with `.mor` set
   to the in vivo gene-lipid Pearson r, run on the 661-lipid knockdown t matrix.
   decoupleR fits the readout on the weight vector across *every* feature of the
   matrix, with weight 0 outside the set; the score is the slope's t value. The
   script reimplements this in closed form so 10,000 permutations are affordable,
   and aborts unless it reproduces both tracked decoupleR tables.
2. **Two networks, because no single one holds all five knockdown genes.** The
   zonal set holds Cyp2b9, Mtmr11 and Sult3a1 but not Cyp2c38 or Cyp2d9; the
   global network holds Cyp2b9, Cyp2c38 and Cyp2d9 but not Mtmr11 or Sult3a1.
   Each is analysed end to end separately. The 5 x 5 matrices are submatrices
   and carry NA where a gene has no set in that network. Six arms have an
   own-gene set.
3. **Double-centring**, within each network:
   `S_resid[k, g] = S[k, g] - rowmean(k) - colmean(g) + grandmean`.
   z and rank are taken against the off-diagonal of that knockdown's own row.
4. **Permutation null.** 10,000 draws, seed 20261219. Each draw applies one
   permutation of the lipid labels to the whole knockdown t matrix — all five
   knockdowns share the permutation, so the between-knockdown correlation (the
   shared transfection response) is preserved and only the gene-lipid pairing is
   broken. The full matrix is recomputed and double-centred inside every draw,
   so the null is a null for the residual, not for the raw score.
5. **Decision rule, fixed now.** One-sided **negative**: the paper's validation
   claim is that a knockdown reverses its gene's in vivo lipid associations
   (Figure 3F Cyp2d9 -0.37, Figure 3G Cyp2c38 -4.27, Figure 5F Mtmr11 -6.79 are
   all stated as negative). A gene-lipid link counts as gene-specific if its
   own-gene residual has one-sided permutation p < 0.05 after Benjamini-Hochberg
   across the six arms tested. Two-sided p is reported but is not the criterion.
6. Every arm appears in the decision table whatever its outcome, and all
   5 x 173 and 5 x 769 scores are written out.

### Verification of the implementation

`reproduction_check.csv`. The closed-form ULM reproduces every tracked
decoupleR score: 865 zonal scores, maximum absolute difference 6.0e-14;
3,845 global scores, maximum absolute difference 9.8e-15. The two numbers the
manuscript quotes come back exactly — Cyp2d9 scores **-7.661** on the Mtmr11
set against **-6.791** for Mtmr11 itself.

### Result

#### (b) The full matrices

`scores_zonal_long.csv` (5 x 173), `scores_global_long.csv` (5 x 769),
`scores_zonal_wide.csv`, `scores_global_wide.csv` and the double-centred
counterparts carry every score; nothing is filtered. The 5 x 5 blocks are in
`scores_5x5_zonal.csv` and `scores_5x5_global.csv`.

**Zonal 5 x 5** (rows knockdown, columns the gene's own-context set; Cyp2c38
and Cyp2d9 have no zonal set):

|  | Cyp2b9 | Mtmr11 | Sult3a1 |
|---|---|---|---|
| Cyp2b9 KD | **2.334** | -2.939 | 0.178 |
| Cyp2c38 KD | 3.613 | 0.527 | 2.358 |
| Cyp2d9 KD | 0.048 | **-7.661** | -0.244 |
| Mtmr11 KD | 1.024 | **-6.791** | -1.820 |
| Sult3a1 KD | 3.515 | 2.549 | **1.766** |

**Global 5 x 5** (Mtmr11 and Sult3a1 have no global set):

|  | Cyp2b9 | Cyp2c38 | Cyp2d9 |
|---|---|---|---|
| Cyp2b9 KD | **-2.431** | -2.277 | 2.305 |
| Cyp2c38 KD | -3.854 | **-4.000** | 3.833 |
| Cyp2d9 KD | 0.295 | 0.734 | **-0.461** |
| Mtmr11 KD | -0.509 | -0.064 | 0.348 |
| Sult3a1 KD | -2.095 | -2.502 | 2.188 |

How many networks each knockdown moves at nominal p < 0.05, out of 173 zonal
sets: Cyp2b9 61 (36 negative), Cyp2c38 45 (11 negative), Cyp2d9 132 (87
negative), **Mtmr11 133 (84 negative)**, Sult3a1 85 (28 negative). The
manuscript's "133 of 173" is confirmed. Out of 769 global sets: Cyp2b9 326,
Cyp2c38 580, Cyp2d9 406, Mtmr11 387, Sult3a1 422.

#### (c)-(d) Own-gene residual against its own row

`own_gene_specificity.csv`. Six arms; three pass the prespecified rule.

| Network | Knockdown | Own set lipids | Own ULM | Own residual | z vs off-diagonal | Rank in row (most negative first) | Perm p (1-sided) | BH q | **Gene-specific?** |
|---|---|---|---|---|---|---|---|---|---|
| zonal | Cyp2c38 | — | — | — | — | — | — | — | *no zonal set* |
| zonal | Cyp2d9 | — | — | — | — | — | — | — | *no zonal set* |
| zonal | **Cyp2b9** | 345 | +2.334 | +0.143 | +0.17 | 100 / 173 | 0.600 | 0.676 | **no** |
| zonal | **Mtmr11** | 345 | -6.791 | -3.115 | -1.31 | **8 / 173** | <1e-4 | 3.0e-4 | **yes** |
| zonal | **Sult3a1** | 345 | +1.766 | +0.406 | +0.12 | 82 / 173 | 0.676 | 0.676 | **no** |
| global | **Cyp2b9** | 210 | -2.431 | -0.715 | -0.78 | 214 / 769 | 0.095 | 0.143 | **no** |
| global | **Cyp2c38** | 210 | -4.000 | -2.418 | -1.09 | 140 / 769 | <1e-4 | 3.0e-4 | **yes** |
| global | **Cyp2d9** | 210 | -0.461 | -2.073 | -0.77 | 222 / 769 | 1.2e-3 | 2.4e-3 | **yes** |
| global | Mtmr11 | — | — | — | — | — | — | — | *no global set* |
| global | Sult3a1 | — | — | — | — | — | — | — | *no global set* |

Two readings matter and they point opposite ways.

*Against specificity.* The z against the own row is small everywhere: the most
extreme is Mtmr11 at **-1.31 SD**, and seven of the other 172 zonal sets take a
*more* negative residual than Mtmr11's own — Psmc5 -3.50, Fmn1 -3.47, Jmjd1c
-3.42, Elovl3 -3.38, Enpp6 -3.32, Cyb5r3 -3.31, Mgat5 -3.20, against Mtmr11
-3.11. Cyp2d9's knockdown scores **-7.661** on the Mtmr11 set, more negative
than Mtmr11's own knockdown does, and its residual there (-3.74) is more
extreme than its residual on its own global set (-2.07). The raw ULM score is
therefore not evidence that a lipid response belongs to the gene knocked down.

*For specificity.* Against the permutation null — which keeps the shared
transfection response and breaks only the gene-lipid pairing — the own-gene
residual is still further negative than chance for Mtmr11 (p < 1e-4),
Cyp2c38 (p < 1e-4) and Cyp2d9 (p = 1.2e-3). Cyp2b9 fails in both networks
(q = 0.143 global, 0.676 zonal) and Sult3a1 fails (q = 0.676); in the zonal
network both score *positively* on their own set, the wrong sign for the
validation claim.

Note the two faces of Cyp2d9: nominally null on its own global set
(-0.461, p = 0.65) yet significant after double-centring (q = 2.4e-3), because
the Cyp2d9 knockdown moves the whole network *positively* on average, so a
score of zero is already below its own row's expectation. That is a real signal
about the row, not a rescue of the Figure 3F claim, and should not be presented
as one.

#### (e) Drafted sentences

**Mtmr11.** "The Mtmr11 knockdown shifts 133 of the 173 sex-polarised zonation
networks (nominal p < 0.05), and seven of them more strongly than its own, so
the lipid response is not specific to the MTMR11 network in any descriptive
sense; after removing the per-knockdown and per-network marginals, the own-network
effect nonetheless remains further negative than 10,000 lipid-label permutations
allow (double-centred residual -3.11, one-sided p < 1e-4, BH q = 3.0e-4)."

**Cyp2c38.** "Cyp2c38 is the one arm that is specific on both readings: its
knockdown reverses its own in vivo lipid associations (ULM -4.00, p = 7.0e-5)
and the effect survives double-centring against the 769-gene network
(residual -2.42, one-sided permutation p < 1e-4, BH q = 3.0e-4)."

**Cyp2d9.** "The Cyp2d9 knockdown does not reverse its own in vivo lipid
associations (ULM -0.46, p = 0.65); it scores more negatively on the Mtmr11
network (-7.66) than on its own, and its apparent significance after
double-centring (q = 2.4e-3) reflects a positive shift across the whole network
rather than an effect on its own targets."

#### Figures

`Task1_cross_scoring_heatmap.pdf` (both residual matrices, own-gene cells
outlined) and `Task1_5x5_heatmaps.pdf` (the two 5 x 5 blocks, cells labelled
with the raw ULM). Arial, PDF, house theme.

#### Caveats

- The 5 x 5 matrix the task asks for does not exist as a single object: no
  network in the repository holds in vivo lipid sets for all five round-2 genes.
  The two blocks above are what the data support; the diagonal of each is three
  cells, not five.
- The permutation preserves the shared transfection response by construction, so
  it tests gene-lipid pairing, not independence of the arms. Task 2 is the test
  that removes the shared response itself.
- Cyp2b9 and Sult3a1 score positively on their own zonal sets. Under the fixed
  one-sided rule they are failures, not nulls; the two-sided p (0.79 and 0.66)
  shows they are not significant in either direction.
