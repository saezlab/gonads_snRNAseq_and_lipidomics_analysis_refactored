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

### The round-2 design

The round-2 experiment was designed to follow up **both** the Figure 3 network
and the Figure 5 network, and the repository records which gene came from which
(`docs/workflow_plans/07_validation_experiments.md`, "Method and interpretation
contracts"): *"Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive
candidates are Sult3a1/Mtmr11 when available."*

| Gene | Nominated by | Set taken from | Genes in that network | Set lipids in the knockdown table |
|---|---|---|---|---|
| Cyp2b9 | **Figure 3** | global network | 769 | 210 |
| Cyp2c38 | **Figure 3** | global network | 769 | 210 |
| Cyp2d9 | **Figure 3** | global network | 769 | 210 |
| Mtmr11 | **Figure 5** | zonal, testes periportal | 173 | 345 |
| Sult3a1 | **Figure 5** | zonal, ovaries pericentral | 173 | 345 |

Every knockdown is scored against every gene set in both networks. The **design
matrix** takes each column from the network that nominated that gene, so its
diagonal is complete. Cyp2b9 also has a zonal set (ovaries periportal); that arm
is reported as **off-design** and is kept out of the BH family, because adding an
arm the experiment was not designed around would change the other genes' q values.

### Plan, fixed before results

1. **ULM definition.** The paper's score is `decoupleR::run_ulm` with `.mor` set
   to the in vivo gene-lipid Pearson r, run on the 661-lipid knockdown t matrix.
   decoupleR fits the readout on the weight vector across *every* feature of the
   matrix, with weight 0 outside the set; the score is the slope's t value. The
   script reimplements this in closed form so 10,000 permutations are affordable,
   and aborts unless it reproduces both tracked decoupleR tables.
2. **Two networks, following the design above.** Each is analysed end to end
   separately, and the design matrix draws each column from the gene's own
   network. Six arms have an own-gene cell: the five design arms plus the
   off-design Cyp2b9 zonal arm.
3. **Double-centring**, `S_resid[k, g] = S[k, g] - rowmean(k) - colmean(g) +
   grandmean`, applied twice: within the 5 x 5 design matrix (a description,
   four off-diagonal entries per row), and within each gene's design-network
   background of 769 or 173 columns, which is where z, rank and the
   permutation p come from.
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
   across the **five design arms**. Two-sided p is reported but is not the
   criterion.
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
counterparts carry every score; nothing is filtered. The design matrix is
`scores_5x5_design.csv`; the per-network blocks are `scores_5x5_zonal.csv` and
`scores_5x5_global.csv`.

**The 5 x 5 design matrix** (raw ULM; each column from the network that
nominated that gene; own-gene cells in bold):

|  | Cyp2b9 *(F3)* | Cyp2c38 *(F3)* | Cyp2d9 *(F3)* | Mtmr11 *(F5)* | Sult3a1 *(F5)* |
|---|---|---|---|---|---|
| Cyp2b9 KD | **-2.43** | -2.28 | +2.31 | -2.94 | +0.18 |
| Cyp2c38 KD | -3.85 | **-4.00** | +3.83 | +0.53 | +2.36 |
| Cyp2d9 KD | +0.30 | +0.73 | **-0.46** | **-7.66** | -0.24 |
| Mtmr11 KD | -0.51 | -0.06 | +0.35 | **-6.79** | -1.82 |
| Sult3a1 KD | -2.10 | -2.50 | +2.19 | +2.55 | **+1.77** |

Double-centred within the 5 x 5, the diagonal reads -0.50, **-2.97**, -1.46,
**-2.98**, +0.11, against a Cyp2d9-knockdown-on-Mtmr11-set cell of **-4.15**.

**Diagonal dominance.** Asking of each gene whether its own-gene cell is the
most negative in both its row and its column:

| Gene | Most negative in its column? | Most negative in its row? | Beaten by |
|---|---|---|---|
| Cyp2c38 | **yes** | **yes** | — |
| Cyp2d9 | yes | no | its own knockdown hits the Mtmr11 set harder (-7.66 vs -0.46) |
| Mtmr11 | no | yes | the Cyp2d9 knockdown (-7.66 vs -6.79) |
| Cyp2b9 | no | no | the Cyp2c38 knockdown (-3.85 vs -2.43); the Mtmr11 set (-2.94) |
| Sult3a1 | no | no | own score is positive (+1.77) |

**One of five genes shows full diagonal dominance.** The Cyp2d9 / Mtmr11
crossing is a cross-*network* result as well as a cross-gene one: a Figure 3
nomination hits a Figure 5 set harder than its own set, and harder than that
set's own gene does.

How many networks each knockdown moves at nominal p < 0.05, out of the 173
Figure 5 sets: Cyp2b9 61 (36 negative), Cyp2c38 45 (11 negative), Cyp2d9 132
(87 negative), **Mtmr11 133 (84 negative)**, Sult3a1 85 (28 negative). The
manuscript's "133 of 173" is confirmed. Out of the 769 Figure 3 sets: Cyp2b9
326, Cyp2c38 580, Cyp2d9 406, Mtmr11 387, Sult3a1 422.

#### (c)-(d) Own-gene residual against its design-network background

`own_gene_specificity.csv`. Five design arms in the BH family; three pass.

| Nominated by | Knockdown | Set lipids | Own ULM | Own residual | z vs row | Rank in row | Network size | Perm p (1-sided) | BH q | **Gene-specific?** |
|---|---|---|---|---|---|---|---|---|---|---|
| Figure 3 | **Cyp2b9** | 210 | -2.431 | -0.715 | -0.78 | 214 | 769 | 0.095 | 0.119 | **no** |
| Figure 3 | **Cyp2c38** | 210 | -4.000 | -2.418 | -1.09 | 140 | 769 | <1e-4 | 2.5e-4 | **yes** |
| Figure 3 | **Cyp2d9** | 210 | -0.461 | -2.073 | -0.77 | 222 | 769 | 1.2e-3 | 2.0e-3 | **yes** |
| Figure 5 | **Mtmr11** | 345 | -6.791 | -3.115 | -1.31 | **8** | 173 | <1e-4 | 2.5e-4 | **yes** |
| Figure 5 | **Sult3a1** | 345 | **+1.766** | +0.406 | +0.12 | 82 | 173 | 0.676 | 0.676 | **no** |
| *off-design* | *Cyp2b9, zonal* | 345 | *+2.334* | *+0.143* | *+0.17* | *100* | *173* | *0.600* | *excluded* | *—* |

Two readings matter and they point opposite ways.

*Against specificity.* The z against the own row is small everywhere: the most
extreme is Mtmr11 at **-1.31 SD**, and seven of the other 172 Figure 5 sets take
a *more* negative residual than Mtmr11's own — Psmc5 -3.50, Fmn1 -3.47, Jmjd1c
-3.42, Elovl3 -3.38, Enpp6 -3.32, Cyb5r3 -3.31, Mgat5 -3.20, against Mtmr11
-3.11. Only Cyp2c38 is diagonally dominant in the design matrix. The raw ULM
score is therefore not evidence that a lipid response belongs to the gene
knocked down.

*For specificity.* Against the permutation null — which keeps the shared
transfection response and breaks only the gene-lipid pairing — the own-gene
residual is still further negative than chance for Cyp2c38 and Mtmr11
(both p < 1e-4) and Cyp2d9 (p = 1.2e-3). Cyp2b9 fails (q = 0.119) and Sult3a1
fails (q = 0.676); Sult3a1 scores *positively* on its own set, the wrong sign
for the validation claim, as does Cyp2b9 on its off-design zonal set.

So the two nominating networks do not come out alike. Of the three Figure 3
nominations, one is specific on both readings (Cyp2c38), one passes only after
centring (Cyp2d9) and one fails (Cyp2b9). Of the two Figure 5 nominations, one
passes the null but is not diagonally dominant (Mtmr11) and one fails outright
(Sult3a1).

Note the two faces of Cyp2d9: nominally null on its own Figure 3 set
(-0.461, p = 0.65) yet significant after double-centring (q = 2.0e-3), because
the Cyp2d9 knockdown moves the whole network *positively* on average, so a
score of zero is already below its own row's expectation. That is a real signal
about the row, not a rescue of the Figure 3F claim, and should not be presented
as one.

#### (e) Drafted sentences

**Mtmr11.** "The Mtmr11 knockdown shifts 133 of the 173 sex-polarised zonation
networks (nominal p < 0.05), and seven of them more strongly than its own, so
the lipid response is not specific to the MTMR11 network in any descriptive
sense; after removing the per-knockdown and per-network marginals, the
own-network effect nonetheless remains further negative than 10,000 lipid-label
permutations allow (double-centred residual -3.11, one-sided p < 1e-4, BH
q = 2.5e-4)."

**Cyp2c38.** "Cyp2c38 is the one arm that is specific on every reading: its
knockdown reverses its own in vivo lipid associations (ULM -4.00, p = 7.0e-5),
its own-network score is the most negative in both its row and its column of the
five-by-five design matrix, and the effect survives double-centring against the
769-gene network (residual -2.42, one-sided permutation p < 1e-4, BH q = 2.5e-4)."

**Cyp2d9.** "The Cyp2d9 knockdown does not reverse its own in vivo lipid
associations (ULM -0.46, p = 0.65); it acts more strongly on the Mtmr11
zonation network (-7.66) than on its own or than the Mtmr11 knockdown itself
does, and its apparent significance after double-centring (q = 2.0e-3) reflects
a positive shift across the whole network rather than an effect on its own
targets."

#### Figures

`Task1_design_5x5.pdf` (the design matrix, own-gene cells outlined, columns
labelled by nominating figure), `Task1_cross_scoring_heatmap.pdf` (both full
residual matrices) and `Task1_5x5_heatmaps.pdf` (the two per-network blocks).
Arial, PDF, house theme.

#### Caveats

- The permutation preserves the shared transfection response by construction, so
  it tests gene-lipid pairing, not independence of the arms. Task 2 is the test
  that removes the shared response itself.
- Sult3a1 scores positively on its own set and Cyp2b9 on its off-design zonal
  set. Under the fixed one-sided rule those are failures, not nulls; the
  two-sided p values (0.66 and 0.79) show they are not significant in either
  direction.
- The 5 x 5 double-centring has four off-diagonal entries per row. It is
  reported because the task asks for it, but every z, rank and p in the decision
  table comes from the 769- or 173-column background, not from the 5 x 5.
