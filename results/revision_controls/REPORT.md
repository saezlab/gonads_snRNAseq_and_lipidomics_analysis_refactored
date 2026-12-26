# Revision controls

Analyses run to answer the reviewers' robustness questions directly, each with its
plan and decision rule fixed before any result was printed.

> **Re-run 24 December 2026, for Tasks 2, 3, 4 and 48 only.** Workflow 49 stopped
> merging BMP into the PG of the same formula
> ([correction note](../../docs/corrections/2026-12-24_bmp_merged_into_pg.md)), so the
> CSB334 five-enzyme matrix is 758 lipids instead of 744 and the two March
> transfection rounds carry 406 lipids each instead of 396. Those four tasks were
> re-run on the repaired tables and their sections restated; every number in them is
> that run. No task's verdict changes, and no decision rule was touched. The round-2
> (23 April) readout `knockdown_t_table.csv`, the FCG lipidome and CF453 are
> byte-identical, so Tasks 1, 5, 5b, 6, 7, 8, 9, 11, 14 and the siRNA seed control do
> not move.
>
> **Rewritten 23 December 2026.** Every result below is read again from the tables in
> this directory as they stand after the 22 December lipid re-run (Workflows 49 and 50:
> one row per lipid, the deduplicated panel) and after `adaptive.span = FALSE` was pinned
> at every voom call. Each task's "Plan, fixed before results" keeps the wording it was
> given before its numbers were seen; only the results, the drafted sentences and the
> input shapes are restated. Two verdicts change against the 20 December version and are
> marked where they occur (Task 1: Cyp2b9 and Cyp2d9 swap). One section per task.
Every number traces to a script in `scripts/workflows/` and an output file in
`results/revision_controls/<task>/`; no number in this report was typed from memory.

| Task | What it asks | Script | Outputs | Status |
|---|---|---|---|---|
| 1 | Is a knockdown's lipid response specific to its own in vivo network? | `scripts/workflows/35_knockdown_network_cross_scoring.R` | `task01_knockdown_cross_scoring/` | done |
| 2 | Does the shared transfection response explain the lipid side? | `scripts/workflows/36_shared_transfection_response_lipids.R` | `task02_shared_transfection_response/` | done |
| 3 | Within-arm dose-response on knockdown depth | `scripts/workflows/37_within_arm_dose_response.R` | `task03_within_arm_dose_response/` | done (negative) |
| 4 | Target-expression gate, applied symmetrically | `scripts/workflows/38_target_expression_gate.R` | `task04_target_expression_gate/` | done |
| 5 | Within-sex gene-lipid correlations | `scripts/workflows/39_within_sex_gene_lipid_correlations.R` | `task05_within_sex_correlations/` | done (negative) |
| 5b | Sex-axis rank and identifiability | `scripts/workflows/39b_sex_axis_rank_and_identifiability.R` | `task05b_sex_axis_rank/` | done (post-hoc; withdraws a Task 5 gap) |
| 6 | Composition-adjusted and continuous zonation | `scripts/workflows/40_composition_adjusted_zonation.R` | `task06_composition_adjusted_zonation/` | done (mixed; one part skipped) |
| 7 | Internal-standard renormalisation | `scripts/workflows/41_internal_standard_renormalisation.R` | `task07_internal_standard/` | done (mixed; Figure 1D itself not testable — no standards in the FCG export) |
| 8 | MALDI contrasts resampled at the animal level | `scripts/workflows/42_maldi_resampled_contrasts.R` | `task08_maldi_resampling/` | done (premise did not hold; one rule fails) |
| 9 | Mediation: gonadal sex to enzyme to lipid | `scripts/workflows/43_mediation_sex_enzyme_lipid.R` | `task09_mediation/` | done (negative; claim gate closed) |
| 10 | Out-of-sample prediction across cohorts | — | — | dropped 19 December 2026 by decision; never run, no result |
| 11 | Public data: sex-biased liver chromatin (Rampersaud) | `scripts/workflows/46_waxman_dhs_sex_chromatin.R` | `task11_waxman_dhs/` | done (mixed; R1, R3 and R4 supported, R2 returned no GH specificity and runs inverted) |
| 12 | Public data (Pewzner-Jung / CerS2 magnitude source) | — | — | dropped 19 December 2026 by decision; never run, no result |
| 13 | Public data: human liver sex differences (GTEx v8) | — | — | dropped 19 December 2026 by decision; never run, no result |
| 14 | Human support for Figure 5 (GSE202379 snRNA-seq, ST000915 liver lipidomics) | `scripts/workflows/47_human_fig6_support.R` | `task14_human_fig6/` | done (negative; 0 of 3 primaries supported, P2 zonation partial) |

---

## Task 1 — Knockdown x network cross-scoring (specificity)

### Inputs

All five inputs are tracked files on the PR branch; none sits outside the repository.

| File | Shape | Supplies |
|---|---|---|
| `results/current/03_.../in_vitro_validation/knockdown_t_table.csv` | 554 lipids x 5 knockdowns | the knockdown limma t statistics |
| `results/current/03_.../mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 540,796 rows = 766 genes x 706 targets | global in vivo gene-lipid Pearson r |
| `results/current/05_.../fcg05/networks/cormat_{ova_central,Ovaries_portal,testes_central,testes_portal}_full_SIF.csv` | 21,617 / 30,566 / 121,158 / 49,721 rows | zonal in vivo Pearson r, per gonad x zone context |
| `results/current/05_.../supplementary_tables/TableS13_selected_zonation_genes.csv` | 173 rows | the sex-polarised zonation-biased genes and their contexts |
| `results/current/05_.../fcg07/zonation_network_validation_scores.csv` and `.../in_vitro_validation/global_network_validation_scores.csv` | 865 and 3,830 rows | the tracked decoupleR scores, used only to verify this script's ULM |

Context counts in Table S13: Testes pericentral 93, Testes periportal 39,
Ovaries periportal 24, Ovaries pericentral 17 — 173 genes. Each selected gene
carries its complete 1,067-lipid correlation vector in its own context network;
325 of those lipids are also in the 554-lipid knockdown table (210 for the
global network).

### The round-2 design

The round-2 experiment was designed to follow up **both** the Figure 3 network
and the Figure 4 network, and the repository records which gene came from which
(`docs/workflow_plans/07_validation_experiments.md`, "Method and interpretation
contracts"): *"Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive
candidates are Sult3a1/Mtmr11 when available."*

| Gene | Nominated by | Set taken from | Genes in that network | Set lipids in the knockdown table |
|---|---|---|---|---|
| Cyp2b9 | **Figure 3** | global network | 766 | 210 |
| Cyp2c38 | **Figure 3** | global network | 766 | 210 |
| Cyp2d9 | **Figure 3** | global network | 766 | 210 |
| Mtmr11 | **Figure 4** | zonal, testes periportal | 173 | 325 |
| Sult3a1 | **Figure 4** | zonal, ovaries pericentral | 173 | 325 |

Every knockdown is scored against every gene set in both networks. The **design
matrix** takes each column from the network that nominated that gene, so its
diagonal is complete. Cyp2b9 also has a zonal set (ovaries periportal); that arm
is reported as **off-design** and is kept out of the BH family, because adding an
arm the experiment was not designed around would change the other genes' q values.

### Plan, fixed before results

1. **ULM definition.** The paper's score is `decoupleR::run_ulm` with `.mor` set
   to the in vivo gene-lipid Pearson r, run on the 554-lipid knockdown t matrix.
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
   background of 766 or 173 columns, which is where z, rank and the
   permutation p come from.
4. **Permutation null.** 10,000 draws, seed 20261219. Each draw applies one
   permutation of the lipid labels to the whole knockdown t matrix — all five
   knockdowns share the permutation, so the between-knockdown correlation (the
   shared transfection response) is preserved and only the gene-lipid pairing is
   broken. The full matrix is recomputed and double-centred inside every draw,
   so the null is a null for the residual, not for the raw score.
5. **Decision rule, fixed now.** One-sided **negative**: the paper's validation
   claim is that a knockdown reverses its gene's in vivo lipid associations
   (Figure 4F Cyp2d9 -0.37, Figure 4G Cyp2c38 -4.27, Figure 5F Mtmr11 -6.79 are
   all stated as negative). A gene-lipid link counts as gene-specific if its
   own-gene residual has one-sided permutation p < 0.05 after Benjamini-Hochberg
   across the **five design arms**. Two-sided p is reported but is not the
   criterion.
6. Every arm appears in the decision table whatever its outcome, and all
   5 x 173 and 5 x 766 scores are written out.

### Verification of the implementation

`reproduction_check.csv`. The closed-form ULM reproduces every tracked
decoupleR score: 865 zonal scores, maximum absolute difference 8.9e-15;
3,830 global scores, maximum absolute difference 8.4e-15. The crossing the
manuscript quotes comes back on the current panel too — Cyp2d9 scores
**-7.522** on the Mtmr11 set against **-6.646** for Mtmr11 itself.

### Result

#### (b) The full matrices

`scores_zonal_long.csv` (5 x 173), `scores_global_long.csv` (5 x 766),
`scores_zonal_wide.csv`, `scores_global_wide.csv` and the double-centred
counterparts carry every score; nothing is filtered. The design matrix is
`scores_5x5_design.csv`; the per-network blocks are `scores_5x5_zonal.csv` and
`scores_5x5_global.csv`.

**The 5 x 5 design matrix** (raw ULM; each column from the network that
nominated that gene; own-gene cells in bold):

|  | Cyp2b9 *(F3)* | Cyp2c38 *(F3)* | Cyp2d9 *(F3)* | Mtmr11 *(F5)* | Sult3a1 *(F5)* |
|---|---|---|---|---|---|
| Cyp2b9 KD | **-3.12** | -2.77 | +2.98 | -3.36 | -1.12 |
| Cyp2c38 KD | -3.02 | **-3.13** | +2.98 | -0.12 | +0.72 |
| Cyp2d9 KD | -0.69 | -0.06 | **+0.51** | **-7.52** | -1.50 |
| Mtmr11 KD | -1.16 | -0.64 | +0.99 | **-6.65** | -3.09 |
| Sult3a1 KD | -0.58 | -1.25 | +0.69 | +2.28 | **+2.36** |

Double-centred within the 5 x 5, the diagonal reads -0.98, **-2.09**, -0.31,
**-2.51**, +1.13, against a Cyp2d9-knockdown-on-Mtmr11-set cell of **-3.65**.

**Diagonal dominance.** Asking of each gene whether its own-gene cell is the
most negative in both its row and its column:

| Gene | Most negative in its column? | Most negative in its row? | Beaten by |
|---|---|---|---|
| Cyp2c38 | **yes** | **yes** | — |
| Cyp2b9 | **yes** | no | its own knockdown hits the Mtmr11 set harder (-3.36 vs -3.12) |
| Cyp2d9 | no | no | own score is positive (+0.51); its knockdown hits the Mtmr11 set at -7.52 |
| Mtmr11 | no | yes | the Cyp2d9 knockdown (-7.52 vs -6.65) |
| Sult3a1 | no | no | own score is positive (+2.36) |

**One of five genes shows full diagonal dominance.** The Cyp2d9 / Mtmr11
crossing is a cross-*network* result as well as a cross-gene one: a Figure 3
nomination hits a Figure 4 set harder than its own set, and harder than that
set's own gene does.

How many networks each knockdown moves at nominal p < 0.05, out of the 173
Figure 4 sets: Cyp2b9 87 (70 negative), Cyp2c38 35 (17 negative), Cyp2d9 139
(93 negative), **Mtmr11 131 (89 negative)**, Sult3a1 102 (39 negative). The
manuscript's "133 of 173" is **131 of 173** on the current panel and has to be
restated. Out of the 766 Figure 3 sets: Cyp2b9 450, Cyp2c38 473, Cyp2d9 388,
Mtmr11 369, Sult3a1 280.

#### (c)-(d) Own-gene residual against its design-network background

`own_gene_specificity.csv`. Five design arms in the BH family; three pass.
**Two verdicts have swapped since the 20 December version of this report:
Cyp2b9 now passes and Cyp2d9 now fails.**

| Nominated by | Knockdown | Set lipids | Own ULM | Own residual | z vs row | Rank in row | Network size | Perm p (1-sided) | BH q | **Gene-specific?** |
|---|---|---|---|---|---|---|---|---|---|---|
| Figure 3 | **Cyp2b9** | 210 | -3.118 | -1.360 | -1.12 | 126 | 766 | 4.5e-3 | 7.5e-3 | **yes** |
| Figure 3 | **Cyp2c38** | 210 | -3.126 | -1.595 | -1.01 | 151 | 766 | 1.9e-3 | 4.7e-3 | **yes** |
| Figure 3 | **Cyp2d9** | 210 | **+0.514** | -1.061 | -0.44 | 265 | 766 | 0.059 | 0.074 | **no** |
| Figure 4 | **Mtmr11** | 325 | -6.646 | -2.807 | -1.21 | **15** | 173 | <1e-4 | 5.0e-4 | **yes** |
| Figure 4 | **Sult3a1** | 325 | **+2.356** | +1.664 | +0.40 | 100 | 173 | 0.968 | 0.968 | **no** |
| *off-design* | *Cyp2b9, zonal* | 325 | *+1.416* | *+0.911* | *+1.03* | *145* | *173* | *0.958* | *excluded* | *—* |

Two readings matter and they point opposite ways.

*Against specificity.* The z against the own row is small everywhere: the most
extreme is Mtmr11 at **-1.21 SD**, and fourteen of the other 172 Figure 4 sets
take a *more* negative residual than Mtmr11's own — Psmc5 -3.76, Fmn1 -3.51,
Mgat5 -3.44, Enpp6 -3.34, Jmjd1c -3.16, Nol4l -3.08, Elovl3 -3.08 and seven
more, against Mtmr11 -2.81; eleven sets also take a more negative *raw* score.
Only Cyp2c38 is diagonally dominant in the design matrix. The raw ULM
score is therefore not evidence that a lipid response belongs to the gene
knocked down.

*For specificity.* Against the permutation null — which keeps the shared
transfection response and breaks only the gene-lipid pairing — the own-gene
residual is still further negative than chance for Mtmr11 (p < 1e-4), Cyp2c38
(p = 1.9e-3) and Cyp2b9 (p = 4.5e-3). Cyp2d9 fails (q = 0.074) and Sult3a1
fails (q = 0.968); both score *positively* on their own sets, the wrong sign
for the validation claim, as does Cyp2b9 on its off-design zonal set.

So the two nominating networks do not come out alike. Of the three Figure 3
nominations, one is specific on both readings (Cyp2c38), one passes the null
without being diagonally dominant in its row (Cyp2b9) and one fails (Cyp2d9).
Of the two Figure 4 nominations, one passes the null but is not diagonally
dominant (Mtmr11) and one fails outright (Sult3a1).

Note what the deduplicated panel does to Cyp2d9. Its own-gene score is now
*positive* (+0.514, p = 0.61) and the double-centring no longer rescues it
(q = 0.074), where the 20 December version of this analysis had it passing after
centring only; Cyp2b9 moved the other way, from q = 0.12 to q = 7.5e-3. This is
not a new experiment — it is the same five arms scored on one row per lipid
instead of a panel carrying duplicate features — but any sentence written from
the earlier numbers is wrong in its verdict, not only in its digits.

#### (e) Drafted sentences

**Mtmr11.** "The Mtmr11 knockdown shifts 131 of the 173 sex-polarised zonation
networks (nominal p < 0.05), and fourteen of them more strongly than its own, so
the lipid response is not specific to the MTMR11 network in any descriptive
sense; after removing the per-knockdown and per-network marginals, the
own-network effect nonetheless remains further negative than 10,000 lipid-label
permutations allow (double-centred residual -2.81, one-sided p < 1e-4, BH
q = 5.0e-4)."

**Cyp2c38.** "Cyp2c38 is the one arm that is specific on every reading: its
knockdown reverses its own in vivo lipid associations (ULM -3.13, p = 1.9e-3),
its own-network score is the most negative in both its row and its column of the
five-by-five design matrix, and the effect survives double-centring against the
766-gene network (residual -1.60, one-sided permutation p = 1.9e-3, BH q = 4.7e-3)."

**Cyp2b9.** "The Cyp2b9 knockdown reverses its own in vivo lipid associations
(ULM -3.12, p = 1.9e-3) and the effect survives double-centring against the
766-gene network (residual -1.36, one-sided permutation p = 4.5e-3, BH
q = 7.5e-3), although its own-network score is not the most negative in its row:
the Mtmr11 set is moved slightly harder (-3.36)."

**Cyp2d9.** "The Cyp2d9 knockdown does not reverse its own in vivo lipid
associations (ULM +0.51, p = 0.61) and does not reach significance after
double-centring either (BH q = 0.074); it acts far more strongly on the Mtmr11
zonation network (-7.52) than on its own, and more strongly than the Mtmr11
knockdown itself does."

#### Figures

`Task1_design_5x5.pdf` (the design matrix, own-gene cells outlined, columns
labelled by nominating figure), `Task1_cross_scoring_heatmap.pdf` (both full
residual matrices) and `Task1_5x5_heatmaps.pdf` (the two per-network blocks).
Arial, PDF, house theme.

#### Caveats

- The permutation preserves the shared transfection response by construction, so
  it tests gene-lipid pairing, not independence of the arms. Task 2 is the test
  that removes the shared response itself.
- Sult3a1 and Cyp2d9 score positively on their own sets, and Cyp2b9 does so on
  its off-design zonal set. Under the fixed one-sided rule those are failures,
  not nulls; the two-sided p values (0.061, 0.12 and 0.089) show they are not
  significant in either direction.
- The 5 x 5 double-centring has four off-diagonal entries per row. It is
  reported because the task asks for it, but every z, rank and p in the decision
  table comes from the 766- or 173-column background, not from the 5 x 5.

---

## Task 2 — The shared transfection response, removed from the lipid side

### The question

Table S20 removed the shared transfection response from the **transcript** side
of the knockdown experiments. The lipid side has never had an equivalent, so
every lipid conclusion drawn from a knockdown arm has rested on a readout that
could be dominated by "this well was transfected" rather than by "this gene was
knocked down". This task measures that shared structure, removes it two ways,
and re-runs the whole of Task 1 on each corrected readout under the identical
decision rule.

### Inputs

Both readouts are tracked and neither is recomputed here: the 554 x 5 round-2
limma t matrix that Task 1 and Figures 4G/5G use, and the 758 x 5
five-enzyme matrix (column `t` of Table S15) that Figure S13A-B uses. The
networks, the tracked decoupleR scores and the tracked chain-test p values are
the same files Workflow 35 reads.

### Verification of the implementation

Three checks run before any result is printed, all passed:

| Check | Values compared | Max absolute difference |
|---|---|---|
| Closed-form zonal ULM against tracked decoupleR | 865 | 8.9e-15 |
| Closed-form global ULM against tracked decoupleR | 3,830 | 8.4e-15 |
| Raw prespecified chain tests against tracked | 25 | 1.8e-15 |

### Result (a) — the shared component is large

| Matrix | Mean off-diagonal r | PC1 share of variance |
|---|---|---|
| Round 2, 554 lipids x 5 knockdowns | 0.454 | 67.7% |
| Five-enzyme panel, 758 lipids x 5 siRNAs | 0.450 | 55.7% |

In the round-2 matrix the strongest pair is Cyp2d9 with Mtmr11 (r = 0.868) —
two arms designed against *different* networks — and the weakest is Cyp2d9 with
Sult3a1 (r = -0.113). More than two thirds of the variance in the round-2 lipid
readout lies on a single direction shared across arms. The reviewer's concern
is well founded on the descriptive numbers.

**The 24 December 2026 re-run.** The five-enzyme panel became 758 lipids in the
BMP/PG repair (`docs/corrections/2026-12-24_bmp_merged_into_pg.md`), so this task
was re-run on it. The round-2 side does not move at all: the 23 April lipidome is
one of the six the repair leaves byte-identical, and `scores_zonal_long.csv`,
`scores_global_long.csv`, `scores_5x5_design.csv`, `own_gene_specificity_readouts.csv`
and `round2_*` are unchanged, so **every verdict in Result (b) is the same table
it was**. What moved is the enzyme panel's description — mean off-diagonal r
0.445 to 0.450, PC1 55.3% to 55.7% — and the chain-test p values in Result (c),
in the same direction and with the same survival calls, the Cers6 and
negative-control p values not moving at all.

### Result (b) — which arms survive the correction

Same decision rule as Task 1: own-gene double-centred residual, one-sided
negative permutation p, BH across the five design arms, q < 0.05.

| Arm | Raw q | PC1-residual q | Mean-residual q | Verdict |
|---|---|---|---|---|
| Cyp2c38 | 5.5e-3 | 3.5e-3 | 5.7e-3 | **specific on all three readouts** |
| Mtmr11 | 5.0e-4 | 0.025 | 5.0e-4 | specific on all three |
| Cyp2b9 | 0.010 | 5.7e-3 | 0.013 | specific on all three |
| Cyp2d9 | 0.075 | 0.013 | 0.032 | **the readouts disagree** |
| Sult3a1 | 0.968 | 0.989 | 0.991 | fails on all three |

**Cyp2c38 is unaffected by the correction in either form**: own-gene ULM -3.13
raw, -3.09 after PC1, -2.78 after the mean, q between 3.5e-3 and 5.7e-3. That is
not what a transfection artefact would do, and it is the strongest single
argument against the reviewer's reading of that arm. On the deduplicated panel
the arm no longer *strengthens* under correction, as the 20 December version
reported; it is simply unmoved.

Mtmr11 survives but weakens sharply under PC1 removal (own-gene ULM -6.65 raw to
-1.10), so most of its raw magnitude *is* shared response; what remains is still
beyond the permutation null.

Cyp2b9 now passes on all three readouts (q = 0.010, 5.7e-3 and 0.013), where the
20 December version had it disagreeing between corrections.

Cyp2d9 is now the arm whose answer depends on the correction, and in the reverse
of the pattern the earlier report described: it **fails raw** (q = 0.075,
own-gene ULM +0.51) and passes only once the shared component is removed
(q = 0.013 after PC1, 0.032 after the mean). Removing a component shared across
arms turns its positive own-gene score negative; that is a statement about its
row, not evidence for the Figure 4F claim, and no claim should be made for it.

### Result (c) — the prespecified chain tests

All four prespecified (siRNA, test) pairs, on all three readouts. A test
survives if p < 0.05 and the set median stays on the same side of the reference
median as published.

| siRNA | Test | Raw p | PC1-residual p | Mean-residual p | Survives |
|---|---|---|---|---|---|
| Cers6 | C16:0 N-acyl sphingolipids | 8.8e-7 | 3.2e-6 | 2.4e-6 | yes, both |
| Scd1 | 16:1/18:1 glycerolipids | 3.3e-17 | 2.4e-10 | 8.4e-14 | yes, both |
| Sgms1 | SM | 1.2e-11 | 1.7e-17 | 2.0e-17 | yes, both |
| Sgms1 | C16:0 N-acyl sphingolipids (negative control) | 0.557 | 0.377 | 0.267 | no, as published |

Every enzyme-to-lipid test the paper makes survives both corrections with the
direction intact, and the prespecified negative control stays null throughout.
The five-enzyme panel is the part of the knockdown work least troubled by the
shared response.

**On the count.** The task brief asks for "the three prespecified set tests".
The repository records **four** prespecified pairs, the fourth being the Sgms1
negative control. All four are reported above; the discrepancy is flagged, not
resolved by dropping one.

### Drafted sentences

**For the letter.** "The lipid responses of the five round-2 arms do share a
large common component (mean pairwise r = 0.45; 68% of the variance on one
direction), and we have now removed it in two independent ways — subtracting the
leading principal component, and regressing out the across-arm mean — and
repeated every network test on the corrected readouts. The Cyp2c38 result does
not depend on that component: its own-network score is essentially unmoved by
either correction (ULM -3.13 raw, -3.09 and -2.78 after the two corrections;
permutation q between 0.003 and 0.006 throughout). The Mtmr11 and Cyp2b9 results
also survive both corrections, Mtmr11 losing most of its raw magnitude to the
shared component, while the Cyp2d9 arm is significant only after correction and
not before, so we make no claim for it."

**For the Methods.** "The shared transfection response was removed from the
lipid readouts in two ways — subtraction of the leading principal component and
regression on the across-arm mean — and all network scores and prespecified
chain tests were recomputed on each corrected readout under the decision rule
fixed for the uncorrected one."

### Figures

`Task2_shared_structure.pdf` (pairwise correlation heatmaps and scree for both
matrices), `Task2_ulm_raw_vs_residual.pdf` (own-gene score per arm on the three
readouts) and `Task2_prespecified_tests.pdf` (set against reference t per
readout). Arial, PDF, house theme.

### Caveats

- Neither residualisation is the right one in any absolute sense. PC1 removes
  the strongest shared direction whatever it is, and will take real biology with
  it where arms genuinely share a target; the mean removes exactly the component
  common to all five arms in equal measure. They are reported side by side so
  that the one case where they disagree, Cyp2b9, is visible rather than hidden
  by a choice.
- The permutation is applied to the residualised matrix, so each p is a null for
  the statistic it accompanies, not for the raw one.
- Five arms give the double-centring four off-diagonal entries per row. As in
  Task 1, every z, rank and p comes from the 766- or 173-column background, not
  from the 5 x 5.
---

## Task 3 — Within-arm dose-response on knockdown depth

### Inputs

One cohort only. The question needs RNA and lipids from *the same wells*, and
CSB334 is the only round where they are the same wells: 24 wells, six arms
(Neg2, Cers6, Elovl3, Elovl6, Scd1, Sgms1), four wells each, with both salmon
gene counts and the 890-lipid panel. The April and March rounds measured RNA and
lipids in different plates, so no well-level pairing exists there and they were
left out rather than approximated.

| File | Shape | Supplies |
|---|---|---|
| `data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv` | 24 wells | TMM log2 CPM per well; all targeted transcripts forced through the expression filter |
| `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/*` | 758 lipids x 24 wells | log2 TIC-normalised intensities, read through `ekd_inputs()`/`ekd_merge()` |

### Plan, fixed before results

Four prespecified target-set pairings, taken from the repository's own enzyme
chain tests, not invented here: Cers6 to C16:0 N-acyl sphingolipids (10 lipids
in set), Sgms1 to SM (32), Scd1 to 16:1/18:1 chain-resolved glycerolipids (255),
and the Elovl1 arm (siElovl3) to C22-C26 species (258). The membership rules are
the repository's and are unchanged; the counts are what those rules select from
the panel, so they moved with the 24 December repair — 33, 251 and 247 on the
pre-repair panel, the SM set losing `SM(32:1;O2)`, which that repair merges into
`SM(18:1;O2/14:0)` as one compound. **Elovl6 was skipped**:
it has no prespecified lipid set anywhere in the repository or the task brief,
and inventing one after seeing the data is exactly what the ground rules forbid.

The readout per well is the set score (mean of the set minus mean of its
background), the predictor is the well's own log2 CPM of the target gene. Three
models per arm, all stated in advance:

- `primary_block_adjusted` — the arm's 8 wells (4 knockdown, 4 Neg2), plate
  block adjusted;
- `no_block` — the same 8 wells without the block term;
- `within_arm_only` — the 4 knockdown wells alone.

And four pooled estimates: a random-intercept model over all wells, the same
with arm as a fixed effect, a fixed-effect model over **treated wells only**, and
a DerSimonian-Laird meta-analysis of the four within-arm slopes.

Decision rule: a dose-response is present if the slope is in the direction the
knockdown predicts and its 95% interval excludes zero **in the within-arm
models**, where the knockdown-versus-control contrast cannot contribute.

### Result — the design carries almost no dose information

Within each arm, the spread of knockdown depth is 5 to 30 times smaller than the
knockdown effect itself (log2 CPM):

| Arm | Treated-well range | Treated-well sd | Arm minus Neg2 |
|---|---|---|---|
| Cers6 | 0.153 | 0.067 | -1.96 |
| Elovl1 (siElovl3) | 0.205 | 0.098 | -1.99 |
| Scd1 | 0.299 | 0.151 | -4.66 |
| Sgms1 | 0.826 | 0.352 | -2.70 |

The per-arm models split cleanly on that fact. The block-adjusted model over all
8 wells gives a positive, significant slope in every arm (Cers6 1.364,
p = 3.3e-4; Elovl1 0.107, p = 1.0e-2; Scd1 0.260, p = 3.8e-3; Sgms1 0.417,
p = 3.0e-3) — but those 8 wells include the arm's 4 Neg2 controls, so the slope
is the knockdown-versus-control contrast re-expressed on a CPM axis, **not** a
dose-response. Restricted to the 4 treated wells, every slope reverses sign and
none is distinguishable from zero:

| Arm | Within-arm slope | 95% CI | p |
|---|---|---|---|
| Cers6 | -0.504 | -8.91 to 7.90 | 0.82 |
| Elovl1 (siElovl3) | -0.278 | -1.59 to 1.03 | 0.46 |
| Scd1 | -0.076 | -0.417 to 0.265 | 0.44 |
| Sgms1 | -0.048 | -1.102 to 1.005 | 0.86 |

The pooled estimates disagree with each other on the same 16 wells, which is
itself the finding. The two all-well models both give +0.390 (lme4
p = 6.0e-7, **singular** random-effect fit; lm p = 4.3e-6), and both are the
contrast again. Treated wells only gives **-0.079 (95% CI -0.457 to 0.300,
p = 0.66)**. The meta-analysis of the four within-arm slopes gives -0.086
(95% CI -0.229 to 0.058, p = 0.24, tau-squared = 0), and each of those
slopes rests on 2 residual degrees of freedom, so that interval is far narrower
than the data support. Neither pooled within-arm number should be quoted.

Those figures are the 24 December 2026 re-run on the repaired CSB334 lipid
table (758 lipids instead of 744; `docs/corrections/2026-12-24_bmp_merged_into_pg.md`).
The meta-analysis moved from -0.139 (p = 0.016) to -0.086 (p = 0.24) and the
treated-well slope from -0.093 (p = 0.59) to -0.079 (p = 0.66). The task was
already a negative under its own decision rule and remains one; the 0.016 that
the 20 December run produced, and that this section has always said must not be
quoted, is no longer there to be misread.

**Under the fixed decision rule this task is a negative: there is no within-arm
dose-response in any of the four prespecified pairings.** The honest reading is
not that depth and lipid change are unrelated, but that four wells spanning
0.15 to 0.83 log2 CPM cannot detect a relationship of any plausible size.

### Drafted sentence

"Knockdown depth varies little between replicate wells of the same arm (log2 CPM
range 0.15 to 0.83, against arm-versus-control differences of 2.0 to 4.7), and
within treated wells the set score shows no dependence on residual target
expression in any of the four prespecified enzyme-to-lipid pairings (pooled
slope -0.08, 95% CI -0.46 to 0.30); the design therefore supports a
knockdown-versus-control comparison but not a dose-response one."

### Figures

`Task3_dose_response.pdf`: set score against the well's own target log2 CPM, one
facet per arm, treated and control wells distinguished, both the all-well and the
within-arm fits drawn so the difference between them is visible.

### Caveats

- CSB334 only. Any statement about dose-response in the March or April rounds is
  outside what the data allow.
- Elovl6 is absent by design, not by oversight (no prespecified set).
- The lme4 pooled fit is singular: four arms give no usable random-intercept
  variance. It is reported with that flag rather than dropped.

---

## Task 4 — The target-expression gate, applied symmetrically

### The question

The manuscript sets aside one failed knockdown arm because the target was not
expressed in culture. If low culture expression makes an arm uninterpretable, it
must do so for the arms that succeeded too. This task applies that gate to every
arm at once.

### Inputs

All tracked. Table S19 supplies control-well CPM on one definition for all 27
arms; the two March lipidomics files and the tracked April lipid t-table supply
the knockdown responses; the global (Figure 4) and the four zonal (Figure 5)
networks supply each gene's in vivo lipid set; the FCG hepatocyte zonal
pseudobulks (20,123 genes x 86 pseudobulks) supply in vivo CPM; the March RNA-seq
counts and the tracked shared-response summary supply the off-target burden.

### Plan, fixed before results

**Concordance** is the matched-lipid ULM of an arm against its own gene's in vivo
set, computed by the repository function that produces Figures 4G and 5G
(`fig3fg_matched_ulm`). The round-1 lipidomics are fitted the same way the other
rounds were — log2 intensities, limma with one coefficient per siRNA and an
additive replicate block, each siRNA against its round's own lipidomics control
(luciferase on 19 March, where no Neg2 lipid wells were run; Neg2 on 25 March).
The whole-matrix variant that Table S9 reports is computed alongside and written
out separately, so the two are never mixed. Which network supplies a gene's set
is fixed by the round it was picked for: the 19 March P450s and the April
Figure 3 candidates against the global network, the 25 March zonation candidates
and the April Figure 4 candidates against the zonal network of their own context.

**Gate**: an arm is interpretable if its control-well CPM is at least 5. The
manuscript's own 0.1 CPM threshold is reported beside it as a sensitivity.
**Hit**: matched-lipid ULM negative with nominal p < 0.05.

### Verification of the implementation

The same code reproduces every tracked round-2 score it can be checked against —
the two matched-lipid panel values of Figures 4G and 5G and the five
whole-matrix design scores of Workflow 35 — to a maximum absolute difference of
**5.3e-15** over 7 values (`reproduction_check.csv`).

### Result (b) — the gate removes the paper's own positives

Fifteen of the sixteen network-validation arms can be scored (Abcb1a carries no
lipid edges in either network). Seven are hits.

| Set | Arms | Hits | Hit rate |
|---|---|---|---|
| All scored network-validation arms | 15 | 7 | 0.467 |
| Interpretable only (control CPM >= 5) | 6 | 2 | 0.333 |
| Excluded by the 5 CPM gate | 9 | 5 | 0.556 |
| Sensitivity: the manuscript's own 0.1 CPM threshold | 12 | 5 | 0.417 |

**The gate removes five of the seven hits.** Among them are both Cyp2c38 arms —
the single validation the paper leans on hardest (19 March ULM -5.07,
p = 1.1e-6 at 0.043 CPM; 23 April -3.39, p = 8.3e-4 at 0.248 CPM) — and both
Cyp2b9 arms. The one arm the manuscript excludes for non-expression, Sult3a1 on
25 March at 0.000 CPM, is itself a **hit** (-4.10, p = 5.4e-5). Applied
symmetrically, the criterion discards the result it was introduced to protect
and keeps a failure it was introduced to excuse.

### Result (a) — culture expression does not track liver expression

The Figure 3 P450s are among the most abundant genes in hepatocytes in vivo and
effectively absent in culture: Cyp2c38 1,151 CPM in vivo against 0.04-0.25 in
control wells, Cyp2b9 1,145 against 1.3-1.8, Cyp2d9 197 against 1.9-3.3. Mtmr11
runs the other way (5.5 in vivo, 98-109 in culture). A gate on culture
expression is therefore a gate on which biology survives plating, not on which
knockdown is informative.

### Result (c) — expression does not predict concordance

Spearman between control-well CPM and concordance score: **rho = 0.564
(n = 10 round-1 arms, p = 0.096)** and **rho = 0.164 (n = 15 scored arms,
p = 0.56)**. There is no relationship in these data, in either direction. The
premise of the expression gate is not supported by the experiment it is applied
to.

### Result (d) — off-target burden, every arm

Computed on one definition across all three rounds (round 1 fitted here for the
first time; round 2 from the tracked shared-response summary). Target-specific
genes = significant at FDR < 0.05 with |residual log2FC| > 1 after removing the
across-arm mean.

| Round | Arm | FDR<0.05 | r with shared | Interferon median log2FC | Target-specific |
|---|---|---|---|---|---|
| 2025-03-19 | Luc (control siRNA) | 6,349 | 0.536 | 2.22 | 788 |
| 2025-03-19 | Cyp2b9 | 7,021 | 0.752 | 1.43 | 873 |
| 2025-03-19 | Cyp2b13 | 5,374 | 0.683 | 0.65 | 553 |
| 2025-03-19 | Cyp2c38 | 2,309 | 0.679 | 0.59 | **72** |
| 2025-03-19 | Cyp2d9 | 6,569 | 0.653 | 1.15 | 701 |
| 2025-03-25 | Sult3a1 | 4,126 | 0.778 | 0.84 | 232 |
| 2025-03-25 | Abcb1a | 2,975 | 0.810 | 0.60 | 60 |
| 2025-03-25 | Cyp2a4 | 5,965 | 0.684 | 0.41 | 568 |
| 2025-03-25 | Mtmr11 | 4,716 | 0.824 | 1.35 | 159 |
| 2025-03-25 | Mindy3 | 4,508 | 0.824 | 0.76 | 193 |
| 2025-03-25 | Esco2 | 2,207 | 0.725 | 0.50 | 91 |
| 2025-03-25 | Kitl | 4,101 | 0.767 | 0.13 | 241 |
| 2025-04-23 | Cyp2b9 | 10,704 | 0.815 | 1.61 | 803 |
| 2025-04-23 | Cyp2c38 | 7,304 | 0.785 | 0.92 | **97** |
| 2025-04-23 | Cyp2d9 | 10,776 | 0.773 | 1.27 | 764 |
| 2025-04-23 | Sult3a1 | 9,490 | 0.744 | 0.98 | 431 |
| 2025-04-23 | Mtmr11 | 10,256 | 0.883 | 0.98 | 173 |

Two things follow. **Cyp2c38 carries the lowest off-target
burden of any targeting arm in both rounds it was run in** (72 and 97
target-specific genes, against 873 and 803 for Cyp2b9) — the arm the paper leans on is the cleanest one,
not a lucky one. And the 19 March **luciferase control siRNA shows the strongest
interferon response of the whole round** (median log2FC 2.22, 788 genes past the
residual threshold), which places the shared response on transfection itself
rather than on any particular siRNA.

### Addendum, 19 December 2026 — the burden across every RNAi arm in the paper

Part (d) now covers all 27 RNA-seq arms, the two later enzyme cohorts included,
by reusing their tracked genome-wide limma tables (Tables S20a and S20b) on the
same burden definition rather than refitting them.

| cohort | arms | target-specific genes | mean interferon log2FC |
|---|---|---|---|
| 19 and 25 March (round 1) | 11 targeting + 1 control | 60 (Abcb1a) to 873 (Cyp2b9) | +0.13 to +2.22 |
| 23 April (round 2) | 5 | 97 (Cyp2c38) to 803 (Cyp2b9) | +0.92 to +1.61 |
| CSB334 | 5 | 48 (Sgms1) to 582 (Cers6) | +0.40 to +1.68 |
| CSB336 | 5 | 71 (Pld1) to 1,096 (Rxra) | −0.33 to +0.43 |

Two results carry weight for the letter.

**The burden is a property of the siRNA, not of the experiment.** The five genes
transfected in both round 1 and round 2 keep the **identical rank order** of
target-specific genes across two independent transfections (Spearman rho =
1.00): Cyp2c38 lowest in both (72 and 97), then Mtmr11 (159 and 173), Sult3a1
(232 and 431), Cyp2d9 (701 and 764), Cyp2b9 (873 and 803). The two arms whose
lipid predictions validate are the two cleanest, in both rounds independently.

**The shared component is a response to transfection, not to targeting.** In the
19 March round the strongest interferon induction came from the **non-targeting
luciferase control** (median log2FC +2.22) rather than from any targeting siRNA
(+0.59 to +1.43). The control is not a clean baseline, which is the sharpest
available answer to the reviewer's concern that the lipid shifts are indirect.

Significance counts depend on replicate number, which differs between
experiments, so counts are comparable within an experiment and the reproducible
ranking is the stronger claim.

### Result — the round-1 values quoted in the reviewer letter

The letter's round-1 figures do not match either statistic recomputed from the
tracked lipidomics:

| Gene | Letter | Matched-lipid (here) | Whole-matrix (here) |
|---|---|---|---|
| Sult3a1 | -3.45 | -4.104 | -4.023 |
| Mtmr11 | -2.93 | -3.966 | -3.723 |
| Cyp2c38 | -2.89 | -5.068 | -4.957 |
| Abcb1a | +4.42 | not scorable | not scorable |

All three signs and the ordering agree, but the magnitudes do not, and Abcb1a is
in neither network so no ULM of either kind exists for it. The letter's numbers
are therefore from a pipeline that is not in the repository. **This is an open
item for the letter, not something to reconcile here**: the values above are the
ones that trace to tracked files. Separately, the letter's Mtmr11 figure of
-6.79 is the whole-matrix score; the matched-lipid score over the same 325
lipids, the statistic Table S19 and Figure 4F now report, is -7.192
(p = 4.5e-12).

### Drafted sentences

**Replacing the expression excuse.** "Target abundance in culture bears no
relation to whether a knockdown reverses its in vivo lipid
associations (Spearman rho = 0.16, p = 0.56, across fifteen arms), and the genes whose zonal biology the
network describes are largely lost on plating: Cyp2c38 and Cyp2b9 are among the
most abundant hepatocyte transcripts in vivo yet sit below 2 CPM in control
wells. We therefore do not use culture expression to admit or exclude arms."

**Resting the Cyp2c38 case elsewhere.** "The Cyp2c38 arm reverses its in vivo
lipid associations in both rounds it was run in (ULM -5.07 and -3.39), with the
lowest off-target burden of any targeting arm in either round (72 and 97
target-specific genes); the same direction is seen in the hepatocyte-specific
knockout and in the matched proteomics, which do not depend on transfection at
all."

### Figures

`Task4_gate.pdf`: concordance against control-well CPM for every scored arm,
the 5 CPM gate marked, hits filled.

### Caveats

- The 19 March lipid contrasts use luciferase as the control because that round
  ran no Neg2 lipid wells; its RNA contrasts and its Table S19 CPM use Neg2, as
  every other round does. The luciferase arm is reported in the burden table but
  kept out of the shared-component mean.
- The March rounds have two replicates per arm. Their FDR counts are
  correspondingly less stable than the April ones and are not compared across
  rounds on absolute scale, only within a round.
- The 5 CPM gate is one threshold. It was fixed before any hit rate was computed
  and the manuscript's own 0.1 CPM threshold is reported beside it; neither was
  revised after seeing the outcome.

---

## Task 5 — Within-sex gene-lipid correlations

### The question

Every edge of the Figure 3 network is a Pearson correlation across 43 FCG
animals whose dominant axis of variation is gonadal sex. A gene that is high in
males and a lipid that is high in males will correlate strongly whether or not
they have anything to do with each other. This task recomputes every edge
within each sex and as a partial correlation adjusting for gonadal sex, and
splits each edge's covariance into its between-sex and within-sex parts.

### Inputs

The edges are the tracked ones; only the coefficient is recomputed, from the
two matrices Workflow 04 used — the hepatocyte pseudobulk `scaled_RNA` split
files and the cleaned FCG lipid table — over the same 43 paired animals
(21 gonadal females, 22 gonadal males). All 706 targets of the tracked network
are present in the lipid table, so all 540,796 edges are recomputed.

### Verification of the implementation

| Check | Values compared | Max absolute difference |
|---|---|---|
| Recomputed vs tracked Figure 3 edge coefficients | 540,796 | 1.1e-13 |
| Recomputed vs tracked Figure 4G / 4G matched-lipid ULM | 2 | 4.0e-15 |

The within-sex numbers below are therefore the same quantity as the published
one, measured in a subset, and not a reimplementation of it.

### Plan and decision rule, fixed before any result

Four coefficients per edge: pooled (43), female (21), male (22), and partial
(43, both variables residualised on the gonadal-sex indicator, which for a
binary covariate is the sex-adjusted correlation). The rule, fixed in advance:
the pooled network rests on shared sex bias rather than within-sex coupling if,
over the edges the published network would display (pooled |r| >= 0.65), **both**
the median |within-sex r| is below 0.30 **and** fewer than 25% of those edges
keep |r| >= 0.65 in both sexes.

### Result (b) — the verdict is shared sex bias, on both criteria

| Stratum | Edges at \|r\| >= 0.65 | Median \|r\| | Median \|r\| under independence | r with pooled | Median \|r\| on the displayed edges |
|---|---|---|---|---|---|
| pooled (43) | 11,909 | 0.195 | 0.106 | 1 | 0.711 |
| female (21) | 2,709 | 0.172 | 0.156 | 0.403 | 0.227 |
| male (22) | 6,406 | 0.189 | 0.152 | 0.438 | 0.253 |
| partial, sex adjusted (43) | 672 | 0.135 | 0.107 | 0.550 | 0.200 |

On the 11,909 displayed edges the median |within-sex r| is **0.239** (rule:
< 0.30) and only **0.9%** keep |r| >= 0.65 in both sexes (rule: < 25%). Both
criteria are met, so the fixed verdict is **shared sex bias**.

The "median |r| under independence" column is the median |r| a stratum of that
size produces when nothing is going on at all. Across all 540,796 edges the
within-sex medians (0.172 and 0.189) sit barely above that noise floor (0.156
and 0.152): within a sex, the network as a whole is close to what independent
data would give. On the displayed edges the within-sex coefficients are
distinguishably above noise (0.227 and 0.253 against 0.15), so the signal does
not vanish entirely — but it falls by two thirds from 0.711, and the
sex-adjusted partial network keeps only 672 of 11,909 edges past the threshold.

A small number of edges have no coefficient in one sex because the gene has no
variance there (2,118 edges over 3 genes in females, 2,824 over 4 genes in
males). They are carried as missing and counted, never dropped silently.

### Result (a) — the Figure 4 zonal networks are already within-sex

The zonal networks are not pooled across sex and never were. Each is built
inside one gonad type and one zone — `05_zonation_analysis_legacy.R` correlates
the `Pericentral_Ovaries` columns against the lipids of those same animals — so
"recompute them within sex" has no content for them.

That design was checked rather than taken on trust: the `cormat_ova_central`
edges were recomputed from the tracked zone pseudobulk counts over the 21
ovaries-pericentral animals alone, giving **r = 0.981 against the published
weights** with a median absolute difference of 0.014 over 12,002 edges.

**Withdrawn, 19 December 2026 — there is no repository gap here.** This section
first reported that exact reproduction was impossible because the published
zonal networks were built from `data/RNA/scaled_RNA_zonation.csv`, which is
absent from the repository. That finding was wrong and is withdrawn; Task 5b
establishes the correction. The absent path is a template string inside
`05_zonation_analysis_legacy.R` (line 83) that `zmu_runtime05` rewrites to the
run's input directory before the engine is sourced, so it is never read as
written. The matrix is tracked at
`data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`, and Workflow 05's
default input regenerates it from the tracked pseudobulk transport in any case.
Recomputing from the tracked matrix returns **all 18,173 published
`cormat_ova_central_full` weights exactly** (max absolute difference 1.5e-13,
r = 1.000000). The r = 0.981 above is the agreement of
the zone pseudobulk *counts*, a different normalisation chosen here as a
substitute; it measures that substitute, not the repository.

### Result (c) — the validation scores do not survive the within-sex networks

The matched-lipid ULM of each round-2 arm, scored against each version of the
network, with nothing else changed:

| Arm | Tracked / pooled | Female network | Male network | Partial network |
|---|---|---|---|---|
| Cyp2c38 | **-3.39** (p = 8.3e-4) | +0.70 (p = 0.48) | -1.04 (p = 0.30) | -0.66 (p = 0.51) |
| Cyp2b9 | **-3.46** (p = 6.6e-4) | **+3.28** (p = 1.2e-3) | +0.34 (p = 0.73) | **+3.25** (p = 1.3e-3) |
| Cyp2d9 | +0.72 (p = 0.47) | **-4.72** (p = 4.3e-6) | **-3.22** (p = 1.5e-3) | **-3.77** (p = 2.2e-4) |

This is the sharpest negative in the whole set and it has to be reported as
one. The Cyp2c38 concordance, the paper's strongest in vitro validation, is
carried by the across-sex component of the network: against a network built
within either sex, or adjusted for sex, it is null. Cyp2b9 reverses sign and
becomes significantly *positive*. Cyp2d9, which the paper reports as the
failed arm, is the one that scores strongly in every within-sex network.

Figure 5F is unaffected by this analysis for the reason given in (a): its
network is already within-sex.

Note what this does and does not say. It does not overturn Task 1 or Task 2,
which test a different thing — whether a knockdown's lipid response is specific
to its own gene *given* the published network. It says that the published
network's weights, for these three genes, encode the sex difference rather than
a within-sex gene-lipid relationship, so a knockdown that moves lipids along
the sex axis will score well on it.

### Result (d) — which classes are most sex-driven

Median between-sex share of the edge covariance, by lipid class:

| Highest | Share | | Lowest | Share |
|---|---|---|---|---|
| SHexCer | 0.991 | | DG | 0.387 |
| GM3 | 0.955 | | FA | 0.343 |
| SM | 0.948 | | LPS | 0.315 |
| Hex3Cer | 0.938 | | MLCL | 0.299 |
| LPA | 0.900 | | LPG | 0.148 |
| HexCer | 0.897 | | | |

The sphingolipid and glycosphingolipid classes — exactly the classes the paper's
sex-difference story rests on — are the ones whose gene-lipid covariance is
almost entirely the sex difference. Glycerolipids and free fatty acids retain
the most within-sex covariance.

### Result (e) — the interpretation, as a result

**Drafted paragraph.** "The gene-lipid associations we report are properties of
the contrast between gonadal sexes rather than of variation within either sex.
Recomputing every edge of the network separately in the 21 gonadal females and
the 22 gonadal males leaves 0.9% of the displayed edges above the threshold used
to draw it, and the median coefficient on those edges falls from 0.71 to 0.24,
close to what independent data of this size would give. The same holds after
adjusting for gonadal sex directly. We therefore read these edges as
co-regulation: gonadal sex sets both the transcript and the lipid, and the
network describes which genes and which lipids move together when it changes,
not which gene controls which lipid within an animal. The sphingolipid and
glycosphingolipid classes, where the sex difference is largest, are also the
classes in which the within-sex covariance is smallest."

### Figures

`Task5_within_sex.pdf`, two pages: every edge's pooled coefficient against its
coefficient in each stratum (hexbin, log colour scale), and the median
between-sex covariance share per lipid class.

### Caveats

- 21 and 22 animals give a noise floor of |r| about 0.15. The within-sex
  analysis cannot distinguish a weak real association from none, and that limit
  is stated in the table rather than left implicit.
- The partial correlation adjusts for gonadal sex only. It does not adjust for
  sex chromosome complement, which the FCG design varies independently.
- The covariance decomposition is exact and assumption-free, but a large
  between-sex share is not by itself evidence against a causal within-sex
  relationship; it says where the variance that produced the coefficient came
  from.
- The 0.981 agreement for the Figure 4 networks is not a limit of the
  repository. It is the agreement of the substitute matrix used here (zone
  pseudobulk counts). From the tracked scaled matrix the reproduction is exact;
  see the withdrawal note in (a) and Task 5b.

---

## Task 5b — The sex axis: its rank, and what the network identifies on top of it

Added 19 December 2026, after Task 5 was committed, in response to the
observation that co-regulation may be the biology rather than the confound.
This is a labelled post-hoc extension. It carries no decision rule, and Task 5's
verdict — fixed before its numbers were seen — is not revisited.

Script: `scripts/workflows/39b_sex_axis_rank_and_identifiability.R`
Outputs: `results/revision_controls/task05b_sex_axis_rank/`

### Why Task 5's verdict answers a narrower question than it sounds like

Two readings survive Task 5's four coefficients, and no correlation can separate
them, because both predict exactly what Task 5 observed:

- **Shared bias.** Gonadal sex raises gene G and, separately, raises lipid L.
  They have nothing to do with one another.
- **Co-regulation.** Gonadal sex raises G, and G raises L. The edge is real and
  causal, mediated by sex, and vanishes within a gonad because sex is where G's
  variance lives.

Task 5's rule was built to detect the first and cannot exclude the second. This
task therefore asks the two questions that do have answers: how much the pooled
network carries beyond two per-feature sex-bias vectors, and how much
within-gonad variation there was to detect coupling with at all.

### Correction of record — the Figure 4 repository gap is withdrawn

Task 5 reported that the zonal networks were built from
`data/RNA/scaled_RNA_zonation.csv`, which is absent, and so were not exactly
recomputable from the public repository. That was wrong on three counts.

1. The absent path is a **template string** inside
   `05_zonation_analysis_legacy.R` (line 83). `zmu_runtime05` in
   `scripts/core/zonation_update_fcg.R` rewrites it to the run's input directory
   before sourcing the engine, so it is never read as written.
2. The matrix **is tracked**, at
   `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv` (registry key
   `current_fcg_zonation_csv`), and Workflow 05's default input regenerates it
   from the tracked pseudobulk transport in any case.
3. Recomputing from the tracked matrix returns **all 21,318 published
   `cormat_ova_central_full` weights exactly**: 18,173 weights, maximum absolute
   difference **1.5e-13**, r = 1.000000.

The r = 0.981 in Task 5 (a) is the agreement of a substitute matrix — zone
pseudobulk counts, a different normalisation — and measures that substitute, not
the repository. There is no gap here, and nothing to port.

### Plan, fixed before any result was printed

With two gonad groups the between-group cross-product matrix is exactly rank
one. Writing `D` for a feature's between-group mean difference, `S` for its total
sum of squares, `n1`, `n2`, `N` for the group sizes, and
`lambda = (n1 n2 / N) D^2 / S` for the share of its variance lying between
gonads, the correlation an edge would have if its two features shared nothing
but their response to gonadal sex is

    r_axis = sign(Dx Dy) sqrt(lambda_x lambda_y),

and `r_pooled = r_axis + r_within` is exact. The point of writing it this way is
that `r_axis` is a function of **two per-feature numbers**. It cannot tell one
female-biased lipid from another, so whatever the network identifies about which
gene goes with which lipid must live entirely in `r_within`.

Reported: (i) the R-squared of `r_pooled` on `r_axis` and the share of edges
whose sign the axis already gives; (ii) whether ranking on `r_axis` alone
recovers the displayed edge set; (iii) `lambda` and within-gonad SD per feature,
and for the knocked-down arms the ratio of the between-sex difference to the
within-sex SD; (iv) whether the FCG design's independent chromosomal axis buys
any identifiability.

### Result (i) — the displayed network is almost entirely the axis

| edge set | n | R² of pooled r on the axis | median \|r_within\| | median axis share | sign given by the axis |
|---|---:|---:|---:|---:|---:|
| all tracked edges | 540,796 | 0.721 | 0.088 | 0.831 | 80.3% |
| displayed (\|r\| ≥ 0.65) | 11,909 | **0.956** | 0.050 | **0.938** | **99.7%** |

On the edges Figure 3 draws, 96% of the coefficient is the axis and the axis
alone gives the right sign 997 times in 1,000.

### Result (ii) — the axis alone redraws 70% of the figure

Ranking all 540,796 edges by `|r_axis|` and taking the top 11,909 — as many as
the published network displays — recovers **8,314 of them (69.8%)**, a Jaccard
index of 0.536, against the **262** expected if the two rankings were
independent (31.7-fold). Two per-feature vectors, carrying no pairwise
information whatever, reproduce seven tenths of the displayed topology.

The remaining 30% is the part of the figure that is not the axis.

### Result (iii) — the knocked-down genes had almost no within-sex range

| gene | λ (between-gonad share) | within-sex SD (log2) | between-sex difference (log2) | ratio |
|---|---:|---:|---:|---:|
| Cyp2b9 | 0.984 | 0.188 | −2.918 | 15.5 |
| Cyp2d9 | 0.945 | 0.365 | +2.946 | 8.1 |
| Cyp2c38 | 0.874 | 0.334 | −1.722 | 5.2 |
| Cers6 | 0.689 | 0.334 | −0.971 | 2.9 |
| Sgms1 | 0.492 | 0.391 | −0.752 | 1.9 |
| Elovl1 | 0.419 | 0.435 | +0.722 | 1.7 |
| **Scd1** | **0.160** | **1.220** | +1.041 | **0.85** |

98.4% of Cyp2b9's variance and 87.4% of Cyp2c38's variance *is* gonadal sex.
Inside one gonad there is 5 to 15 times less of these genes to correlate with
anything than the contrast that produced their published edges. **Their
within-sex nulls in Task 5 are uninformative, not negative**: the stratified
analysis asked those genes a question their variance cannot answer.

The internal control points the same way. Scd1 is the only arm with substantial
within-sex range (λ = 0.16, within-sex SD 1.22 log2), and Scd1 is the arm whose
chain test survives every correction applied in Tasks 2 to 5
(16:1/18:1, p = 1.7e-16).

Across the whole roster the asymmetry is milder — median λ is 0.076 for genes
and 0.315 for lipids, with 57 of 766 genes and 201 of 706 lipids above 0.5 — so
this is a property of the validated arms in particular, which were chosen for
sex bias, rather than of the network as a whole.

### Result (iv) — no second axis, but a nameable identifiable subset

The chromosomal (XX vs XY) contrast is genuinely independent of gonad in this
design, but it is small: median λ 0.038 (ovaries) and 0.017 (testes) for genes.
Adding both chromosomal axes to the gonadal one moves the fit from R² 0.721 to
**0.730**, and the two chromosomal axes are uncorrelated with each other
(r = −0.024) as well as with the gonadal axis. At 10 or 11 mice per cell this is
weak evidence and is reported as a measurement, not as an absence.

The useful result is elsewhere. **11,617 edges (2.15%) hold |r| ≥ 0.4 with the
same sign in both gonad types, and 1,243 of those are displayed edges, over 631
distinct genes, 213 of them among the displayed ones.** These are supported by within-gonad covariation twice over, in
two independent groups of animals, and the gonadal contrast cannot manufacture
them. Some have essentially no axis component at all: the strongest,
Chka–PG(16:0_16:0), has r = 0.827 pooled, 0.815 in ovaries and 0.891 in testes,
with an axis contribution of −0.005. They are listed in
`both_gonads_consistent.csv`.

### Reading

Task 5 and Task 5b together support a narrower and more defensible claim than
either the published framing or Task 5's verdict label.

- The claim that **gonadal sex coordinately sets hepatic gene expression and
  lipid composition** is what the between-sex covariance measures, and it stands.
- The claim that **a particular gene is coupled to a particular lipid** is not
  established by the correlation network, because 96% of a displayed edge is a
  quantity that carries no pairwise information and 70% of the topology follows
  from two vectors.
- Coupling is **not refuted** either, and for the validated arms it could not
  have been: those genes have no within-sex range to test.
- What settles coupling is perturbation, and for the arms where it was done it
  points one way: Cyp2c38 at −3.39 (p 8.3e-4), Scd1's chain test at p 1.7e-16.
- A subset of 1,243 displayed edges is identifiable from the correlations alone.

### Draft sentences for the manuscript

For the Figure 3 Results, replacing a framing in which the network's edges are
themselves the evidence:

> Because gonadal sex is the dominant axis of variation across the 43 animals,
> the correlation network is best read as a map of that axis: on the 11,909
> displayed edges the gonadal contrast accounts for 96% of each coefficient and
> determines its sign in 99.7% of cases, and ranking edges on gonadal bias alone
> recovers 8,314 of them. We therefore treat the network as a means of
> generating candidate gene-lipid relationships rather than as evidence for any
> individual edge, and test the candidates by perturbation.

And, where the within-sex control is reported:

> Recomputing every edge within each gonad type leaves 0.9% of the displayed
> edges above the display threshold. For the enzymes taken forward this reflects
> dynamic range rather than an absence of coupling: 98.4% of Cyp2b9 and 87.4% of
> Cyp2c38 expression variance lies between gonads, leaving 5- to 15-fold less
> within-gonad variation than the contrast that generated the edges. Scd1, the
> one enzyme with substantial within-sex variation, retains its lipid
> association throughout.

### Limits

- `r_axis` is exact arithmetic, not a model: the edge's coefficient with the
  within-gonad cross-product set to zero.
- Nothing here establishes causality for any edge. It says which edges the
  correlation structure could have identified on its own.
- The 1,243 two-gonad-consistent edges are selected on the same data that
  display them; they are a nameable subset, not a validated one.

---

## Task 6 — Composition-adjusted and continuous zonation

Script: `scripts/workflows/40_composition_adjusted_zonation.R`
Outputs: `results/revision_controls/task06_composition_adjusted_zonation/`

### Plan, fixed before any result was printed

The zonation-resolved analysis assigns every hepatocyte nucleus to a pericentral
or periportal pool and pseudobulks within each pool. If the two gonad types
differ in how many nuclei fall on each side of that cut, `Pericentral_Ovaries`
and `Pericentral_Testes` average over different stretches of one continuous
gradient, and a sex-by-zone interaction can arise with no sex difference in any
gene's zonal behaviour.

The published t table is refitted first and must return all 20,123 genes across
7 contrasts to within 1e-8 or the run stops. The per-animal pericentral fraction
then enters the same design as a mouse-level covariate, the published gene
selection is applied unchanged to the adjusted table, the gene-lipid step is
rerun with the correlation replaced by a partial correlation on the same
covariate, and Figure 5C is rebuilt from the adjusted assignments.

**Decision rule, fixed before the numbers.** The published sex-by-zone calls are
robust to composition if **both** at least 70% of the 173 published genes are
reselected at the published threshold **and** the Figure 6C class proportions
rank-correlate with the published ones at Spearman rho >= 0.80. One of the two
gives "mixed".

### The premise is correct: composition does differ by gonad

Pericentral fraction **0.539 +/- 0.034 in ovaries against 0.497 +/- 0.054 in
testes**, a difference of 0.042 (Welch t = 3.007, **p = 0.0048**, n = 21 and 22).
The reviewer's concern has a factual basis and is worth testing rather than
asserting away.

### Reproduction

The refit returns all 20,123 genes x 7 contrasts to **1.07e-13**, and the
published selection rule applied to that refit returns **exactly the 173
Table S13 genes**. The whole chain from the tracked zone matrix to Table S13
reproduces, so anything that moves below is the covariate and nothing else.

### Result (a) — the gene calls are unchanged, but the test is weak by design

| selection | threshold | genes | of the 173 kept | T-PC | T-PP | O-PC | O-PP |
|---|---:|---:|---:|---:|---:|---:|---:|
| published | 4.40 | 173 | 173 (100%) | 93 | 39 | 17 | 24 |
| composition-adjusted | 4.40 | 174 | **172 (99.4%)** | 94 | 39 | 17 | 24 |

One gene leaves and two enter, all three sitting on the threshold: Gaa
(interaction t −4.411 to −4.377), Cst3 (−4.386 to −4.549), Prdx5 (−4.379 to
−4.421). Across all five composition scores in the tracked table the retention
is 97.7% to 99.4%.

**This passes, and the reason it passes should be stated plainly rather than
claimed as a strong result.** The covariate is constant within a mouse, so it is
very nearly orthogonal to a within-mouse zonation contrast: the interaction t
correlates at **r = 0.9999** before and after adjustment. A mouse-level
covariate cannot absorb a within-mouse contrast, so (a) was close to forced.
The honest reading is that this particular adjustment does not disturb the gene
calls, not that the gene calls have been shown robust to composition in general.

### Result (b) — the lipid layer does move, and this is the real finding

The gene-lipid step correlates across the 21 or 22 animals of one gonad, where
the covariate varies and can act. **187 of 1,069 lipids change zonation class**
(82.5% unchanged). (Numbers of the 22 December 2026 rerun on the deduplicated
lipid panel; Figure 6C was Figure 5C when this section was written.)

| published \ adjusted | both | no assoc. | pericentral | periportal |
|---|---:|---:|---:|---:|
| both | 159 | 3 | 10 | 11 |
| no association | 3 | 467 | 37 | 42 |
| pericentral | 29 | 13 | 163 | 1 |
| periportal | 22 | 15 | 1 | 93 |

The movement is **towards more association, not less**: 520 associated lipids
become 571, and 82 lipids move out of "no association" while only 31 move into
it. Adjusting for composition does not dissolve the zonal lipid signal; it finds
more of it. The published Figure 6C is conservative in that direction.

On Figure 6C's class proportions the prespecified statistic is **Spearman
rho = 0.676** over 116 class-by-bias-by-zonation cells (Pearson r = 0.680),
**below the 0.80 the rule required**. The rule therefore returns:

**VERDICT: mixed** — 99.4% of the genes kept (rule: >= 70%), Figure 6C
rho = 0.676 (rule: >= 0.80).

Descriptively, and *not* as a revision of the rule: that rho is driven by classes
holding one or two lipids, where a single reassignment moves a proportion from 0
to 1 (DG-Ovaries and LPG-Ovaries each flip 1.000 to 0.000 on one lipid).
Restricted to the 75 cells whose class-by-bias group holds at least 10 lipids after
adjustment, **rho = 0.819**.
The largest shift in a well-populated class is FA, where pericentral-only falls
from 0.364 to 0.045 in testes and from 0.417 to 0.083 in ovaries while "both"
roughly doubles. The threshold was fixed in advance and is not moved; both
numbers are reported.

### Result (c) — the cut point is the same, the gradient is not

The tracked per-nucleus table carries a continuous zonation score for
**238,303 scorable nuclei** over the 43 mice.

| gonad | nuclei | median score | pericentral fraction | implied cut |
|---|---:|---:|---:|---:|
| Ovaries | 116,528 | 0.211 | 0.542 | −1.5e-06 |
| Testes | 121,775 | −0.019 | 0.497 | −4.4e-05 |

The binary cut falls in **the same place on the gradient in both sexes**; what
differs is the distribution of nuclei around it (KS D = 0.048,
p = 1.6e-117). So the composition difference is a real shift in where
hepatocytes sit along the axis, not an artefact of a sex-dependent threshold.
That is the version of the reviewer's concern the data can address, and it
answers it in the pipeline's favour.

### Skipped, and recorded as a repository gap

The per-gene sex-by-position spline the task also asks for is **not run**. It
needs per-nucleus expression, and the tracked pseudobulk transport
(`data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`) declares
`individual_nuclei: false`; the only per-nucleus file in the repository carries
scores, not counts. Per the ground rules it is skipped rather than approximated
from the binary pseudobulks.

**This is a genuine gap**, unlike the Figure 4 one withdrawn in Task 5b. The
repository lets a reader verify the zonation assignment and the pseudobulk that
follows from it, but not re-bin the nuclei on a finer or continuous grid. It
limits re-analysis, not the reproduction of any published number.

### Draft sentence for the manuscript

> Gonadal types differ modestly in hepatocyte zonal composition (pericentral
> fraction 0.54 in ovaries against 0.50 in testes, p = 0.005). Including the
> per-animal pericentral fraction as a covariate leaves 172 of the 173
> sex-polarised zonation genes selected, and the continuous zonation score
> places the pericentral-periportal boundary at the same position in both
> gonadal types, so the sex-by-zone contrasts are not a consequence of
> differential binning.

### Limits

- The covariate is mouse-level and so is nearly orthogonal to within-mouse
  zonation contrasts; (a) is a weak test and is reported as one.
- The partial correlation in (b) spends one degree of freedom out of 21 or 22
  and both strengthens and weakens individual edges; the net movement towards
  more association should not be read as added evidence.
- The lipid gonad bias is not recomputed, since a bulk lipid measurement carries
  no nuclear composition.
- The per-gene continuous model is absent, not negative.

---

# Task 8 — MALDI-MSI contrasts resampled at the core and the mouse level

Revision control, 19 December 2026. Workflow `scripts/workflows/42_maldi_resampled_contrasts.R`,
plan `docs/workflow_plans/42_maldi_resampled_contrasts.md`, outputs in this directory.
Every number below comes from `task08_statistics.csv` in this directory; none is quoted from memory.

## 1. Input inventory (established before anything was computed)

Only tracked repository files were read. The read-only upload folder `DO-0012/maldi_msi` was
neither read nor written.

| File | Grain | What it carries |
| --- | --- | --- |
| `data/maldi_msi/expt4/samples.csv` | 6 rows | core → sex. Cores 01/03/05 female, 02/04/06 male. `mouse_note` on every row: **one tissue-microarray core per mouse**. |
| `data/maldi_msi/expt4/core_zone_means.csv` | 13,536 rows = 2 zone methods × 6 cores × 2 zones × 564 ions | the mean raw intensity of one ion over the tissue pixels of one core and one zone, with `n_pixels`. |
| `data/maldi_msi/expt4/notebook_results_fish.csv` / `..._leiden.csv` | 564 ions each | QC flags, Moran's I, the notebook's tests. 497 of 564 ions are unflagged under both zone methods. |
| `data/maldi_msi/expt4/pixels.csv.gz` | 550,497 pixels | coordinates, tissue flag, FISH zone, Leiden zone and **one** ion intensity, taurocholate m/z 514.28. |
| `data/maldi_msi/expt2/sections.csv` | 2 rows | one whole section per sex. |
| `data/maldi_msi/expt2/section_zone_means.csv` | 2 × 2 × 2 × 373 | per-section, per-zone mean intensity. |
| `data/maldi_msi/expt2/pixels.csv.gz` | 380,950 pixels | tissue flag, both zone calls, Cyp2f2 FISH, and **five** m/z only (the four Figure 3 lipids plus one ¹³C isotope). |

Pixels averaged into each Experiment 4 FISH-zone mean (`A_unit_audit_pixels_per_mean.csv`):
30,414–48,843 per core and zone; 477,404 zoned tissue pixels in all.

### Two gaps, declared in the plan before any result and not worked around

1. **Per-pixel intensities of the 564 Experiment 4 ions are not in the repository.** A pixel-level
   recomputation of the Figure 4I contrasts across all ions is therefore impossible from tracked
   files and was **skipped**, not approximated. What is possible — and was done — is the exact
   pixel-versus-mouse comparison for the one ion whose per-pixel values are tracked (section 5).
2. **In Experiment 4, core and mouse are the same unit** (one core per mouse, 6 cores, 6 mice).
   A core-level resample and a mouse-level resample are numerically identical, so one set of
   numbers is reported rather than the same numbers twice under two names.
   Experiment 2 has one mouse per sex, so no between-mouse resample exists there at all.

## 2. The premise checked first: Figure 4I is already a mouse-level analysis

The task was set on the assumption that the Figure 4I contrasts are computed over pixels or spots.
**They are not.** Workflow 24 takes one mean intensity per ion × mouse × zone as its unit and never
sees a pixel: per-sex zonation is a paired t-test across the 3 mice of that sex, the sex difference
per zone a Welch t-test on 3 versus 3 mice, the sex × zone interaction a pooled t-test on the
per-mouse log2 PC / PP. Every Figure 4I effect is a log2 ratio of means of per-mouse means.

Reproducing Figure 4I from `core_zone_means.csv` matches the published panel source data to
4.66 × 10⁻¹⁵ on both combined effects, and 0 of 497 ions change category (**rule R1, pass**).
So the pseudo-replication the reviewer is guarding against is not present in the published analysis.
The resampling below therefore tests something else and more useful: whether six mice are enough to
hold the Figure 4I picture up.

## 3. Mouse-level (= core-level) bootstrap — Figure 4I, FISH zones, 497 unflagged ions

2,000 replicates, mice resampled with replacement within sex, pericentral and periportal of the same
mouse always kept together, `set.seed(42)`.

| Category | Published | Bootstrap median | Bootstrap 95 % interval |
| --- | --- | --- | --- |
| Female pericentral | 115 | 115 | 104 – 126 |
| Female periportal | 57 | 57 | 41 – 78 |
| Male pericentral | 22 | 21 | 15 – 34 |
| Male periportal | 41 | 41 | 30 – 62 |

Per ion: 97.8 % of the 497 ions keep their published category in at least half of the replicates
(**R2a, pass**; mean category stability 0.880, 11 ions below 0.5, minimum 0.364). Of the 235 ions in
one of the four zoned-and-sex-biased quadrants, 99.6 % — 234 of 235 — keep the sign of their combined
zonation effect in at least 95 % of replicates (**R2b, pass**; the single exception stands at 0.943).
The sex-effect sign is as stable in 221 of those 235.
Leiden zones give the same picture (`B_bootstrap_category_counts_maldi_zone.csv`:
108 [95 – 114], 66 [47 – 94], 25 [15 – 39], 41 [38 – 62]).

**The ordering of the four categories, and the female-pericentral excess that Figure 4I is drawn to
show, survive mouse-level resampling. The exact counts do not: read them as the intervals above.**

## 4. Negatives, reported in full

**Rule R3 failed.** The prespecified rule was that removing any one mouse must not change any of the
four category counts by more than 25 % of its published value. The largest relative change over the
six leave-one-mouse-out refits is **0.409** (FISH zones; 0.320 with Leiden zones), so the rule fails
and is not rewritten. Where it fails:

| Dropped | Female PC | Female PP | Male PC | Male PP | Ions changing category | Pearson r vs full (zonation / sex) |
| --- | --- | --- | --- | --- | --- | --- |
| published | 115 | 57 | 22 | 41 | — | — |
| core 01 (F) | 114 | 45 | 21 | 47 | 42 | 0.998 / 0.985 |
| core 03 (F) | 118 | 63 | **31** | 41 | 43 | 0.998 / 0.994 |
| core 05 (F) | 118 | 67 | 17 | 35 | 54 | 0.999 / 0.991 |
| core 02 (M) | 119 | 64 | 22 | 32 | 35 | 0.999 / 0.992 |
| core 04 (M) | 114 | 69 | 19 | 41 | 32 | 0.999 / 0.995 |
| core 06 (M) | 113 | 53 | 19 | 47 | 35 | 0.999 / 0.986 |

The failure is driven by the two smallest categories — male pericentral (22 ions) moves to 31 when
female core 03 is dropped, and female periportal (57) moves between 45 and 69. The large category,
female pericentral, moves only between 113 and 119. The underlying continuous effects barely move at
all (Pearson r ≥ 0.998 for zonation, ≥ 0.985 for sex, in every refit): what is fragile is the
hard threshold rule (|zonation| > 0.05, |sex| > 0.2) applied to small counts, not the measurement.
This is the same fragility the bootstrap intervals in section 3 already show, and it is why those
intervals, rather than the point counts, are the honest summary.

**Mouse-level power is limited, as expected with three mice per sex** (`F_mouse_level_power_*.csv`,
FISH zones, BH across the 497 unflagged ions): q < 0.05 for 37 ions (female zonation), 212 (male
zonation), 43 (female vs male pericentral), 58 (female vs male periportal) and 177 (sex × zone
interaction). Smallest q values 0.043, 0.0083, 0.042, 0.021 and 0.0027. Figure 4I is a
descriptive effect-size map, not a per-ion significance claim, and the counts above are its ceiling.

## 5. Pixel-level testing is anticonservative — demonstrated on tracked data

Taurocholate (m/z 514.28, Experiment 4, all six cores, FISH zones) is the one ion whose per-pixel
values are in the repository, so the two levels can be run on exactly the same data
(`E_pixel_vs_mouse_level.csv`).

| Contrast | Level | n units | Effect (log2 ratio) | p |
| --- | --- | --- | --- | --- |
| Pericentral vs periportal, both sexes | pixel | 477,404 pixels | −0.812 | underflows double precision (< 2.2 × 10⁻³⁰⁸) |
| Pericentral vs periportal, both sexes | mouse (Figure 4I design) | 6 mice | −0.798 | 9.5 × 10⁻⁵ |
| Female vs male, pericentral | pixel | 259,838 pixels | −0.085 | 1.5 × 10⁻¹¹³ |
| Female vs male, pericentral | mouse | 6 mice | −0.110 | **0.85** |
| Female vs male, periportal | pixel | 217,566 pixels | −0.036 | 8.1 × 10⁻¹⁷ |
| Female vs male, periportal | mouse | 6 mice | −0.058 | **0.89** |

Both levels recover the same effect sizes; only the p values differ, by at least 304 orders of
magnitude on the zonation contrast (**R5, pass**). The sex contrast is the sharper lesson: at the
pixel level a sex difference of log2 −0.085 reaches p = 10⁻¹¹³, while the same data tested between
mice are flatly null (p = 0.85). That is precisely the artefact the reviewer is worried about, and
precisely the artefact the published design avoids.

For completeness, the four Figure 3 lipids in Experiment 2 are reported pixel-level only
(bottom of `E_pixel_vs_mouse_level.csv`): with one mouse per sex there is no mouse-level test to
run, and the sub-10⁻³⁰⁸ p values there are uninterpretable as between-animal evidence. Experiment 2
is already described in the manuscript as descriptive, and it stays that way.

## 6. Aggregation weighting is immaterial (R4, pass)

Weighting each mouse by its tissue-pixel count instead of equally leaves the combined effects
essentially unchanged: Pearson r = 0.9991 (zonation) and 0.99992 (sex) across the 497 ions, 8 ions
change category, and the four counts move 115/57/22/41 → 115/58/21/40. Leiden zones: r = 0.9983 and
0.9998, 24 ions change category.

## 7. The n behind Figure 4H, stated explicitly

Figure 4H is a hand-drawn schematic of the same-section MALDI-MSI + RNA FISH workflow; it has no
producing code. Its n is the n of the cohort it depicts, counted here from the tracked tables
(`G_figure4g_n.csv`):

- **Experiment 4 (the experiment behind Figure 4I and, since 19 December, Figure 4J–J):
  6 mice — 3 female (cores 01, 03, 05) and 3 male (cores 02, 04, 06) — one tissue-microarray core
  per mouse.** 550,497 MALDI pixels in all, of which 477,404 are tissue pixels assigned to a zone by
  Cyp2f2/Cyp2e1 RNA FISH. Source: `data/maldi_msi/expt4/samples.csv`, `expt4/pixels.csv.gz`.
- **Experiment 2 (the whole sections behind Figures S22A and S23A, S23C–D): 2 mice — 1 female
  (`slide2_sec3_female`) and 1 male (`slide5_sec2_male`)**, one whole section each. 380,950 MALDI
  pixels, 341,698 tissue pixels zoned by FISH. Source: `data/maldi_msi/expt2/sections.csv`,
  `expt2/pixels.csv.gz`.

This **agrees with the Table S30 row for Figure 3 panel G** ("female 3, male 3 mice … || female 1,
male 1 … | 6 mice || 2 mice"), which is confirmed, not assumed. No discrepancy was found.
Note that the 4G row of Table S30 lists both experiments because the schematic covers both; with
Figure 4J–J now drawn from Experiment 4, the primary cohort depicted is the six Experiment 4 mice.

## 8. Draft sentence for the reviewer letter

> We agree that the unit of analysis matters here, and we have made it explicit. The Figure 4I
> contrasts were never computed over pixels: each ion contributes one mean intensity per mouse and
> zone (one tissue-microarray core per mouse; 3 female and 3 male mice, 30,414–48,843 tissue pixels
> averaged into each mean), and zonation, sex and sex × zone effects are tested across mice. To
> quantify what would happen otherwise, we tested the one ion for which we retain per-pixel values
> (taurocholate) at both levels on the same data: the effect size is the same, but the p value falls
> by more than 300 orders of magnitude, and a sex difference that is null between mice (p = 0.85)
> reaches p = 10⁻¹¹³ when pixels are treated as replicates. We have added a mouse-level bootstrap
> (2,000 replicates, mice resampled within sex) of the Figure 4I categories: 115 [95 % CI 104–126]
> female-pericentral, 57 [41–78] female-periportal, 22 [15–34] male-pericentral and 41 [30–62]
> male-periportal ions, with 98 % of ions keeping their category in the majority of replicates and
> 234 of 235 quadrant ions keeping the sign of their zonation effect. Leave-one-mouse-out refits
> leave the continuous effects almost unchanged (Pearson r ≥ 0.998 for zonation) but move the two
> smallest categories by up to 41 %, so we now quote the bootstrap intervals rather than the point
> counts. Figure 4H is a schematic of this workflow; its cohort is 6 mice (3 per sex, one core each)
> for Experiment 4 and 2 mice (1 per sex, one whole section each) for the Experiment 2 whole
> sections, and we have added these n to the legend.

## 9. Files written

- `scripts/workflows/42_maldi_resampled_contrasts.R`
- `docs/workflow_plans/42_maldi_resampled_contrasts.md`
- `results/revision_controls/task08_maldi_resampling/` — `task08_statistics.csv` (3,241 statistics,
  tidy), `A_`–`G_` per-analysis CSVs, `prespecified_rules_outcome.csv`,
  `panels/Task08_resampling.pdf`, `input_provenance.csv`, `session_info.txt`, this file.

Nothing under `data/`, `results/current/`, `results/figure_panels/` or `DO-0012/maldi_msi` was
written; no figure was renumbered; no manuscript or letter text was touched.
Registration in `docs/manuscript_index.json` and `docs/workflow_dependencies.json`, and the row in
`results/revision_controls/REPORT.md`, are left to the orchestrating session.

---

# Task 9 — Formal mediation: gonadal sex → enzyme expression → lipid abundance

Script `scripts/workflows/43_mediation_sex_enzyme_lipid.R`.
Plan `docs/workflow_plans/43_mediation_sex_enzyme_lipid.md`, fixed in writing before
any estimate was printed. Seed 20261219, 10,000 bootstrap resamples.
Every number below is read from `all_statistics.csv`, `contrast_summary.csv`,
`decision_rule.csv` and `mediation_estimates.csv` in this directory. None was typed
from memory.

---

## Inputs — checked first

Mediation needs the exposure, the mediator and the outcome **in the same animal**.
Both cohorts pass on tracked repository files; no proxy, imputation or simulated
pairing was used anywhere.

| Cohort | Animals | Exposure | Mediator | Outcome | Linkage |
|---|---|---|---|---|---|
| FCG | **43** | gonadal type, 21 Ovaries / 22 Testes (XXO 10, XYO 11, XXT 11, XYT 11) | `scaled_RNA_{1,2,3}.csv`, hepatocyte pseudobulk | `Lipid_data_file_JPC_cleaned.csv`, one row per mouse | `results/current/02_.../fcg_gonad_chromosome/samples.csv` — a tracked per-mouse table carrying `rna_sample_id`, `lipid_sample_id`, `gonad`, `chromosome` |
| GDX | **22** vehicle mice | group: `f-g-v` 5, `f-s-v` 6, `m-g-v` 5, `m-s-v` 6 | `scaled_RNA_gdxhr_{1,2,3}.csv`, hepatocyte pseudobulk | `lipidomics_gdxhr.csv` columns 47–68 | mouse ID and group recovered from both the RNA metadata and the lipid column names; they agree for all 22 |

The script asserts the linkage (`stopifnot`) before estimating anything: 43 and 22
one-to-one matches, the gonadal type in `meta_data_df.csv` identical to
`samples.csv`, the GDX group in `meta_data_df_gdxhr.csv` identical to the group
encoded in every lipid column name, and strictly positive lipid intensities in
both tables (log2-transformed). The five XYT wild-type lipid rows in the FCG table
are not used. Full list with sizes and sha256 in `input_inventory.csv`; the
per-mouse table actually used is `sample_linkage.csv`.

The `mediation` package is **not installed** in this R library. The bootstrap and
the Imai sensitivity analysis are implemented directly in the workflow; nothing was
installed system-wide.

## The pairs tested — fixed before estimation

Three filters, in this order (`pair_roster.csv`):

1. **Mediators** — the a priori 97-enzyme lipid-metabolic panel
   (`data/RNA/enzyme_panel/enzyme_panel_97_list.csv`, the Figure S11 / Table S15
   panel): 97 → **89** expressed in hepatocytes → **64** also among the published
   network's 766 genes.
2. **Outcomes** — the network's 706 lipid targets: all 706 are in the FCG lipid
   table, **458** are also measured in the GDX table, so both cohorts test the
   same species.
3. **Pairs** — of 64 × 458 = 29,312 candidates, the **867** whose published
   network coefficient is |r| ≥ 0.65, the threshold the manuscript uses to display
   an edge: **23 enzymes × 208 lipids**.

Enzymes carried through: Acnat2, Acot12, Acot3, Acot4, Acot7, Acsl3, Acsl5,
Acsm2, Acss2, Cers2, Cers5, Cers6, Cyb5a, Elovl1, Elovl3, Elovl5, Fads2, Hacd3,
Oxsm, Pla2g6, Scd1, Slc27a2, Slc27a4.

**Declared before results:** filter 3 selects on a correlation computed in the FCG
animals, so the FCG estimates are post-selection and their nominal significance is
optimistic. The GDX cohort is independent of that selection and is the out-of-sample
test. This is why the prespecified rule does not let FCG alone license a claim.

## Model and inference

Linear structural equations, no exposure × mediator interaction:

```
total     Y = a1 + c  X + z1 Z + e1
mediator  M = a2 + a  X + z2 Z + e2
outcome   Y = a3 + c' X + b M + z3 Z + e3
ACME = a b     ADE = c'     total = c = a b + c'
```

`Z` is the sex-chromosome complement, a genuine measured pre-treatment covariate in
FCG because the Four Core Genotypes design crosses it with gonad; GDX is wild type,
where gonad and chromosome are confounded, so GDX carries no covariate.

Four contrasts, the same 867 pairs in each:

| Contrast | n | X = 1 | X = 0 |
|---|---|---|---|
| `FCG` (primary) | 43 | Testes | Ovaries |
| `GDX_A` (primary replication) | 12 | sham testes `m-s-v` | sham ovaries `f-s-v` |
| `GDX_B` (secondary) | 11 | testes present `m-s-v` | castrated `m-g-v` |
| `GDX_C` (secondary) | 11 | ovariectomised `f-g-v` | ovaries present `f-s-v` |

10,000 nonparametric bootstrap resamples of mice, stratified by exposure group so
group sizes stay fixed; 95% percentile CIs; two-sided bootstrap
p = 2 min(Pr(ACME\* ≤ 0), Pr(ACME\* ≥ 0)) floored at 1/B; Benjamini–Hochberg across
the 867 pairs within each contrast. **No resample was degenerate** in any contrast
(0 of 8,670,000 pair × resample cells, four times over).

Two internal checks pass to machine precision in every contrast: the exact identity
ACME + ADE = total effect (max |gap| 2.7e-15 in FCG) and the Imai closed form
`a σ1 ρ̃ / σ2 = a b` (max |gap| 1.2e-15 in FCG).

## Sensitivity over rho

For the linear–linear model, Imai, Keele & Yamamoto (2010, *Statistical Science*
25:51–71, Theorem 2), with ρ = cor(e2, e3):

```
ACME(rho) = (a σ1 / σ2) { ρ̃ − ρ sqrt((1 − ρ̃²)/(1 − ρ²)) },     ρ̃ = cor(e1, e2)
```

so the indirect effect crosses zero exactly at **ρ\* = ρ̃**, the partial correlation
of mediator and outcome given the exposure. Reported per pair in
`mediation_estimates.csv`, with the two `medsens` R² forms
(`r2_star_product` = ρ\*², residual variance; `r2_tilde_product` = ρ\*²(1−R²_M)(1−R²_Y),
total variance). A worked curve for one pair is in `sensitivity_curve_example.csv`.

---

## Result

### FCG (n = 43), the primary cohort

| Quantity | Value |
|---|---|
| Pairs with BH q < 0.05 for the ACME | **239 of 867** |
| …of those, with ACME sign matching the total effect | **238** |
| Pairs whose 95% bootstrap CI for the ACME excludes zero | 349 of 867 |
| Pairs whose 95% bootstrap CI for the **ADE** excludes zero | **740 of 867** |
| Median \|total effect\| | 1.009 log2 units |
| Median \|ACME\| | **0.170 log2 units** |
| Median \|ADE\| | **0.785 log2 units** |
| Median proportion mediated (all pairs) | **0.163** (IQR 0.042–0.361) |
| Median proportion mediated (the 238 significant pairs) | 0.415 (IQR 0.281–0.612) |

Significant pairs by enzyme: Elovl1 46, Elovl3 37, Acot12 29, Acot4 23, Cers6 18,
Acsm2 17, Oxsm 15, Acnat2 12, Scd1 12, Cers2 11, Acot3 5, Elovl5 5, Cyb5a 3,
Hacd3 3, Pla2g6 1, Slc27a4 1.

A non-zero indirect effect is therefore demonstrable for a **minority** of the pairs
the network asserts, and where it exists it is **small beside the direct effect**:
the gonadal-sex effect on a lipid survives adjustment for the enzyme almost
everywhere (740 of 867 ADEs exclude zero).

### Sensitivity (FCG)

| Quantity | Value |
|---|---|
| Median \|ρ\*\|, all 867 pairs | **0.243** (IQR 0.120–0.377) |
| Median \|ρ\*\|, the 238 significant pairs | **0.445** (IQR 0.394–0.538) |
| Pairs with \|ρ\*\| ≥ 0.5 | 100 of 867; 77 of the 238 significant |
| Median ρ\*² (residual-variance R² product), significant pairs | 0.198 |
| Median ρ\*²(1−R²_M)(1−R²_Y) (total-variance R² product), significant pairs | 0.028 |

Worked example, the largest \|ACME\| in the data — **Elovl3 → SM(18:1;O2/24:4)**:
a = +2.604, b = −0.874, ACME = −2.276 (95% CI −5.114 to −0.759), ADE = −0.990
(95% CI −2.053 to +0.896), total = −3.265, proportion mediated 0.697, bootstrap
p = 2e-4, q = 3.2e-3, **ρ\* = −0.425**. Even this, the single strongest mediation
in the dataset, is abolished by an unobserved mediator–outcome confounder
correlating the two error terms at −0.43.

### GDX, independent replication

| Contrast | n | BH q < 0.05 | nominal p < 0.05 | nominal p < 0.05 **and** FCG sign | ACME sign agreement with FCG | median proportion mediated |
|---|---|---|---|---|---|---|
| `GDX_A` sham testes vs sham ovaries | 12 | **0** | 66 | 33 (3.8%) | **55.5%** (481/867) | 0.033 |
| `GDX_B` male gonadectomy | 11 | **0** | 58 | — | 51.2% | −0.018 |
| `GDX_C` ovariectomy | 11 | **0** | 2 | — | 46.1% | −0.00005 |

The smallest BH q anywhere in `GDX_A` is 0.347 (smallest bootstrap p 4e-4). The
only signal is a weak sign agreement: 481 of 867 ACME point estimates share the
FCG sign, exact binomial p = 0.0014 against 0.5 — better than chance, but a 55% sign
match is not replication of a mediation model. The GDX cohort is small (n = 11–12),
so this is a **null with wide intervals**, not a demonstration of absence.

### The prespecified decision rule, evaluated

| Rule | Prespecified threshold | Value | Verdict |
|---|---|---|---|
| **D1** FCG: share BH-significant with ACME sign == total-effect sign | ≥ 0.50 | **0.275** | **not supported** |
| **D2** GDX_A: share BH-significant with the FCG sign | ≥ 0.25 | **0.000** | **not replicated** |
| D2 (reported only) nominal p, FCG sign | — | 0.038 | — |
| D2 (reported only) sign concordance binomial p | two-sided vs 0.5 | 0.0014 | — |
| **D3** median \|ρ\*\| over FCG-significant pairs | robust ≥ 0.50, fragile < 0.30 | **0.445** | **mixed** |

**Claim gate: CLOSED.** The letter may not assert that gonadal sex acts on the
lipidome *through* these enzymes on the strength of this analysis.

## What this does and does not establish

* It **does** show that the gonadal-sex → enzyme → lipid pathway is estimable in
  properly paired animals, and that for a minority of the network's strongest
  edges (238 of 867) a non-zero indirect effect is present in FCG.
* It **does not** show that the enzymes carry the bulk of the effect. The median
  pair has ~16% of the gonadal-sex effect running through the enzyme, and the
  direct effect remains non-zero for 85% of pairs.
* It **does not** replicate in the gonadectomy cohort at the prespecified level.
* The single-mediator model assumes no unmeasured mediator–outcome confounding.
  With a transcriptome in which thousands of genes move together with gonadal sex,
  a competing enzyme correlated with both would be exactly such a confounder, and
  the median ρ\* of 0.44 says a moderate one suffices.
* Mediator and outcome are measured at one time in the same animal, so nothing here
  establishes temporal ordering; and hepatocyte pseudobulk expression is paired with
  whole-liver lipid measurements.

## Draft sentence for the reviewer letter

> Following the reviewer's suggestion we fitted an explicit causal mediation model
> (gonadal sex → enzyme expression → lipid abundance) in the 43 Four Core Genotypes
> animals in which transcriptome and lipidome were measured in the same liver,
> adjusting for sex-chromosome complement, with 10,000 bootstrap resamples and an
> Imai-type sensitivity analysis, and repeated it in the 22 gonadectomy-cohort
> animals (plan and decision rule fixed before any estimate; Workflow 43,
> `results/revision_controls/task09_mediation/`). Across the 867 enzyme–lipid pairs
> that the a priori lipid-metabolic enzyme panel contributes to the Figure 3 network,
> 238 show an indirect effect whose bootstrap confidence interval excludes zero, but
> the median proportion of the gonadal-sex effect carried by any single enzyme is
> 0.16, the direct effect remains non-zero for 740 of the 867 pairs, the model does
> not replicate at our prespecified level in the gonadectomy cohort (0 of 867 pairs
> significant after correction; sign agreement 55%, p = 0.0014), and the sensitivity
> analysis shows the typical indirect effect is abolished by a mediator–outcome
> error correlation of only 0.44. We therefore now describe these enzymes as
> candidate effectors whose knockdown reproduces part of the lipid signature, rather
> than as the channel through which gonadal sex acts, and we have added this analysis
> as a supplementary control.

---

### Files

| File | Contents |
|---|---|
| `input_inventory.csv` | every file read, size, sha256, role |
| `sample_linkage.csv` | 65 rows: the per-mouse exposure/mediator/outcome linkage used |
| `pair_roster.csv` | the 867 pairs and their network coefficients |
| `mediation_estimates.csv` | 3,468 rows = 867 pairs × 4 contrasts, every path, interval, p, q, ρ\*, R² product and resample count |
| `contrast_summary.csv` | per-contrast counts and medians |
| `decision_rule.csv` | D1, D2, D3 against their prespecified thresholds |
| `sensitivity_curve_example.csv` | ACME(ρ) over ρ ∈ [−0.9, 0.9] for Elovl3 → SM(18:1;O2/24:4) |
| `all_statistics.csv` | 61 rows, one per statistic reported |
| `Task9_mediation.pdf` | three panels: ACME vs total effect (FCG), the \|ρ\*\| distribution, FCG vs GDX replication |
| `sessionInfo.txt` | R and package versions |

---

# Task 7 — Internal-standard renormalisation

**Question.** The lipidomics is reported after the facility pipeline's own normalisation.
Do the conclusions survive renormalising each sample to its spiked internal standards
(EquiSPLASH / SPLASH LIPIDOMIX) instead?

Script: `scripts/workflows/41_internal_standard_renormalisation.R`
Plan and decision rule, fixed before any result was printed:
`docs/workflow_plans/41_internal_standard_renormalisation.md`
Every statistic below is a row of `all_statistics.csv` (2,014 rows). No number was typed
from memory.

---

## 1. Inputs

Every MS-DIAL-style export tracked in the repository was scanned for internal-standard
rows, defined as the repository's own intake code defines them (`Metabolite name`
beginning `IS:` or `Ontology == "IS"`). The full scan is `input_inventory.csv`; the
per-cohort standard roster and its quality is `internal_standards.csv`.

| Cohort | Tracked file | IS rows | Lipids analysed | Mice / wells |
|---|---|---|---|---|
| **FCG — Figures 1–5, incl. Figure 1D** | `data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv`, and the cleaned matrix Workflow 03 reads | **0** | — | — |
| CF453 / WDSD — Figure 5 | `data/metabolomics/cf453_liver_diet_20260617/lipidomics_cf453.csv` | 14 | 1,129 | 28 |
| Cyp2c38 KO in vivo — Figure 3 | `data/metabolomics/cyp2c38ko_liver_20260609/lipidomics_cyp2c38ko.csv` | 16 | 1,237 | 32 |
| XX vs XO — Figure S2 | `data/metabolomics/xx_vs_xo_20260619/…_{pos,neg}/Normalized_TIC/` | 18 | 881 | 24 |
| Sorted hepatocytes Exp1 — S20 | `…/spatial_sorting/20261106_…/{pos,neg}/` | 20 | 914 | 20 |
| Enzyme knockdown Exp2 — in vitro | `…/enzyme_knockdown/20261111_…/{pos,neg}/` | 14 | 890 | 24 |
| Lipid treatment Exp3 — in vitro | `…/lipid_treatment/20261113_…/{pos,neg}/` | 18 | 835 | 28 |
| GDX vehicle arms | `data/metabolomics/lipidomics_gdxhr.csv` | 3 | 1,138 | 22 |
| WD cohort; earlier transfection rounds | `…/wd/lipidomics_wd.csv`, `lipidomics_{expt2,2025…}.csv` | 0 | — | — |

### The gap, stated plainly

**The FCG export carries no internal-standard rows in any tracked repository file**, so
**the Figure 1D class-level ULM cannot be re-run on an internal-standard-normalised
matrix.** The standards were spiked — they are present in every later export from the
same facility — but the FCG export the laboratory supplied has them removed upstream.
Nothing was substituted: no proxy standard, no simulated intensity, no standard
reconstructed from the endogenous data. The identical class-level ULM was instead run
under both normalisations in the seven cohorts that do carry standards, including two in
vivo mouse-liver cohorts measured by the same facility on the same platform.

The 103 standards across those cohorts are informative: each varies more across the
biological samples (CV 8.4–80.6%) than across the pooled QC injections (CV 1.1–28.7%),
and **none** of the 103 fails that test. They do carry real sample-to-sample variation.

---

## 2. What a renormalisation can and cannot do — checked, not assumed

Three arithmetic facts were predicted in the plan and then verified numerically.

1. **The pipeline normalisation is one scalar per sample.** On the one run that ships
   both a raw and a normalised export of the same injections (Exp3 positive mode, 38
   injections), the largest within-sample standard deviation of
   log2(TIC) − log2(raw) is **3.6 × 10⁻⁶**.
2. **A per-sample renormalisation therefore shifts every lipid's log2 fold change in a
   contrast by the same constant.** In the single-scalar IS arm the largest departure
   from a common shift is **1.9 × 10⁻¹⁴** across all cohorts and contrasts. (It is *not*
   zero in the mode-split and class-matched arms — 0.88 and 1.02 — because those apply
   different offsets to different blocks of lipids by construction. That is reported, not
   hidden, and it is the whole explanation for §5.)
3. **The Figure 1D class ULM carries an intercept**, so a shift common to every lipid
   leaves the class scores exactly unchanged: adding 3.7 to a probe statistic vector
   changes the ULM scores by **4.4 × 10⁻¹⁶**.

So a normalisation change cannot reorder lipids or classes by effect size. What it *can*
do is move the common offset of a contrast, change moderated t statistics through the
residual variance, and move individual lipids across the FDR boundary. Those are what
were measured.

**Reproduction of the comparator.** The `pipeline` arm is the published analysis, not a
look-alike: it reproduces `cf453_direct_diet/tables/lipid_results.csv` to
**4.8 × 10⁻¹⁴** over 5,645 lipid × contrast values, and the published Cyp2c38 KO log2
fold changes to **2.1 × 10⁻¹⁴** over 4,948 values.

---

## 3. The whole effect of renormalisation, contrast by contrast

Because the change is a common shift, one number per contrast describes it completely:
the group difference in the per-sample internal-standard offset (log2, 95% CI).

| Cohort | Contrast | neg mode | pos mode |
|---|---|---|---|
| CF453 | **sex_SD** | +0.01 (−0.27, +0.30) | +0.04 (−0.30, +0.39) |
| CF453 | **sex_WD** | +0.22 (−0.07, +0.50) | +0.59 (+0.24, +0.93) |
| CF453 | diet_female | −0.00 (−0.29, +0.28) | +0.53 (+0.19, +0.88) |
| CF453 | diet_male | +0.20 (−0.08, +0.49) | **+1.08 (+0.73, +1.42)** |
| CF453 | sex_diet | +0.21 (−0.20, +0.61) | +0.55 (+0.06, +1.04) |
| Cyp2c38 KO | all four | −0.03 to +0.00 | −0.45 to +0.09, all CIs spanning 0 |
| XX vs XO | **karyotype** | −0.04 (−0.25, +0.18) | +0.04 (−0.25, +0.33) |
| Sorted Exp1 | **sex_PP / sex_PC** | +0.22 / +0.41, CIs spanning 0 | −0.06 / +0.16, CIs spanning 0 |
| GDX | **sex_sham** | — | −0.12 (−0.61, +0.36) |

**Every sex contrast is untouched except one**: the offset is ≤ 0.22 log2 with an interval
spanning zero for the standard-diet sex contrast, the gonadectomy sham sex contrast, both
sorted-hepatocyte sex contrasts and the karyotype contrast. The exception is the CF453
sex contrast **within the Western-diet group**, +0.59 log2 in positive mode (+0.24,
+0.93) — and that is the same effect as the diet shift below, since the Western-diet
males are the group whose total lipid rises.

The place the normalisation matters is the CF453 **diet** axis in
positive mode, where the standards say the Western-diet effect is about **1 log2 larger**
than the TIC-normalised table reports in males (p = 1.2 × 10⁻⁶). That is the expected
behaviour of a total-ion-current denominator in a steatosis model: Western-diet livers
accumulate so much triacylglycerol that the total ion current itself rises, which
compresses the measured diet effect. The internal standards, which do not respond to
liver fat, do not compress it. In the class ULM this shows up as TG in the CF453 sex ×
diet interaction moving from +1.35 (q = 0.25, not significant) under the pipeline to
+4.82 (q < 0.001) under the standards — i.e. the male-specific Western-diet TG gain
becomes clearer, not weaker, when the standards are used.

---

## 4. The prespecified decision rule, as it fell

Rule, fixed in advance, applied to every headline contrast of every cohort:
**P1** class-ULM Pearson r ≥ 0.90; **P2** every class significant under the pipeline
keeps its sign; **P3** no class becomes significant with the opposite sign.
Primary arm: `IS_global` (one median-of-standards offset per sample **per ion mode**).

| Cohort | P1 (min r) | P2 | P3 | Survives |
|---|---|---|---|---|
| CF453 (Figure 7) | 0.887 | 1.00 | 0 | **no** |
| Cyp2c38 KO (Figure 4) | 0.666 | 0.778 | 2 | **no** |
| Lipid treatment Exp3 | 0.891 | 1.00 | 0 | **no** |
| Enzyme knockdown Exp2 | 0.941 | 1.00 | 0 | yes |
| Sorted hepatocytes Exp1 | 0.970 | 1.00 | 0 | yes |
| XX vs XO (Figure S2) | 0.982 | 1.00 | 0 | yes |
| GDX vehicle (3 standards) | 0.915 | 1.00 | 0 | yes |

**Three of seven cohorts fail the rule in the primary arm. That is reported as a
failure.** The threshold was not moved. Where it fails:

- **CF453**: four of five contrasts are 0.94–0.99; the failure is the sex × diet
  interaction at **0.887**, and it is driven by the TG class described in §3.
- **Exp3**: five of six contrasts are 0.96–0.98; the failure is the C24-ceramide arm at
  **0.891**, which has 26 significant lipids under the pipeline and 8 under the standards.
- **Cyp2c38 KO**: all four contrasts are 0.67–0.85, five classes change sign, and two
  classes become significant with the opposite sign. This is the clearest failure.

---

## 5. Where the failures come from, and the prespecified sensitivities

The three failures all come from the **mode split**, not from the standards themselves.
`IS_global` gives positive- and negative-mode features different offsets, so it moves one
block of lipids relative to the other; lipid classes are largely mode-specific, so that
is exactly the operation that can reorder classes. The prespecified sensitivity
`IS_pooled` — one offset per sample from all standards, the textbook meaning of
"normalise to the internal standards" and a genuine per-sample scalar — passes the same
rule, unchanged, in **six of seven cohorts**:

| Arm | What it does | Cohorts passing the rule | P1 range |
|---|---|---|---|
| `IS_global` (primary) | one offset per sample **per ion mode** | 4 / 7 | 0.666–0.982 |
| `IS_pooled` | one offset per sample | **6 / 7** | 0.900–0.999 |
| `IS_classmatched` | the standard of each lipid's own class | 1 / 7 | 0.567–0.939 |
| `IS_from_raw` | `IS_global` rebuilt from the raw areas | 2 / 3 | 0.875–0.973 |
| `facility_BMIS` | the facility's own best-matched-IS normalisation | 3 / 4 | 0.840–0.988 |
| `IS_global`, leave one standard out | each standard dropped in turn | — | worst replicate 0.657–0.992 |

Under `IS_pooled` the Cyp2c38 KO cohort goes from 0.666 to **0.990** and CF453 from 0.887
to **0.979**. The single `IS_pooled` failure is GDX, on P3 alone: the PE class in the
gonadectomy-vs-sham female contrast moves from +0.05 (q = 0.96) to −2.67 (q = 0.020) —
one class, in the three-standard cohort, on a contrast the manuscript does not report.

`IS_classmatched` fails in six of seven cohorts, as it should: it is a per-class
correction, so it *can* reorder classes, and its own constancy check (1.02) says it is not
a per-sample scalar at all. It is the wrong estimator for this question, and it was
prespecified as a sensitivity, not as the test.

`facility_BMIS` is the strongest stress test available — a per-feature internal-standard
correction computed by the facility, which can reorder lipids as well as classes. It
agrees with the pipeline at class-ULM r 0.840–0.996 and species-level t r 0.802–0.973.

---

## 6. Species level

Per-lipid moderated t statistics, `IS_global` vs `pipeline`, across all 28 headline
contrasts: Pearson r **0.798–0.983**; Spearman rho 0.778–0.991 (2,000-draw bootstrap CIs
in `all_statistics.csv`). Under `IS_pooled`, Pearson r **0.932–0.992**. Of the lipids
called significant under the pipeline, **89.8–100%** keep their sign under `IS_global`
(lowest: CF453 diet_male) and **93.4–100%** under `IS_pooled`. Restricted to the sex
contrasts, sign retention is **95.2–100%**.

The one real cost is **power, not direction**: the number of lipids at BH q < 0.05 falls
by roughly a quarter to a half (CF453 sex_SD 416 → 239; sorted-hepatocyte sex_PP 455 →
264; Exp2 Cers6 504 → 342). This is what is expected when a denominator estimated from a
handful of spiked standards replaces one estimated from ~1,000 measured features: the
offset is itself measured with error, and that error is added to every lipid in the
sample. It is a reason to prefer the pipeline normalisation, not a reason to doubt the
effects — the effects keep their size, their order and their sign.

Two published nulls are unchanged in every arm: **zero** lipids at q < 0.05 in all four
Cyp2c38 KO contrasts, and **zero** in the XX-vs-XO karyotype contrast, under both
normalisations.

---

## 7. The published statistic for the cohort that failed

The Cyp2c38 KO cohort fails the rule on a lipid-class ULM, which the manuscript does not
report for that cohort. The statistic it does report is the signed Cyp2c38 network ULM.
All five published scores **keep their sign** under the standards:

| Contrast / network | Published | This script, pipeline | `IS_global` | `IS_pooled` |
|---|---|---|---|---|
| pooled KO vs WT / pooled | −1.47 | −1.27 | −0.56 | (in `all_statistics.csv`) |
| female KO vs WT / female | −1.50 | −1.61 | −2.19 | ” |
| male KO vs WT / male | −3.96 | −3.73 | −0.17 | ” |
| female KO vs WT / pooled | +6.75 | +6.62 | +5.83 | ” |
| male KO vs WT / pooled | −5.87 | −5.69 | −4.01 | ” |

(The published fit adds limma array weights, which change t but not log2 fold change;
that is the whole difference between columns 1 and 2.) The male-network score is strongly
attenuated in the mode-split arm, from −3.73 to −0.17. That is a real attenuation and it
is reported as one.

---

## 8. Bottom line

1. **Figure 1D cannot be tested.** The FCG export has no standards. This is a gap in the
   supplied data, not a result, and nothing was substituted for it.
2. **A per-sample renormalisation is mathematically incapable of reordering lipids or
   classes**; it adds one constant to every log2 fold change in a contrast. Verified to
   10⁻¹⁴, and the class ULM absorbs such a constant exactly (10⁻¹⁶).
3. **Every sex contrast in every cohort with standards keeps its pattern**: class-ULM
   agreement is r = 0.942–0.999 and 95.2–100% of significant lipids keep their sign. The
   common offset is ≤ 0.22 log2 with an interval spanning zero everywhere except the
   CF453 sex contrast inside the Western-diet group (+0.59 log2), which is the same
   steatosis effect as point 5.
4. **The prespecified rule nevertheless fails in three of seven cohorts in the primary,
   ion-mode-split arm**, and most clearly in the Cyp2c38 KO cohort. Reported in full. The
   cause is the mode split rather than the standards: the single-scalar arm passes in six
   of seven, and the failing cohort's published statistics — zero significant lipids and
   five signed network scores — are unchanged.
5. **Where the normalisation does matter it strengthens the paper**: against the
   standards the Western-diet effect in CF453 is about 1 log2 larger than the
   TIC-normalised table shows, and the male-specific Western-diet TG gain becomes
   significant at class level rather than not.
6. **Internal-standard normalisation costs power** — a quarter to a half of the
   significant lipids — because the offset is estimated from a handful of spiked features
   rather than from a thousand measured ones.

---

## 9. Draft sentence for the reviewer letter

> We agree this is worth checking, and we have done it in every cohort where the data
> allow it. The internal standards are present in the exports of seven of our lipidomics
> cohorts — the Western-diet cohort, the Cyp2c38 knockout cohort, the XX/XO cohort, the
> sorted-hepatocyte run, both in vitro hepatocyte experiments and the gonadectomy
> cohort — but not in the export of the original Four Core Genotypes cohort, where the
> facility removed them before delivery; we therefore cannot renormalise Figure 1D itself,
> and we say so rather than substitute a proxy. In the seven cohorts where we can, we
> rebuilt each lipid matrix normalised to the spiked EquiSPLASH/SPLASH standards and
> re-ran the headline models, including the identical class-level ULM used for Figure 1D
> (new workflow 41; prespecified plan and decision rule). Because the pipeline's
> normalisation is a single scalar per sample — we verified this directly against the raw
> areas — switching denominators adds the same constant to every lipid's log2 fold change
> in a contrast, so it cannot reorder lipids or lipid classes; we confirmed this
> numerically to 10⁻¹⁴, and confirmed that the class-level ULM absorbs such a constant
> exactly. Empirically, every sex contrast in every cohort keeps its pattern: class-level
> ULM scores agree at r = 0.942–0.999 and 95.2–100% of the pipeline-significant lipids
> keep their sign, and the offset introduced by renormalisation is at most 0.22 log2 with
> a confidence interval including zero in every sex contrast but one. The two published
> nulls — no lipid
> responding to Cyp2c38 loss, no lipid differing by karyotype — hold under both
> normalisations. The one axis that does move is diet — and the one sex contrast that
> moves with it is the sex difference inside the Western-diet group, for the same reason:
> against the internal standards the
> Western-diet effect is about one log2 larger than the TIC-normalised table reports
> (male diet contrast +1.08 log2, 95% CI +0.73 to +1.42), which is what one expects when
> steatosis inflates the total ion current that the pipeline divides by, and it makes the
> male-specific triacylglycerol gain in Figure 5 clearer rather than weaker. We also
> report the costs honestly: internal-standard normalisation loses a quarter to a half of
> the significant lipids, because the denominator is then estimated from a dozen spiked
> features instead of a thousand measured ones, and our prespecified agreement threshold
> is not met in three of the seven cohorts when the two ion modes are given separate
> offsets — a correction that moves one block of lipids relative to the other and
> therefore can, by construction, reorder lipid classes. With one offset per sample, which
> is what normalising to the internal standards normally means, the threshold is met in
> six of seven. All of this, including every negative, is in Supplementary Note X and the
> accompanying table.

---

## Task 10 — Out-of-sample prediction across cohorts: dropped, not run

Dropped on 19 December 2026 by decision, after the inventory and the prespecified
plan were written but before any result existed. No scientific number was ever
produced: the permutation run was stopped during its setup phase and nothing
beyond the input inventory was written.

Recorded here so the gap is visible rather than silent. The inventory was
favourable — four cohorts with genuine per-sample pairing of expression and
lipids from tracked files (FCG 43 mice, GDX 22, WDSD/CF453 28, and 20 sorted
periportal/pericentral fractions from 10 wild-type mice on a different platform),
731 shared network genes and 270 shared lipids — so the task was dropped for
cost and relevance, not for want of data. The script, the plan with its
prespecified decision rule, and the inventory files were moved out of the
repository to `fcgl_paper/misc/records/dropped_rc10_20261219/`.

No claim in the manuscript or the response letter rests on this task.


---

## Tasks 12 and 13 — dropped, not run

Both were dropped on 19 December 2026 by decision, before either produced any
result. Recorded here so the gaps are visible rather than silent.

**Task 12, the CerS2 magnitude source.** The task was conceived as an external
anchor for a claim about zonated sphingolipid synthesis, on the strength of
CerS2 being reported as periportal. Our own data do not support that premise:
in the FCG hepatocytes Cers2 is essentially unzonated (portal versus central
t = 1.41) and only mildly male-biased (t = 3.06), while the ceramide synthase
that is strongly zonated and strongly sex-biased in our hands is Cers6
(t = 11.42 and t = -13.75). No ceramide synthase is among the 173 sex-polarised
zonation genes. The external perturbation therefore targets a different enzyme
from the one our claim concerns, and the question it would have asked has
already been answered on our own per-mouse data by Task 9 and by the C22
chain analysis. The candidate dataset was nonetheless inventoried in full
before the task was dropped, and the findings are preserved so that no one
repeats the work: GSE102938 (Bickert et al. 2018, doi 10.1016/j.bbalip.2018.04.006)
mislabels its genotypes in the GEO `condition` field, where `delHox` is the null
and `delneo` is the floxed control; its single Cers2 probe does not read as a
knockout; its mice are male and carry hepatocellular carcinoma by eight weeks.

**Task 13, human liver sex differences in GTEx v8.** Redundant. The manuscript
already carries a human comparison at hepatocyte resolution from human
single-nucleus data, and an earlier bulk human liver comparison was made and
then retired in favour of it (Workflow 09). A GTEx analysis would have been a
third human comparison, in bulk, with a worse cell-type match than the one of
record.

No claim in the manuscript or the response letter rests on either task.

---

# Task 11 — Sex-biased, GH-responsive liver chromatin behind our sex-biased and sex-polarised zonation genes

Script `scripts/workflows/46_waxman_dhs_sex_chromatin.R` (Workflow 46).
Plan `docs/workflow_plans/46_waxman_dhs_sex_chromatin.md`, fixed in writing after the
input inventory and the genome-build determination and before any estimand was
computed or printed. Seed 20261219.
Every number below is read from `all_statistics.csv`, `enrichment_tests.csv`,
`multiplicity_primary.csv`, `decision_rule.csv`, `genome_build_check.csv` and
`strain_b6_cast.csv` in this directory. None was typed from memory.

---

## The question

The manuscript reports a gonadal-sex-biased hepatocyte programme and a
sex-polarised zonation programme, and everywhere it reaches for mechanism it
reaches for published whole-liver **AR / ESR1 cistromes** (Figure S7E). The
reviewer is right that this is the weaker of the two available mechanisms: the
best-characterised driver of mouse liver sex bias is the **sex difference in the
plasma growth hormone secretion pattern** — pulsatile in males, near-continuous in
females — acting through STAT5.

Rampersaud, Connerney & Waxman (*eLife* 2023;12:RP91367) mapped that at chromatin
level: 70,211 liver DNase-hypersensitive sites (DHS), each classified for sex
specificity, for whether it opens and closes with endogenous GH pulses
(STAT5-high vs STAT5-low male liver: **dynamic** vs **static**), for STAT5
occupancy, and for its response to hypophysectomy and to a single GH injection.

## Inputs — inventoried first

28 files, 265 MB, every one with bytes and sha256 in `input_inventory.csv`,
including the 17 that were inventoried and **not** used, each with the reason.

**Used.** The eLife Supplementary File 1A reference set (70,211 DHS × 55 columns);
the four GSE130912 B6/CAST merged peak files (strain check only); and five tracked
repository files — `TableS7_AR_ERa_binding_overlap.csv` (our 20,123-gene universe,
the gonadal-sex limma `t`/`logFC`/`adj.P.Val`, the GENCODE-match flag and the AR
and ERα site flags), `TableS13_all_gene_t_statistics.csv`,
`TableS13_selected_zonation_genes.csv`, `enzyme_panel_97_list.csv`, plus the
tracked `gencode_vM23_genes_mm10.tsv.gz` and `mm9ToMm10.over.chain.gz`.

**Not used, with reasons given in full in the inventory.** eLife supplementary
files 2–10 and the eight GSE131848/GSE131852 per-sample workbooks: they are the
raw or per-sample forms of annotations that sheet 1A already carries in one
consistently processed table (supp 3, 5, 9, 10), summary tables (supp 4, 6), a
transcriptome-to-transcriptome gene list rather than the chromatin question asked
(supp 2), or a different mechanism entirely (supp 7, 8 — other TFs, histone marks,
FoxA1/2).

**Nothing needed was missing.** No part of the plan was skipped for want of a file,
and no proxy, simulation or reconstruction was used anywhere.

## Genome build — established from the files (`genome_build_check.csv`)

Required, because our gene models and the published chromatin are not on the same
assembly.

| Resource | Evidence | Build |
|---|---|---|
| eLife Suppl. 1A DHS reference | for the 14,387 DHS target-gene TSS that match exactly one protein-coding GENCODE vM23 locus on the same chromosome: median \|ΔTSS\| **187,362 bp** as given (4.7% within 1 kb) vs **27 bp** after lifting mm9 → mm10 (83.6% within 1 kb) | **mm9 (NCBI37)** |
| GSE130912 B6/CAST peaks | 76.9–84.9% of peaks overlap the DHS set in mm9; 9.4–10.0% overlap it after the DHS set is lifted to mm10 | **mm9 (NCBI37)** |
| our gene models | GENCODE vM23 | **mm10 (GRCm38)** |

The liftOver chain is a **tracked** repository resource, already used for Figure
S7E, so nothing was improvised and nothing had to be restricted for want of one.
**70,210 of 70,211 DHS lifted (100.00%)**; the one that did not was dropped, not
guessed.

## The rule — one rule, taken unchanged from Figure S7E

> A gene carries a site if any peak overlaps its GENCODE vM23 locus (all loci with
> that `gene_name`) extended by **10 kb** on both sides.

This is deliberately not a new rule. It is the rule Figure S7E uses for AR and
ERα, which is what makes the head-to-head below a fair one: same universe, same
windows, same chain, same test — only the peak set changes. 108,356 unique
(gene, DHS) pairs over 27,384 symbols.

Universe: **19,584** of the 20,123 hepatocyte pseudobulk genes match a GENCODE
vM23 `gene_name`; **2,694** male-biased, **1,348** female-biased (adj.P < 0.05),
**170** of the 173 sex-polarised zonation genes, **94** of the 97 a priori enzymes.
DHS: **2,729** male-biased (834 GH-pulse dynamic / 1,895 static), **1,366**
female-biased (7 / 1,359), **66,116** sex-independent.

---

## Result

All seven prespecified primaries survive Benjamini–Hochberg
(`multiplicity_primary.csv`); the largest adjusted p is 5.3 × 10⁻⁵.

### R1 — our gonadal-sex programme does sit at sex-biased liver chromatin. **SUPPORTED.**

| Test | Estimate | 95% CI | p | Counts |
|---|---|---|---|---|
| **P1** male-biased genes carry a male-biased DHS | OR **2.68** | 2.35–3.07 | 3.8 × 10⁻⁴³ | 347/2,694 (12.9%) vs 882/16,890 (5.2%) |
| **P2** female-biased genes carry a female-biased DHS | OR **5.97** | 5.04–7.05 | 3.9 × 10⁻⁷⁹ | 227/1,348 (16.8%) vs 598/18,236 (3.3%) |

It is directional, not a generic open-chromatin effect. The **discordant**
directions go the other way or are far weaker: male-biased genes carrying a
*female*-biased DHS, OR 0.50 (0.38–0.65); female-biased genes carrying a *male*-biased
DHS, OR 1.46 (1.19–1.79). Restricting to the authors' robust tier **strengthens**
both (OR 3.81, 3.11–4.64; and 8.20, 6.27–10.69), as it should. Adjusting for
log10 locus width changes nothing material (OR 3.31, 2.88–3.80; and 4.74, 4.00–5.61).

The continuous version is the cleanest statement of all. Across the 15,190 genes
carrying at least one lifted DHS, our gonadal-sex **t** and the gene's chromatin
sex score (log2 male/female accessibility, from the published normalised read
counts) correlate at **Spearman ρ = 0.226 (0.210–0.242), p = 1.3 × 10⁻¹⁷⁴**. Panel
C shows it is monotone across all ten deciles, from mean t = −1.01 in the most
female-accessible decile to +1.19 in the most male-accessible.

### R2 — but the association is **not** carried by the GH-responsive chromatin. **NO GH SPECIFICITY DETECTED**, and in fact it runs the other way.

Tested at DHS level **within** the 2,729 male-biased DHS, which removes gene-level
confounding entirely: does a GH-responsive subset of sex-biased chromatin land at
one of our male-biased genes more often than the rest?

| Test | OR | 95% CI | p | Counts |
|---|---|---|---|---|
| **P3a** GH-pulse **dynamic** vs static | **0.62** | 0.51–0.76 | 2.2 × 10⁻⁶ | 157/834 (18.8%) vs 515/1,895 (27.2%) |
| **P3b** **STAT5-bound** vs not | **0.57** | 0.48–0.69 | 1.0 × 10⁻⁹ | 253/1,307 (19.4%) vs 419/1,422 (29.5%) |
| **P3c** **hypophysectomy-responsive** vs not | **0.69** | 0.57–0.83 | 5.3 × 10⁻⁵ | 224/1,091 (20.5%) vs 448/1,638 (27.4%) |
| GH-injection-responsive vs not (no rule) | 0.88 | 0.73–1.07 | 0.21 | 198/858 (23.1%) vs 474/1,871 (25.3%) |
| female-biased DHS, hypox-responsive vs not (no rule) | 1.36 | 0.89–2.04 | 0.14 | 41/122 (33.6%) vs 338/1,243 (27.2%) |

Zero of the three prespecified contrasts qualify, and all three point **below 1**
with intervals excluding 1. The prespecified verdict is "no GH specificity
detected"; the honest description is an **inverse** association.

**Post-hoc diagnostics** (added 2026-12-19 after the inverted result, recorded in
§12 of the plan, carrying no decision and changing no threshold). An inverted R2
demands one question: artefact of the ±10 kb window, or in the data?

* **Not a window artefact.** The fraction of male-biased DHS that reach *any*
  GENCODE gene window is **77.7%** for dynamic (74.7–80.4) and **77.7%** for static
  (75.7–79.5); 76.5% vs 78.8% for STAT5-bound vs not. Conditioning on reaching a
  window leaves the result where it was: dynamic vs static OR 0.59 (0.48–0.74),
  STAT5-bound OR 0.57 (0.47–0.69), hypox OR 0.68 (0.56–0.83).
* **Not a distal-enhancer artefact.** Median \|distance to TSS\| is 26,122 bp for
  dynamic and 24,025 bp for static; the class mix is 96.0% / 2.0% / 1.9%
  enhancer / insulator / promoter for dynamic and 92.3% / 5.3% / 2.3% for static.
* **It is in the published data itself.** Asked entirely inside the eLife table,
  with *their* TAD-based target gene and *their* sex-bias call and none of our data:
  dynamic male-biased DHS target a male-biased gene in 14.7% of cases (123/834) vs
  17.8% for static (338/1,895), **OR 0.80 (0.63–1.00), p = 0.052**. Same direction,
  weaker — consistent with our result being a sharper read of a real property of
  the resource, not an artefact of our rule.

**What is true, and must not be overstated in either direction:** both classes of
sex-biased chromatin are enriched at our male-biased genes. Genes carrying a
**dynamic** male-biased DHS are male-biased at OR **2.28 (1.83–2.84)**; genes
carrying a **static** one at OR **2.89 (2.48–3.35)**. The GH-pulse-driven chromatin
is therefore associated with our programme — it is simply not *preferentially* so.

The continuous scores say the same thing with more nuance. Against our gonadal-sex **t**:

| Gene chromatin score | Spearman ρ | 95% CI | p |
|---|---|---|---|
| sex, log2 male / female accessibility | **0.226** | 0.210–0.242 | 1.3 × 10⁻¹⁷⁴ |
| GH pulse, log2 STAT5-high / STAT5-low | **0.010** | −0.007–0.027 | **0.23 (null)** |
| hypophysectomy, log2 hypox / intact male | **−0.073** | −0.089 to −0.056 | 3.7 × 10⁻¹⁹ |
| acute GH, log2 (hypox + GH 240 min) / hypox | **0.052** | 0.035–0.069 | 1.2 × 10⁻¹⁰ |

So the **pulse** axis is flatly null, while **pituitary dependence** and **acute GH
response** are non-null and in the GH-consistent direction (the more male-biased a
gene is in our data, the more its chromatin closes without the pituitary and
re-opens after a GH injection) — but at ρ ≈ 0.05–0.07 these are a twentieth the
size of the sex axis. And in a joint model, GH-pulse responsiveness adds nothing
at all beyond chromatin sex bias: coefficient on the sex score **1.443
(1.343–1.538)**, on the GH-pulse score **0.004 (−0.155 to 0.162), p = 0.96**.

### R3 — the sex-polarised zonation genes are at sex-biased chromatin, beyond their own sex bias. **SUPPORTED.**

| Test | Estimate | 95% CI | p | Counts |
|---|---|---|---|---|
| **Z1** the 170 zonation genes carry a sex-biased DHS | OR **4.56** | 3.24–6.34 | 9.5 × 10⁻¹⁷ | 57/170 (33.5%) vs 1,935/19,414 (10.0%) |
| **Z2** adjusted for \|gonadal-sex t\| and log10 locus width | OR **2.40** | 1.65–3.48 | 4.0 × 10⁻⁶ | 170 genes |
| **Z4a** testes-zonated genes carry a male-biased DHS | OR **3.98** | 2.49–6.16 | 3.0 × 10⁻⁸ | 27/130 (20.8%) vs 6.2% |
| **Z4b** ovaries-zonated genes carry a female-biased DHS | OR **21.0** | 10.6–41.2 | 3.4 × 10⁻¹⁶ | 19/40 (47.5%) vs 4.1% |

This was the test expected to be under-powered, and it is the one that came back
hardest. The zonation programme sits at sex-biased chromatin **of the matching
sex**, and does so over and above what each gene's own gonadal-sex bias explains.

The continuous zonation results are weaker and are reported as such: our
zone-by-sex interaction t against the chromatin sex score, ρ = 0.008
(−0.009 to 0.025), **p = 0.34, null**; against the GH-pulse score ρ = 0.035
(0.019–0.052). The one clear continuous signal is the mean difference in
interaction t between genes with and without a male-biased DHS: **+0.517
(0.364–0.671), p = 5.8 × 10⁻¹¹, n = 1,229**.

**The specificity control did not come back clean.** Our `portal_vs_Central` t —
zonation with no sex in it, which should not track chromatin sex bias at all —
correlates with the chromatin sex score at ρ = 0.039 (0.022–0.056),
p = 1.5 × 10⁻⁶. It is tiny, and six times smaller than the sex axis (0.226), but it
is not zero. Some of the zonation-to-chromatin association may therefore be a
general property of zonated loci rather than anything sex-specific, and we say so.

### R4 — the GH/STAT5 chromatin beats the steroid-receptor cistromes on our own genes. **SUPPORTED.**

Same universe, same ±10 kb rule, same liftOver chain, same Fisher test; only the
peak set changes.

| Peak set at our 4,042 sex-biased genes | % with a site | Fold enrichment (95% CI) | OR (95% CI) | p |
|---|---|---|---|---|
| **sex-biased DHS** (GH / STAT5 chromatin) | 18.0% vs 8.1% | **2.21 (2.04–2.41)** | **2.48 (2.25–2.74)** | 1.2 × 10⁻⁶⁷ |
| AR site | 28.1% vs 20.6% | 1.37 (1.29–1.45) | 1.51 (1.39–1.64) | 6.7 × 10⁻²⁴ |
| ERα site | 57.2% vs 44.0% | 1.30 (1.26–1.34) | 1.71 (1.59–1.83) | 3.5 × 10⁻⁵¹ |
| sex-**independent** DHS (specificity control) | 94.4% vs 72.2% | 1.31 (1.29–1.32) | 6.53 (5.68–7.53) | 2.5 × 10⁻²⁴³ |

The fold-enrichment lower bound for sex-biased DHS (2.04) clears both steroid
point estimates, so R4 is supported as prespecified; the odds-ratio scale, which
has no ceiling, agrees with non-overlapping intervals.

**Two things about this table must be said plainly.**

1. **Our AR and ERα recomputation reproduces Figure S7E exactly** — 1,137 of 4,042
   sex-biased genes with an AR site (28.1%), p = 6.7 × 10⁻²⁴; 2,314 (57.2%) with an
   ERα site, p = 3.5 × 10⁻⁵¹ — identical counts and p-values to the note in
   `scripts/figures/figure_s7.R`. The **fold** differs (1.37 here vs 1.27 there,
   and 1.30 vs 1.23) purely by definition: Figure S7E divides by the rate in *all*
   matched genes, this workflow divides by the rate in the *complement*. Both are
   right; they are not the same quantity. Per the house rule, the computation is
   reported and the difference flagged rather than reconciled by assertion.
2. **Do not read the control row as "AR is no better than nothing".** Its fold of
   1.31 looks like AR's 1.37, but with a 72.2% baseline the arithmetic ceiling on
   fold enrichment is 1.385, so that number is pinned against its ceiling and is
   not comparable with a fold computed at an 8% or 20% baseline. The honest version
   is the one in the OR column, where all four differ.

### Strain — are these sites open in CAST as well as B6? (descriptive, no rule)

Our Western-diet cohort is a *M. m. castaneus* × C57BL/6J F1. The GSE130912 peak
files are mm9, as the DHS are, so they were intersected directly.

| | open in B6 | open in CAST | open in both | open in CAST **given** open in B6 |
|---|---|---|---|---|
| male-biased DHS (n = 2,729) | 50.8% (48.9–52.6) | 50.9% (49.0–52.8) | 37.8% (36.0–39.7) | **74.5% (72.2–76.7)**, n = 1,385 |
| female-biased DHS (n = 1,366) | 22.2% (20.1–24.5) | 22.0% (19.8–24.2) | 12.8% (11.1–14.7) | **57.8% (52.1–63.2)**, n = 303 |

Read conservatively. The absolute rates are low because GSE130912 is a separate,
shallower merged peak list, not because half these sites are absent in B6. The
informative number is the conditional one: of the male-biased DHS detected in B6
liver, about three quarters are also detectable in CAST liver; for female-biased
DHS, about three fifths. The CAST peak list carries no differential statistics, so
it can say a site is detectable in CAST and cannot say it is sex-biased there.
Nothing in R1–R4 depends on this either way: Table S13, the source of every
gene-level statistic above, is the **FCG** cohort, not the F1 Western-diet cohort.

### Secondary, no decision rule

The a priori 97-enzyme lipid-metabolic panel: 22 of the 94 in the universe (23.4%)
carry a sex-biased DHS vs 10.1% of the rest, OR 2.72 (1.60–4.44), p = 1.9 × 10⁻⁴.

---

## The decision rule, evaluated

| Rule | Prespecified threshold | Value | Verdict |
|---|---|---|---|
| **R1** sex-bias alignment | both P1 and P2 OR > 1 with CI lower bound > 1 | P1 2.68 (2.35–3.07); P2 5.97 (5.04–7.05) | **SUPPORTED** |
| **R2** GH-responsiveness | ≥ 2 of 3 DHS-level contrasts OR > 1 with CI lower bound > 1 | 0 of 3; all three below 1 (0.62, 0.57, 0.69) | **NO GH SPECIFICITY DETECTED** |
| **R3** zonation | Z2 adjusted OR > 1 with CI excluding 1 | 2.40 (1.65–3.48), p = 4.0 × 10⁻⁶ | **SUPPORTED** |
| **R4** head-to-head | sex-biased-DHS fold CI lower bound above both steroid point estimates | 2.21 (2.04–2.41) vs AR 1.37, ERα 1.30 | **SUPPORTED** |

**Claim gate.** R1 is supported but R2 returned "no GH specificity detected", so
the gate as written is **CLOSED** on the sentence "our sex-biased programme is
associated with sex-biased, **GH-responsive** liver chromatin". The letter may say
that the programme sits at **sex-biased** liver chromatin, that it does so far more
strongly than at the AR or ERα cistromes, and that the same holds for the
**sex-polarised zonation programme** beyond its own sex bias (R3). It may **not**
say that the GH-pulse-responsive fraction is what carries it.

## What this does and does not establish

* It **does** show that our gonadal-sex-biased hepatocyte genes, defined with the
  sex-chromosome complement crossed out by the Four Core Genotypes design, sit at
  liver chromatin that is sex-biased in the matching direction — monotonically,
  across the whole transcriptome, not just at the tails.
* It **does** show the same for the sex-polarised zonation programme, and that this
  survives adjustment for each gene's own gonadal-sex bias.
* It **does** show that this association is roughly twice the size of the AR and
  ERα cistrome associations we currently cite, on an identical universe and rule.
* It **does not** show that GH drives any of it. The GH-pulse-dependent fraction of
  sex-biased chromatin is, if anything, slightly *less* associated with our genes
  than the GH-pulse-independent fraction, and this is a property of the published
  resource, not of our annotation. Pituitary dependence and acute GH response do
  track our t in the expected direction, but at ρ ≈ 0.05–0.07.
* It is an **association between two independent datasets**, not a perturbation.
* The published chromatin is **whole liver**; ours is **hepatocyte** pseudobulk.
  The published sex comparison is intact male vs intact female, which confounds
  gonadal hormones, sex chromosomes and the GH pattern; ours is gonadal sex alone.
* The chromatin scores come from **pooled, single-replicate** normalised counts and
  carry no within-condition replicate error; their intervals come from the spread
  across genes only.
* A ±10 kb window will miss distal enhancer–promoter pairs. It was kept because
  Figure S7E uses it.
* The zonation specificity control is not clean (ρ = 0.039 for a sex-free zonation
  axis), so part of the zonation association may be a property of zonated loci.

## Could not be checked

* **Whether the sex bias of these DHS holds in CAST**, and therefore in the F1
  background of the Western-diet cohort. GSE130912 supplies merged peak lists per
  sex and strain with no differential statistics, so presence/absence is the only
  answerable question. Nothing here depends on it.
* **Chromatin in our own animals.** There is no ATAC-seq or DNase-seq in either of
  our cohorts, so every chromatin statement rests on the published resource.
* **Which gene each DHS actually regulates.** Neither the ±10 kb rule nor the
  authors' TAD rule is a measurement; no contact data (Hi-C, capture) for this
  question is in the repository.

## Draft sentence for the reviewer letter

> We agree that the sex-specific growth hormone secretion pattern, rather than
> direct steroid-receptor binding, is the best-characterised driver of mouse liver
> sex bias, and we have tested our programme against it directly. Using the
> Rampersaud et al. (2023) reference set of 70,211 mouse liver DNase-hypersensitive
> sites and the same gene-assignment rule we used for the AR and ERα cistromes
> (plan and decision rule fixed before any estimate; Workflow 46,
> `results/revision_controls/task11_waxman_dhs/`), our gonadal-sex-biased
> hepatocyte genes are strongly enriched for correspondingly sex-biased liver
> chromatin — male-biased genes for male-biased DHS, odds ratio 2.68 (95% CI
> 2.35–3.07); female-biased genes for female-biased DHS, 5.97 (5.04–7.05) — with a
> monotone relationship across the whole transcriptome between our gonadal-sex t
> statistic and the male/female accessibility ratio (Spearman ρ = 0.23,
> 0.21–0.24). The enrichment is about twice that obtained with the AR or ERα
> cistromes on the identical gene universe and rule (fold 2.21, 2.04–2.41, vs 1.37
> and 1.30). The sex-polarised zonation genes show the same association in the
> matching direction, and it survives adjustment for each gene's own gonadal-sex
> bias (odds ratio 2.40, 1.65–3.48). We note, however, that the association is
> **not** specific to the GH-pulse-responsive fraction of that chromatin: among
> male-biased DHS, the pulse-dynamic, STAT5-bound and hypophysectomy-responsive
> subsets are if anything slightly less likely to lie at our male-biased genes than
> their counterparts (odds ratios 0.62, 0.57 and 0.69), a direction also present in
> the published resource's own gene assignments. We therefore now cite the
> GH/STAT5-associated chromatin landscape, rather than the steroid-receptor
> cistromes, as the better-matched published correlate of our programme, while
> stating explicitly that these data are associative and do not establish that
> growth hormone drives the gonadal-sex effect we report.

---

### Files

| File | Contents |
|---|---|
| `input_inventory.csv` | 28 files, bytes, sha256, role, and why each was or was not used |
| `genome_build_check.csv` | the build determination for each public resource |
| `gene_level_table.csv` | 19,584 rows: our t statistics, zonation category, locus width, every DHS indicator and the four chromatin scores |
| `sex_biased_dhs_annotated.csv` | the 4,095 sex-biased DHS, every annotation used, and whether each landed at one of our genes |
| `enrichment_tests.csv` | 25 two-by-two tests with OR, fold, both intervals, p and all counts |
| `multiplicity_primary.csv` | BH over exactly the seven prespecified primaries |
| `strain_b6_cast.csv` | the B6/CAST strain check with Wilson intervals |
| `decision_rule.csv` | R1–R4 against their prespecified thresholds |
| `all_statistics.csv` | 84 rows, one per statistic: estimate, interval, p, n, note |
| `Task11_waxman_dhs.pdf` | four panels: head-to-head enrichment, the GH-responsiveness contrasts, the decile relationship, the zonation tests |
| `sessionInfo.txt` | R and package versions |

Public input slice: `data/published/rampersaud_2023/` (3.1 MB gzipped CSV), so no
number quotable in the manuscript rests on a file outside the repository.

---

# Task 14 (Workflow 47): human support for Figure 5

Revision control run on 20 December 2026. Plan and decision rule:
[`docs/workflow_plans/47_human_fig6_support.md`](../../docs/workflow_plans/47_human_fig6_support.md),
written after the inventory and before any estimand was computed. Entry:
`scripts/workflows/47_human_fig6_support.R`. Every number below is read from a
file in this directory.

## Headline

**The human data do not support Figure 5.** Under the prespecified rule, none of
the three primaries is supported: P1 (transcriptome) not supported, P2
(zonation) partial, P3 (lipidome) not supported. Overall verdict: *no human
support for Figure 5*, 0 of 3 primaries supported
([`decision_rule.csv`](task14_human_fig6/decision_rule.csv)).

Two qualifications matter, and neither rescues the headline. First, the Figure 5
anchor genes are modestly **more** sign-concordant with the human steatosis axis
than the rest of the transcriptome is (difference 0.069, 95% CI 0.002 to 0.139),
so what signal there is does sit preferentially on the anchors. Second, the
human SAF steatosis grade turns out to carry almost no hepatocyte
transcriptional signal in this cohort at all: **no gene** reaches BH q ≤ 0.05
along it. So P1 and P2 are tests against a nearly empty axis, and their nulls
are as much a statement about GSE202379's steatosis grading as about Figure 5.
The one human axis that is strongly populated — the disease-status ladder, 4,114
genes at BH q ≤ 0.05 — is **uncorrelated** with the mouse Western-diet response,
both genome-wide (ρ = −0.027, 95% CI −0.045 to −0.008, n = 12,497) and on the
anchors (ρ = −0.024, 95% CI −0.171 to 0.129, n = 201). That is the more damaging
of the two results, and it is a post-hoc one (plan section 9.2), so it carries no
decision.

## Inventory

[`input_inventory.csv`](task14_human_fig6/input_inventory.csv): 42 candidate files, 28 used, 14 not
used, none missing. The substantive skips:

- **GSE202379_RAW.tar** (568 MB, 118 per-sample count CSVs). Not used: the
  per-sample matrices carry no cell-type annotation, so hepatocyte identity would
  have had to be re-derived. The authors' own `cell.annotation` in the deposited
  Seurat object is used instead.
- **ST000915 study download archive** (29 MB). Not used: it contains bulk liver
  RNA-seq counts for the same NAFLD cohort, not the lipidomics. The transcriptome
  arm of this task is prespecified on GSE202379 and was not substituted.
- **Figure 6K's 24 gene–lipid pairs**. Not testable in human and skipped, not
  proxied: GSE202379 and ST000915 are different cohorts, so no human sample
  carries both a transcriptome and a lipidome.
- **`cf453_direct_diet/tables/overview.csv`**. Not used as the mouse direction —
  see the next section.
- Metabolomics Workbench REST returned empty bodies for every endpoint, as
  expected; the mwTab files were fetched from `study_textformat_view.php` with an
  explicit `ANALYSIS_ID` instead.

Committed public slices: [`data/published/GSE202379/`](../../data/published/GSE202379/) and [`data/published/ST000915/`](../../data/published/ST000915/),
6 files, largest 2,037,756 bytes, no RDS, all well under the 50,000,000-byte
limit.

## Two places where the task framing had to be corrected

1. **There is no gene-level Western-diet main effect in the saved Figure 5
   outputs.** `cf453_direct_diet/tables/overview.csv` holds only `diet_sex`,
   `diet_zone` and `diet_sex_zone`, and the Workflow 15 plan says explicitly that
   a uniform diet main effect must not be read as a changed sex difference. "The
   direction the Western diet moves a gene" therefore had to be **refitted** here
   from the tracked CF453 whole-hepatocyte pseudobulk
   (`data/RNA/pseudobulk_csv/wdsd_hepatocytes/`, 28 mice, 7 per sex × diet group),
   which is the same measurement layer as the human hepatocyte pseudobulk. The
   refit behaves: 16,024 genes retained, **1,131** at BH q ≤ 0.05 for the diet
   main effect, with Scd1 (+3.24 log2) among the strongest — a textbook Western
   diet response. This is a new fit on tracked repository data, not a proxy.
2. **Figure 6J is not a lipid-abundance shift.** `class_shift_rebuilt.csv` gives
   the diet shift in gene–lipid **association enrichment** per class, and every
   bootstrap interval there already includes zero. A human liver lipidome gives
   abundance. The primary lipid comparison therefore uses the mouse per-lipid
   **abundance** diet effects in `cf453_direct_diet/tables/lipid_results.csv`
   (`diet_female`, `diet_male`); the 6J quantity is carried only as secondary S3
   and is labelled throughout as a different estimand.

## Design and repeated measures

GSE202379: 59 samples, 47 patients, all 59 pass the ≥ 100 hepatocyte-nuclei
filter (minimum 105); 69,426 hepatocyte nuclei in total. The primary analysis set
is the **40 samples carrying a numeric SAF steatosis grade**, and those 40 come
from **40 distinct patients**, so the primary has no repeated measures. The six
patients who contribute three liver lobes each are all in the end-stage and
healthy-control arms, which have no S grade. Only the disease-ladder secondary
uses all 59 samples; there, `duplicateCorrelation` blocked on patient gives a
within-patient consensus correlation of 0.597.

Per-sample sex **is** published for ST000915, in the mwTab
`SUBJECT_SAMPLE_FACTORS` `GENDER` field, for all 88 samples. No imputation was
needed and none was done. Sex is badly confounded with diagnosis there, though:
Normal is 25 F / 6 M while Cirrhosis is 5 F / 15 M.

GEO series-matrix attributes and Seurat-object attributes agree completely: 59 of
59 samples matched on patient plus 10x barcode, **0** disagreements across sex,
disease status, SAF score, age and patient id
([`tables/metadata_agreement.csv`](task14_human_fig6/tables/metadata_agreement.csv)). Parsing the
series matrix by key rather than by row position was necessary, because two
samples lack a liver-lobe field and the characteristics columns shift.

Orthologues: the repository's existing babelgene/homologene resolution
(`data/published/GSE210077/human_rahman_orthologs_resolved.csv`) gives 16,515
one-to-one pairs; 12,625 of those are measured in both cohorts. **202 of the 312**
Figure 5 anchor genes map and are measured in both, and **18 of the 35** genes
drawn in Figure 6H.

## Power warning

By patient, steatosis grade against sex is S0 1 M / 0 F, S1 11 M / 6 F, S2
12 M / 6 F, S3 2 M / 2 F; healthy controls are 3 M / 1 F. **A sex × steatosis
interaction is underpowered and the healthy arm is too thin to anchor a baseline
sex contrast.** The steatosis main effect was prespecified as primary and
everything sex-specific is secondary and descriptive. One sex-stratified number
below is nominally positive (anchor ρ = 0.150, 95% CI 0.003 to 0.293, in the 26
male samples); it rests on 26 samples, carries no decision, and must not become a
headline.

## Primary results

Family: the three primary p values, Benjamini–Hochberg
([`decision_rule.csv`](task14_human_fig6/decision_rule.csv)).

### P1 — transcriptome. Not supported.

Mouse Western-diet log2 fold change against the human steatosis slope (log2 per
SAF grade) over the 202 mapped anchor genes:

| quantity | estimate | 95% CI | p |
| --- | --- | --- | --- |
| Spearman ρ, anchors | 0.127 | −0.011 to 0.263 | 0.073 |
| sign concordance, anchors | 0.559 (113 of 202) | 0.488 to 0.629 | 0.105 |
| Spearman ρ, background (12,423 genes) | −0.019 | −0.037 to −0.001 | 0.037 |
| sign concordance, background | 0.491 (6,094 of 12,423) | 0.482 to 0.499 | 0.036 |
| anchor minus background concordance | 0.069 | 0.002 to 0.139 | — |

Both interval conditions fail: the concordance CI includes 0.5 and the ρ CI
includes 0. BH q = 0.158. **Not supported.** The specificity condition is the one
that passes — anchors beat background by 0.069 (CI excludes 0) — so the anchor
set is not arbitrary, but the absolute level of agreement is indistinguishable
from chance.

Figure 6H's narrower 18-gene panel subset is likewise null: ρ = 0.162
(−0.377 to 0.690), concordance 0.556 (10 of 18, CI 0.308 to 0.785).

Panel: [`panels/Task14A_anchor_genes.pdf`](task14_human_fig6/panels/Task14A_anchor_genes.pdf).
Per-gene table:
[`tables/gene_level_mouse_human_comparison.csv`](task14_human_fig6/tables/gene_level_mouse_human_comparison.csv).

### P2 — zonation. Partial.

103 of the 173 sex-polarised zonation genes map and are measured in both
cohorts. `cameraPR` against the remaining 12,522 mapped genes, on the human
steatosis moderated t:

| quantity | value |
| --- | --- |
| cameraPR p | 0.0253, direction Up |
| BH q over the three primaries | 0.076 |
| mean absolute human steatosis t, set minus background | 0.066 (95% CI −0.066 to 0.212) |

The set test clears its own threshold but not the BH step, so under the rule this
is **partial**. The descriptive effect is tiny: mean |t| of 1.009 in the set
against 0.942 in the background. The direction (Up) is reported but carries no
interpretation, because the mouse quantity is a zonation contrast and the human
quantity a disease slope. This is the only primary with any positive signal, and
it should be described as weak and provisional, not as human validation.

### P3 — lipidome. Not supported.

ST000915: 88 samples (Normal 31, Steatosis 17, NASH 20, Cirrhosis 20), 542 named
species, 433 assigned to a mouse lipid class, 407 passing the prespecified 70%
presence and 5-per-group filter. 16 classes have at least 5 species on both
sides: BMP, CE, Cer, DG, FA, HexCer, LPC, LPE, PA, PC, PE, PI, PS, SM, ST, TG.

| quantity | estimate | 95% CI | p |
| --- | --- | --- | --- |
| Spearman ρ across classes, Steatosis − Normal | 0.221 | −0.325 to 0.652 | 0.412 |
| sign concordance across classes | 0.500 (8 of 16) | 0.247 to 0.753 | 1.000 |

**Not supported** (BH q = 0.412). The scatter
([`panels/Task14B_lipid_classes.pdf`](task14_human_fig6/panels/Task14B_lipid_classes.pdf)) shows
why the rank test is flat while the biology is not entirely absent: the three
storage-lipid classes agree well and strongly — CE (mouse +7.22, human +1.10),
TG (+1.07, +1.53), DG (+0.77, +0.96) — as do SM (−0.29, −0.29), PE (−0.91,
−0.08) and PS (−0.51, −0.04), but the remaining phospholipid classes have human
effects near zero and scatter in rank, and Cer, HexCer, FA, LPC, LPE, PI, PC and
ST all point the wrong way. One class deserves a caveat: the mouse ST class is
dominated by sterol **sulfates** (`ST(27:0;O;S)` and relatives) while the human
ST class is free sterols and oxysterols, so the −4.41 against +0.37 disagreement
there is chemical, not biological. The class was kept because the prespecified
≥ 5-species rule admits it; removing it was not an option available after the
fact.

Class table:
[`tables/lipid_class_comparison.csv`](task14_human_fig6/tables/lipid_class_comparison.csv);
per-species fits:
[`tables/human_lipid_species_effects.csv`](task14_human_fig6/tables/human_lipid_species_effects.csv).

## Secondary results (no decision attached)

| id | quantity | estimate | 95% CI | p |
| --- | --- | --- | --- | --- |
| S1 | anchor ρ, within-sex mouse diet vs within-sex human steatosis, women (14 samples) | 0.013 | −0.143 to 0.155 | 0.858 |
| S1 | the same, men (26 samples) | 0.150 | 0.003 to 0.293 | 0.034 |
| S1 | class ρ, women | 0.162 | −0.384 to 0.648 | 0.549 |
| S1 | class ρ, men (14 classes) | 0.187 | −0.422 to 0.643 | 0.523 |
| S2 | anchor ρ, mouse diet vs human disease ladder, 59 samples | −0.024 | −0.171 to 0.129 | 0.740 |
| S2 | sign concordance, the same | 0.493 | 0.421 to 0.564 | 0.888 |
| S3 | ρ, Figure 6J association-enrichment shift vs human class abundance shift | 0.309 | −0.219 to 0.664 | 0.244 |
| S5 | class ρ, NASH − Normal | 0.191 | −0.464 to 0.700 | 0.478 |
| S5 | sign concordance, NASH − Normal | 0.688 (11 of 16) | 0.413 to 0.890 | 0.210 |
| S5 | class ρ, Cirrhosis − Normal | **−0.721** | −0.878 to −0.364 | 0.0016 |

The cirrhosis contrast is the only secondary with a large, interval-excluding
estimate, and it points the **wrong way**: the lipid classes the mouse Western
diet raises are the ones human cirrhotic liver lowers. It is reported because
the rules say report every result, not because it should be used; it is one of
ten secondaries and carries no decision.

## Post-hoc, declared in plan section 9 (no decision)

| id | quantity | estimate | 95% CI | p |
| --- | --- | --- | --- | --- |
| 9.1 | hepatocyte fraction of nuclei per steatosis grade | −0.0135 | −0.122 to 0.095 | 0.801 |
| 9.2 | ρ, mouse diet vs human steatosis, all 12,625 mapped genes | −0.016 | −0.033 to 0.004 | 0.078 |
| 9.2 | ρ, mouse diet vs human disease ladder, all 12,497 mapped genes | −0.027 | −0.045 to −0.008 | 0.003 |
| 9.2 | ρ, mouse diet vs human disease ladder, 201 anchor genes | −0.024 | −0.171 to 0.129 | 0.740 |
| 9.3 | human genes at p < 0.01 on the steatosis grade | 480 (203 expected) | — | smallest BH q 0.057 |
| 9.3 | human genes at BH q ≤ 0.05 on the disease ladder | 4,114 | — | smallest BH q 5.6e−18 |

9.1 says the human steatosis slope is not a hepatocyte-composition artefact: the
hepatocyte fraction of nuclei does not move with grade. 9.3 says the human
steatosis grade carries only a mild excess of small p values (480 against 203
expected) and nothing that survives correction, while the disease ladder is
strongly populated. 9.2 then says the populated axis is the one that disagrees
with the mouse: genome-wide ρ = −0.027 with a CI excluding zero. The mouse
Western-diet hepatocyte response and human MASLD progression are, at the
one-to-one orthologue level, essentially orthogonal.

## What could not be checked, and why

- **Zonation in human.** Figure 6H is about sex-polarised **zonation** shifting
  with diet. GSE202379 carries no zone annotation, and reconstructing one would
  have been a new analysis with its own assumptions, so the human test is on
  whole hepatocytes and asks only whether the anchor genes move at all. The
  zonation *programme* is tested as a gene set (P2), not as a zonation contrast.
- **Gene–lipid circuitry.** Figure 6I, 7J and 7K are about gene–lipid
  associations. No human sample in either dataset carries both layers, so none of
  the three can be reproduced. Skipped, not proxied.
- **Sex × steatosis interaction.** Underpowered by design (see the power
  warning); fitted within sex only, as secondaries.
- **Diet.** The human cohorts have no dietary exposure variable. "Western diet"
  is matched to "steatosis/MASLD" by assumption, and that assumption is the
  weakest link in the whole comparison.

## Disagreements with the manuscript and the repository

- The Figure 5 counts reproduce exactly: 357 anchor selections, 312 unique genes,
  **299 of 357** retained, 35 genes drawn in Figure 6H. These match
  `figure6_summary.csv` and the memory of the published figure.
- No disagreement with any saved mouse number was found. The one thing this
  control contradicts is not a number but a framing: **the task brief assumed a
  saved gene-level Western-diet effect and an abundance-based Figure 6J, and
  neither exists.** Both were handled as described above rather than
  substituted.
- The mouse diet refit here is new and is not part of the manuscript. It should
  not be quoted as a Figure 5 result; it exists only to give the human comparison
  a direction.

## Files

`SECTION.md`, `all_statistics.csv` (58 rows), `decision_rule.csv`,
`input_inventory.csv`, `sessionInfo.txt`,
`tables/` (mouse diet effects, human steatosis effects, human disease-ladder
effects, gene-level comparison, zonation set test, human lipid species effects,
lipid class comparison for all three contrasts, Figure 6J comparison, metadata
agreement) and `panels/` (two PDFs, `fcgl_theme_supp()`, Arial, plain "log2"). Everything
listed here is committed on the revision branch.

---

# Task 48 — Origin of the si-Mtmr11 / si-Cyp2d9 shared lipid axis

Workflow 48, run 20 December 2026. Full write-up, with every number footnoted to
its file, in `task48_shared_lipid_axis/SECTION.md`; all 89 statistics in that
directory's `all_statistics.csv`.

The question: the manuscript says the si-Mtmr11 lipid response is "not specific to
the Mtmr11 network". Is the response shared with si-Cyp2d9 (r = 0.868 over 554
lipids) a seed artefact, a batch effect or a real phenotype, and is the "133 of 173" count (now **131 of 173**) surprising?

**Not a seed artefact.** si-Mtmr11 (seed CACUUGC) and si-Cyp2d9 (UCUGUCA) share
**1 of 7 bases** and have no 6-of-7 contiguous overlap; across all 55 duplex pairs
the maximum identity is 4 of 7. Each arm is enriched for its own seed and depleted
for the other's: si-Cyp2d9 scored against the Mtmr11 seed gives OR 0.85 (0.56–1.26),
si-Mtmr11 against the Cyp2d9 seed OR 0.54 (0.22–1.13), on Workflow 45's
13,426-gene universe.

**Not a batch effect, with a gap declared.** The round-2 lipidomics carries no
extraction batch, plate position or injection order anywhere in the repository, so
those three tests are recorded as NOT RUN rather than approximated. On the one
grouping variable that exists, the design is fully balanced and removing it does
not weaken the correlation: r = 0.873 unblocked, **0.881** with the replicate
block, **0.880** with replicate means removed; within-replicate median 0.793
(replicate 4 alone 0.416, named rather than hidden).

**Question 3 is non-discriminating, by the rule fixed in advance.** Both Mtmr11
rounds used duplex s101451, so the round-to-round agreement (r = 0.541, over 297 shared
lipids) is reproducibility, not evidence about seeds.

**What the axis actually is.** The 25 March round is the only one carrying duplexes
against unrelated genes on the same lipid panel, and they produce the same axis:
mean pairwise r between its seven arms **0.430**, si-Mtmr11 against si-Mindy3
**0.88**, si-Abcb1a 0.80, si-Kitl 0.72. The saturation signature is theirs too
(rho against total double bonds over 400 lipids: Mindy3 +0.37, Kitl +0.35,
Abcb1a +0.31, against Mtmr11's +0.47), and the generic axis matches the round-2
shared axis at **rho = +0.438**. The seventh arm, si-Sult3a1, is the one whose
saturation correlation crosses 0.05 on the repaired panel: rho +0.096
(p = 0.058) over 390 lipids became +0.105 (p = 0.035) over 400. It is a
descriptive correlation, not a decision rule, and it is the weakest of the
seven either way; it is recorded here because it crossed. si-Cyp2d9 has only 1.9 CPM of target to lose, so its lipid
response cannot run through Cyp2d9. The axis belongs to **transfection**; si-Mtmr11
carries the strongest version of it, which is why an Mtmr11-specific component still
survives Task 2's correction.

**On "133 of 173".** The count is now **131 of 173** and is far beyond either permutation
null (10,000 draws: free permutation median 4, 95% interval 0–46; within lipid class
median 25, interval 1–73; P < 1e-4 both ways), so the lipid shift is real and
coordinated. But the 173 networks are **173 weightings of one and the same
325-lipid set** — exactly one distinct membership set, every pairwise Jaccard
1.000, median |correlation| between weight vectors 0.295, an effective **5.7**
independent networks. And the Mtmr11 network ranks **12 of 173** (6.6th
percentile) for its own knockdown, with si-Cyp2d9 moving it harder (−7.52
against −6.65). So the count is one shared axis restated, not that many
independent findings.

**Repository defect found and fixed.** `data/RNA/primary_hepatocytes/sirna_duplexes.csv`
had an unquoted comma in `source` since `1ae9cbc`, shifting every column under
`read.csv` and leaving Workflow 45 un-runnable (it aborted at its own self-check)
and its `duplex_seeds.csv` stale. The field is now quoted; Workflow 45 reproduces
its three statistical outputs byte for byte, so no published number moves. See
`docs/corrections/2026-12-20_sirna_duplexes_csv_unquoted_comma.md`.

**Consequence for the manuscript.** The present sentence understates the problem:
the comparator is not the Mtmr11 network against 172 others, it is the si-Mtmr11
arm against transfection itself. The defensible claim is Task 2's — si-Mtmr11 carries
the strongest saturation-axis response of any duplex tested and keeps a specific
component after the shared component is removed — not that the knockdown "shifts 133 of 173 networks" (131 on the current panel). **Needs James.**

## Files

`task48_shared_lipid_axis/`: `SECTION.md`, `all_statistics.csv` (89 rows),
`input_inventory.csv`, `duplex_seeds_recomputed.csv`, `seed_identity_matrix.csv`,
`cross_seed_enrichment_with_ci.csv`, `batch_within_replicate.csv`,
`batch_models.csv`, `round1_arm_correlations.csv`, `network_ranks_mtmr11.csv`,
`permutation_null_counts.csv` (20,000 draws), `figure_panel_a_source.csv`,
`figure_panel_b_source.csv`, `Task48_shared_axis.pdf` (Arial, PDF, msp_theme,
plain "log2"), `sessionInfo.txt`.
