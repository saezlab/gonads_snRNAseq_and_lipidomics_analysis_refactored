# Task 48 — Is the si-Mtmr11 / si-Cyp2d9 shared lipid axis an artefact?

Workflow 48, `scripts/workflows/48_shared_lipid_axis_origin.R`, first run 20 December
2026 with `--permutations=10000 --seed=20261220` and re-run unchanged on the
deduplicated lipid panel, last on 25 December 2026. **Every number below
is from that last run**, not from the 20 December one: the 22 December deduplication
(Workflow 49) took the round-2 transfection panel from 661 to 554 lipids and the
Table S13 networks from 345 to 325, and almost every estimate here moved with them.
On 25 December the one remaining pre-deduplication input, the in vivo FCG t table,
was repointed from `lipidomic/tval_full_df.csv` (1,254 features, written 20 November)
to `supplementary_tables/TableS1_FCG_lipids_as_run.csv` (1,069), which moved the
matched set from 331 to 325 and the eight premise statistics that depend on it.
Each is footnoted to the file in
`results/revision_controls/task48_shared_lipid_axis/` that holds it; the
machine-readable list of all 89 statistics is `all_statistics.csv`, one row each
with its source file.

**Verdict in one line.** Not a seed artefact [^1][^2], not a batch effect [^3], and
not convergent biology through two enzymes either: the shared axis is a **generic
response to siRNA transfection**, shared by duplexes against unrelated genes, on
which a smaller Mtmr11-specific component sits. The datum that decides it is in the
25 March round [^4].

---

## 0. The premises reproduce

Every figure quoted in the brief comes back from the tracked files. The brief's
column was computed on the 1,254-feature lipidome; the recomputed column is the
deduplicated panel, so the two agree in sign, size and meaning rather than to the
decimal.

| Quantity | Brief | Recomputed | Source |
|---|---|---|---|
| Pearson r, si-Mtmr11 vs si-Cyp2d9 lipid t | 0.877 | **0.868** (554 lipids) | [^5] |
| Direction agreement, \|t\| > 2 in both | 96% of 335 | **96.0%**, 262/273 | [^5] |
| Shared rank axis, R² per arm | .92 / .92 / .43 / .19 / .00 | **0.914 / 0.914 / 0.438 / 0.197 / 0.0005** (Cyp2d9, Mtmr11, Cyp2b9, Cyp2c38, Sult3a1) | [^5] |
| Shared axis vs total double bonds | +0.308, p = 5.8e-16 | **+0.308, p = 2.4e-13** (n = 540) | [^5] |
| Shared axis vs total carbons | −0.065, ns | **−0.043, p = 0.32** | [^5] |
| PC/PE/PI/PS, ≤1 vs ≥4 double bonds | −4.94 vs +0.42, p = 1.8e-9 | **−5.30 (n = 44) vs +0.20 (n = 81), p = 3.19e-9** | [^5] |
| Mtmr11 control CPM / knockdown | 101 CPM, −1.96 | **98.3 CPM, −1.98** | [^6] |

Three differences worth naming:

- **The sex-axis matching.** The brief matched 317 lipids by class plus chain
  composition. The two tables now share one canonical vocabulary, so this run
  matched on the name itself and got **325** lipids [^7]. The conclusion the brief
  drew is the same: neither of the two arms that carry the shared axis tracks the
  in vivo gonadal axis (si-Mtmr11 rho **+0.050**, p = 0.37; si-Cyp2d9 **+0.030**,
  p = 0.59) [^7]. Partialling the sex axis out of the Mtmr11/Cyp2d9 rank
  correlation moves it **0.8010 → 0.8009** — it explains none of the sharing, as
  the brief found [^7].
- **Which of the other arms track the sex axis has changed, and this is a real
  change, not rounding.** On the deduplicated panel si-Cyp2c38 still does
  (**+0.201**, p = 2.8e-4) and si-Cyp2b9 now does as well (**+0.194**, p = 4.4e-4),
  while **si-Sult3a1 no longer does** (+0.049, p = 0.38, against +0.138, p = 0.010
  before) [^7]. Nothing in this section's verdict rests on the Sult3a1 arm, whose
  target has no reads left in any case, but the earlier sentence that si-Sult3a1
  tracks the gonadal axis does not survive and is withdrawn here.
- **Sult3a1's knockdown is −Inf, not a number**: no reads remain. It is shown at the
  axis floor in the figure and flagged "(no reads left)" [^6].

---

## 1. Seed artefact — **ruled out**

The eleven guide seeds (positions 2–8 of the antisense strand) and their 7mer-m8
3'UTR sites were recomputed from the duplex sequences, with the same self-check
Workflow 45 uses (the site must occur in the duplex's own sense strand; all 11
pass) [^1].

```
si-Mtmr11  s101451   seed CACUUGC   site GCAAGTG
si-Cyp2d9  s64727    seed UCUGUCA   site TGACAGA
```

**They share 1 of 7 bases, at one position** [^1]. There is no 6-of-7 contiguous
overlap in either register. Across all 55 duplex pairs the identity runs 0–4 of 7
(median 2); no pair shares a seed [^8].

Cross-seed enrichment, on Workflow 45's gene universe (13,426 of 16,351 tested genes
carry an annotated 3'UTR) and its arm-specific-down definition [^2]:

| Gene list | Seed tested | n down | matched | OR (95% CI) | one-sided p |
|---|---|---|---|---|---|
| si-Cyp2d9 | **Cyp2d9** (own) | 263 | 63 | 1.44 (1.06–1.93) | 0.0090 |
| si-Cyp2d9 | Mtmr11 (other) | 263 | 29 | **0.85 (0.56–1.26)** | 0.82 |
| si-Mtmr11 | Cyp2d9 (other) | 75 | 8 | **0.54 (0.22–1.13)** | 0.97 |
| si-Mtmr11 | **Mtmr11** (own) | 75 | 16 | 1.88 (1.01–3.32) | 0.024 |

Each arm is enriched for its **own** seed and, if anything, **depleted** for the
other's — both cross odds ratios are below 1 and neither CI reaches 1.3. The
prespecified decision rule is not met on either limb. The off-target gene
signatures of these two duplexes are as unrelated as their seeds.

> **Repository defect found and fixed.** `data/RNA/primary_hepatocytes/sirna_duplexes.csv`
> acquired an unquoted comma in its `source` field on 19 December (commit `1ae9cbc`,
> which added "`, Cat#4390771`"). `read.csv` then shifted every column by one and
> took `sirna_id` as row names, so Workflow 45 could no longer be re-run — it aborted
> at its own sense-strand self-check rather than producing wrong numbers. The field is
> now quoted; Workflow 45 reproduces `seed_enrichment.csv`, `cross_seed_odds_ratios.csv`
> and `genes_quoted_in_the_letter.csv` **byte for byte**, and the stale `duplex_seeds.csv`
> (which still carried the pre-19-December `source` text) has been refreshed. No
> published number changes. See
> `docs/corrections/2026-12-20_sirna_duplexes_csv_unquoted_comma.md`.

---

## 2. Batch effect — **ruled out, with a declared gap**

**The metadata the question asks for does not exist in this repository.** There is no
extraction batch, no plate or well position and no MS injection order for the 23 April
round: not in the tracked abundance matrix (its columns carry condition and replicate
only), not in `assay_source_data` (which holds facility workbooks for 19 and 25 March
but **none for 23 April**), and no raw delivery for the round is in the repo. Those
three tests are recorded as **NOT RUN** rather than approximated [^9].

What can be tested is the replicate set, the one grouping variable present. The design
is **fully balanced** over it — each of the six conditions appears exactly once in each
of the four replicates — so arm cannot be confounded with replicate [^3].

| si-Mtmr11 vs si-Cyp2d9 | r | Source |
|---|---|---|
| Published fit (no replicate block) | 0.873 | [^10] |
| Replicate added as a limma block | **0.881** | [^10] |
| Replicate means removed per lipid | **0.880** | [^10] |
| Within replicate 1 / 2 / 3 / 4 | 0.828 / 0.781 / 0.805 / **0.416** | [^3] |

Removing the block does not weaken the correlation; it strengthens it very slightly.
Replicate 4 alone falls to 0.416 — one replicate of four, against a median of 0.793.

> **Prespecification note.** The fixed rule said the correlation must fall below
> r = 0.5 "when the replicate block is taken out" without saying whether the
> within-replicate arm is summarised by its minimum or its median. Both are reported
> [^3]; the verdict is taken on the median together with the two block-removed fits,
> and the minimum is named here so the choice is visible rather than silent.

Caveat: the replicate is a proxy for the plate/run block, not a substitute for the
injection order. A within-run drift that is common to all wells of a replicate would
be removed by this test; one that tracks injection position *within* a replicate would
not. Only the facility can close that.

---

## 3. The two Mtmr11 rounds — **the same duplex, so non-discriminating**

`s101451` was used in **both** the 25 March and the 23 April rounds [^11]. Under the
rule fixed before the result was seen, round-to-round agreement therefore **cannot**
be evidence against a seed artefact, and is reported as reproducibility only:
297 lipids in common, Pearson r = 0.541, Spearman rho = 0.477, and 97.8% direction
agreement (44/45) where \|t\| > 2 in both [^11].

**The 25 March round is what settles the question.** It carries seven arms, five of
them duplexes against genes with no relation to each other or to any lipid network
(Abcb1a, Cyp2a4, Esco2, Kitl, Mindy3). Their lipid responses are not independent [^12]:

- mean pairwise r between the seven arms = **0.430** (range −0.120 to 0.879);
- si-Mtmr11 against the five unrelated duplexes: **Mindy3 0.88, Abcb1a 0.80,
  Kitl 0.72, Esco2 0.46, Cyp2a4 0.23**.

The saturation signature is not Mtmr11's either [^13]:

| 25 March arm | rho, lipid t vs total double bonds | p |
|---|---|---|
| **Mtmr11** | **+0.475** | 7.4e-24 |
| Mindy3 | +0.373 | 1.1e-14 |
| Kitl | +0.351 | 5.0e-13 |
| Abcb1a | +0.311 | 2.0e-10 |
| Sult3a1 | +0.105 | 0.035 |
| Cyp2a4 | +0.082 | 0.10 |
| Esco2 | +0.004 | 0.93 |

This section was left at the panel before the 24 December repair of the 25 March table
(`c65d342a`) until 25 December. The repair took the round from 390 to 400 lipids with a
total double-bond count and the overlap with round 2 from 287 to 297. si-Sult3a1 is the one arm whose
correlation crossed 0.05 with it (+0.096, p = 0.058 before); it is a descriptive
correlation, not a decision rule, and no verdict here rests on it.

And the two rounds' shared directions are the same direction: the mean response of
the five unrelated 25 March duplexes correlates with the round-2 si-Mtmr11/si-Cyp2d9
shared axis at **rho = +0.438** (p < 1e-14, 297 lipids) [^14].

si-Mtmr11 has the **strongest** such signature, which is why an Mtmr11-specific
component survives correction (Task 2: own-network ULM −6.65 raw, −1.10 after PC1
removal, residual −1.80 at BH q = 0.025, still beyond the permutation null). But the
axis itself belongs to transfection, not to Mtmr11 or Cyp2d9.

---

## 4. "133 of 173" — 131 on the current panel; the count is real, the framing is not

The ULM reimplementation reproduces the tracked decoupleR scores to 8.9e-15 over
865 values before any of this is computed [^15].

**The count itself has moved.** The manuscript's "133 of 173" was computed on the
1,254-feature lipidome. On the deduplicated panel the si-Mtmr11 count is **131 of
173** [^19]. Everything below is about that number; the manuscript's own sentence
needs the count corrected as well as the framing.

**Where the Mtmr11 network ranks for its own knockdown** [^16]: ULM = −6.65, rank
**12 of 173** by signed score — the **6.6th percentile** — and 16 of 173 by absolute
score (9.0th percentile). Eleven other networks are moved more negatively by
si-Mtmr11 than Mtmr11's own, and si-Cyp2d9 moves the Mtmr11 network harder still
(−7.52).

**How much the 173 networks overlap** [^17]: this is the finding that reframes the
sentence. All 173 contain **exactly the same 325 lipids** — there is **one** distinct
membership set among the 173, so every pairwise Jaccard is **1.000**. They are 173
*weightings* of a single lipid set, not 173 lipid sets. On the weights themselves the
median \|correlation\| is 0.295, and the participation ratio of the weight-vector
correlation matrix gives an **effective 5.7 independent networks out of 173**.

**What a random perturbation of the same magnitude achieves** [^18], 10,000 draws,
the si-Mtmr11 t values reshuffled over lipids:

| Null | median networks at p < 0.05 | 95% interval | P(≥ 131) |
|---|---|---|---|
| Free permutation | 4 | 0–46 | < 1e-4 |
| Within lipid class (conservative) | 25 | 1–73 | < 1e-4 |

So **131 of 173 is not what overlapping networks always give** — it is far beyond
either null, and by a wider margin than before, because the conservative null's
median fell from 31 to 25 while the observed count fell only from 133 to 131. The
lipid shift is real and coordinated. What the overlap does mean is that 131 is **not
131 independent findings**: with ~6 effective networks over one 325-lipid set, the
count is close to a restatement of "one strong shared axis moved", and the manuscript
should not read as though that many separate networks responded.

For context, the same count per arm [^19]: si-Mtmr11 131, si-Cyp2d9 139, si-Sult3a1 102,
si-Cyp2b9 87, si-Cyp2c38 35. The ordering has changed with the panel: **si-Cyp2d9 now
moves more of the 173 networks than si-Mtmr11 does** (139 against 131), which is the
same point the rank makes, in the other currency.

---

## 5. Verdict

**(c), with a correction to what "convergent" means.** The shared axis is neither a
seed artefact nor a batch effect; it is a real, reproducible lipid phenotype. But it
is **not convergence of Mtmr11 and Cyp2d9 biology**. It is the generic lipid response
of primary hepatocytes to siRNA transfection, which duplexes against Abcb1a, Kitl and
Mindy3 produce just as plainly [^12][^13], and whose direction reproduces across rounds
five weeks apart [^14]. Two further facts point the same way: si-Cyp2d9 has essentially
no target to lose (1.9 CPM [^6]), so its lipid response cannot run through Cyp2d9; and
the axis spares polyunsaturated species while saturated and monounsaturated
phospholipids fall [^5], a membrane-remodelling signature with no enzymatic specificity.

**What decides it:** Question 1 removes the seed explanation (1 of 7 shared bases,
cross-seed odds ratios 0.54 and 0.85, both below 1). Question 2 removes the batch
explanation (r 0.873 → 0.881 with the block removed). The 25 March round — five
unrelated duplexes giving the same axis, Mindy3 at r = 0.88 with Mtmr11 — is what
rules out convergent *enzyme* biology and names the cause.

**Consequence for the manuscript.** The sentence "not specific to the Mtmr11 network"
is correct but understates the problem: the comparator is not the Mtmr11 network
against 172 others, it is the Mtmr11 arm against transfection itself. The defensible
claim is the one Task 2 already supports — si-Mtmr11 carries the strongest
saturation-axis response of any duplex tested, and an Mtmr11-specific component
survives removal of the shared component — not that the knockdown "shifts 133 of 173
networks", which conflates one axis with that many findings. The count also has to be
corrected to **131 of 173** on the deduplicated panel, and si-Cyp2d9's 139 stated
beside it.

---

[^1]: `duplex_seeds_recomputed.csv`; `all_statistics.csv` rows `Q1 / si-Mtmr11 / si-Cyp2d9 identical seed bases`. From `data/RNA/primary_hepatocytes/sirna_duplexes.csv`.
[^2]: `cross_seed_enrichment_with_ci.csv` (all 55 arm × duplex combinations). Universe and classification from `results/.../knockdown_shared_response/FigureS17A_classifications.csv.gz` and `results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv`.
[^3]: `batch_within_replicate.csv`; `all_statistics.csv` part `Q2`.
[^4]: `round1_arm_correlations.csv`; `all_statistics.csv` part `Q3`.
[^5]: `all_statistics.csv` part `premise`; source `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv`. Panel A source data: `figure_panel_a_source.csv`.
[^6]: `figure_panel_b_source.csv`, from `results/revision_controls/task04_target_expression_gate/arm_table.csv`.
[^7]: `all_statistics.csv` rows `premise / lipids matched to the in vivo gonadal sex axis` onwards; source `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/tval_full_df.csv`.
[^8]: `seed_identity_matrix.csv` (11 × 11, identical bases out of 7).
[^9]: `all_statistics.csv` rows `Q2 / test of arm against …`, value `NA`, detail "NOT RUN — the field does not exist in any tracked file". Inputs listed in `input_inventory.csv`.
[^10]: `batch_models.csv`.
[^11]: `all_statistics.csv` part `Q3`; `duplex_seeds_recomputed.csv` column `rounds_used`. Round-1 fits from `results/revision_controls/task04_target_expression_gate/round1_lipid_fits.csv`.
[^12]: `round1_arm_correlations.csv` (7 × 7).
[^13]: `all_statistics.csv` rows `Q3 / 25 March si-… rho of lipid t vs total double bonds`.
[^14]: `all_statistics.csv` row `Q3 / Spearman rho, generic 25 March duplex axis vs round-2 shared axis`.
[^15]: `all_statistics.csv` row `Q4 / reproduction of tracked zonal ULM, max abs difference`; reference `results/current/05_.../fcg07/zonation_network_validation_scores.csv`.
[^16]: `network_ranks_mtmr11.csv` (all 173, with ULM and p for si-Mtmr11 and si-Cyp2d9).
[^17]: `all_statistics.csv` rows `Q4 / distinct lipid membership sets…`, `median pairwise Jaccard…`, `effective number of independent networks`. Networks from `results/current/05_.../fcg05/networks/cormat_*_full_SIF.csv` and `TableS13_selected_zonation_genes.csv`.
[^18]: `permutation_null_counts.csv` (20,000 rows, both nulls).
[^19]: `all_statistics.csv` rows `Q4 / networks at p < 0.05, si-…`.

**Figure.** `Task48_shared_axis.pdf` — **A** si-Mtmr11 against si-Cyp2d9 lipid t,
540 lipids with a resolvable chain composition, coloured by total double bonds
(capped at 6+); dashed lines mark zero and identity. **B** per-arm target expression
in the round-2 control wells against knockdown depth; the dashed vertical line is the
CPM ≥ 5 interpretability gate, filled points clear it. Sult3a1 is drawn at the axis
floor because no reads remain. Source data: `figure_panel_a_source.csv`,
`figure_panel_b_source.csv`.
