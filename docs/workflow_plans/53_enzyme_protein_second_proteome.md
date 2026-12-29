# Workflow 53 - the lipid-enzyme sex bias in a SECOND, independent liver proteome

## Why

Workflow 52 established, on one shared detection universe, that gonadal sex bias on the
lipid-metabolic enzyme panel is enriched among sex-biased **proteins** (conditional odds
ratio 3.25, Fisher p = 7.5e-06) but not among sex-biased **transcripts** (1.22, p = 0.49),
that the contrast survives matching on protein abundance (2.52 against 1.06), and that the
ratio of the two odds ratios is 2.66 (95% CI 1.29-5.50, p = 0.0082).

All of that rests on **one** proteome: the fractionated TMT run P3225, twelve channels, six
intact males against six intact females. A reviewer can answer that a single twelve-channel
TMT experiment is a thin basis for a claim about a whole layer of regulation. The repository
holds a second, completely independent liver proteome - **P4562**, the Astral DIA-NN run of
the CSB327 *Cyp2c38* hetKO cohort - measured on different animals, on a different instrument,
with a different quantification method. Its **wild-type control arm alone** (8 female WT, 7
male WT) is an intact male-versus-female liver contrast of exactly the kind P3225 is.

This workflow asks the two questions James asked for on 29 December 2026:

1. **Enrichment.** Does the enzyme panel's sex bias enrich among sex-biased proteins in
   P4562 as it does in P3225, and does the RNA arm still fail to, on a universe shared by all
   three layers?
2. **Per-enzyme agreement.** Do the two proteomes agree *gene by gene* on which panel enzymes
   are sex-biased and in which direction?

It is drawn as **two new main-figure panels** of Figure 3 (the protein row), so it is a
numbered workflow and not a loose report: the repository requires every canonical panel to
name an indexed workflow that produces its data.

## What is NOT re-derived

Every P3225 and RNA number comes from Workflow 52's committed outputs and from the committed
`enzyme_panel` source tables. This workflow adds the P4562 arm and the three-layer universe;
it does not recompute the published values, and it stops if the Workflow 52 control no longer
reproduces.

## Inputs (all committed)

| path | what |
|---|---|
| `data/proteomics/cyp2c38ko/P4562_QuantUMS_PGlevel1_filtered_report_uniqueGenes_maxLFQ_matrix.tsv` | facility gene-level maxLFQ, 8,999 proteins x 32 mice |
| `data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv` | the join; **never join by replicate number** (`Male_KO_REP4` and `Male_KO_rep4` are different mice) |
| `results/current/02_.../pseudobulk/proteomics_differential_results.csv` | P3225 limma fit, 6,724 proteins, male - female |
| `results/current/03_.../enzyme_panel/source_data/enzyme_sex_bias_by_group_background.csv` | the RNA 2x2 background, 13,827 genes, 89 panel enzymes |
| `results/current/03_.../enzyme_panel/source_data/enzyme_sex_bias_by_group.csv` | the 89 enzymes with their substrate group |

## Method

**P4562 WT contrast.** The facility filter and normalisation are reused unchanged through
`wp1_pairing_protein()` in `scripts/core/cyp2c38_protein_pairing.R` - at least 2 razor
peptides, quantified in at least 75% of the replicates of at least one of the four facility
conditions, log2 with zeros as missing, `limma::normalizeQuantiles` over all 32 columns. That
is the facility's own normalisation and reproduces its values exactly, so the WT arm is a
subset of the delivered matrix rather than a re-processing of it. The 15 WT columns are then
taken through the key, a protein is kept if it is quantified in at least 75% of the females or
at least 75% of the males, and `limma::lmFit(~ sex)` is fitted with `eBayes`, coefficient
`sexM`, so the sign is **male minus female**, as in P3225 and as the RNA arm's
`gonadTestes` is male-relative. BH over the fitted proteins, the same rule as both other arms.

**Enrichment.** The same 2x2 machinery as Workflow 52 (`in_panel` x `BH < 0.05`, Fisher's
exact test, conditional odds ratio with its interval), run on

- each arm's own detection universe, and
- the **three-layer shared universe**: genes present in the RNA background, in P3225 and in
  the P4562 WT fit, carrying the identical panel on all three arms, and
- the same universe stratified into ten deciles of P3225 vsn abundance (Mantel-Haenszel
  common odds ratio), which is Workflow 52's abundance control extended to the third arm.

The formal protein-versus-RNA test is the `in_panel x arm` interaction of one stacked
logistic fit, as in Workflow 52, run once per protein arm against the RNA arm on the
three-layer universe.

**Per-enzyme agreement.** One row per panel enzyme quantified in both proteomes, with its
moderated t in each. Reported: Pearson and Spearman correlation of the two t statistics, the
share of enzymes on which the two proteomes agree in sign, and the same for the subset each
proteome calls at BH < 0.05.

## Asymmetries recorded rather than hidden

Written to `confounds.csv`, and a panel legend must quote them:

- **Neither protein arm separates gonadal from chromosomal sex.** Both are intact male against
  intact female. A protein-side enrichment is sex bias; the *gonadal* attribution comes from the
  RNA arm, which is the FCG cross.
- **Compartment.** Both proteomes are whole liver; the RNA arm is hepatocyte pseudobulk.
- **P4562 is the smaller and noisier arm**: 15 label-free DIA mice against 12 TMT channels, and
  its animals are the wild-type controls of a knockout cohort rather than a dedicated
  sex-comparison experiment. It is a replication attempt, and it is reported whichever way it
  comes out (James, 29 December 2026: draw it anyway and report it).

## Outputs

`results/revision_controls/enzyme_protein_second_proteome/`
- `p4562_wt_differential.csv` - the full WT male-versus-female fit
- `panel_enzymes_two_proteomes.csv` - the per-enzyme table behind the agreement panel
- `all_statistics.csv` - every 2x2, interaction and correlation, one row each
- `confounds.csv`, `decision_rule.csv`, `sessionInfo.txt`

Panel source data, committed beside the other Figure 3 sources:
`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/`
- `Figure3G_enzyme_enrichment_three_layers_source.csv`
- `Figure3H_panel_enzyme_two_proteomes_source.csv`

## Decision rule, fixed before the P4562 numbers were computed

P4562 **replicates** if its panel odds ratio on the three-layer shared universe is above 1 with
a Fisher p below 0.05. It **agrees per enzyme** if the two proteomes' t statistics correlate
positively with p < 0.05 over the panel enzymes quantified in both. Either outcome is drawn and
reported; neither changes what the figure shows.
