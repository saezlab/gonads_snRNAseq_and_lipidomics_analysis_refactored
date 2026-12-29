# Workflow 11 — Cyp2c38 in vivo validation (WP1)

## Release routing - 16 November 2026

The December Figure 4J–K layout reads the saved full-universe, sex-matched
ULM exports and retains the animal-level bootstrap results in its source table.
See the [saved-panel replay](saved_manuscript_panels.md).

This independent whole-hepatocyte/KO workflow retains its inputs and statistical
scope. The expanded-marker change does not rebase its frozen MOFA reference.
The optional original global-siRNA report reference is opened through the release
path resolver so recorded provenance identities survive archive relocation.

---

**Entry point:** `scripts/workflows/11_cyp2c38_in_vivo_validation.R`.
**Orchestration:** `scripts/core/wp1_workflow.R`.
**Consolidated:** 9 October 2026. Active complete WP1 workflow; former 07b
and 07c scripts remain thin phase compatibility wrappers. Their plans retain
full scientific specifications and original production results.

Read this plan, both phase plans and `_meta_cross_workflow_overview.md` before
changes. Consolidation changes paths and execution organization; statistical
helper implementations and primary numerical results are preserved. Workflow
07's primary-hepatocyte siRNA experiments remain separate.

The companion [Figure 4I assay replay](19_manuscript_cohort_panels.md#local-assay-replay)
uses P4562 protein intensities and the saved within-sex weighted limma
contrasts. The observed protein values are scaled to their common maximum.

## Sections and execution order

1. **Configuration:** source `scripts/support_functions.R`, enable the existing
   `.local/R-library` when present, and load `wp1_workflow.R`.
2. **Intake/reference replay:** `wp1_run()` reads local KO data, separates QC
   injections from animals, creates feature/sample ledgers and reconstructs
   the historical paired FCG reference.
3. **Analyses:** base weighted differential models and historical concordance,
   then `wp1_ulm_run(previous=out)` reading the newly created base results.
   Rebuild full/historical gonadal networks; perform native ULM, explicit null
   tests and calibration/injection diagnostics.
4. **Exports:** phase CSV/RDS/plots/Markdown, input/code hashes and session
   provenance; package `workflow_manifest.json` records phase arguments/order.
5. **Protein-lipid pairing (phase 4, added 9 December 2026):**
   `wp1_pairing_run()` joins each KO mouse to its own P4562 proteome and fits
   the CYP2C38 dose-response. See [Phase 4](#phase-4-p4562-protein-lipid-pairing).

`source()` defines functions without executing analysis; `Rscript` calls
`wp1_package_run()`. Run from the repository root. Required packages include
limma, statmod, digest, jsonlite, decoupleR and the existing plot dependencies.

## Inputs and invariants

| Repository input | Role |
|---|---|
| `data/metabolomics/cyp2c38ko_liver_20260609/lipidomics_cyp2c38ko.csv` | Integrated KO export, including nine analytical QC injections |
| `data/RNA/scaled_RNA_{1,2,3}.csv`, `data/RNA/meta_data_df.csv` | Original whole-hepatocyte FCG profiles/metadata |
| `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | FCG lipid matrix, 1,069 features since the 22 December 2026 deduplication (Workflow 49); 1,254 before it |
| `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv`, `data/Suppl_Table_1_OverviewData.xlsx` | Independently checked original FCG groups |
| `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | Cyp2c38's slice of the within-sex network: 706 edges since the 22 December 2026 deduplication, 828 before it |
| `data/proteomics/cyp2c38ko/` (P4562 gene-level maxLFQ matrix, facility metadata, CSB327 sample key, byte manifest) | Phase 4 protein-lipid pairing; see its `README.md` |

Required KO intake: 1,055 primary endogenous features, 1,034 QC-CV<=30%
features, 32 mice in F_WT/F_KO/M_WT/M_KO counts 8/8/7/9, and 487 strict
matches to Cyp2c38's network slice. Regenerated full-network matching has 755
features. Before the 22 December 2026 lipid deduplication (Workflow 49) the
same four invariants read 1,237, 1,215, 552 and 856.
FCG reference retains 43 paired mice; XXO/XYO/XXT/XYT counts 10/11/11/11,
ovarian/testicular counts 21/22. Preserve unique keys, finite positive supplied
values, strict one-to-one molecular matching, contrast signs and reference replay.

Imported data are byte-identical to shared archive sources; no processing was
changed. See `data/WP1_WP2_INPUTS.md` and
`data/wp1_wp2_input_migration_manifest.csv`. No active WP1 input path uses the
sibling `original_datasets` directory; original archives remain available.

## Statistical specification

Base model: log2 supplied intensities, four group means, sex precision weights,
robust/trend limma moderation. Female/male effects are KO-minus-WT; pooled
is their equal-weight average. Preserve unweighted, separate-sex, QC and
supplied-scale sensitivities and historical whole-animal resampling.

Current requested reporting is in `ulm_followup/`: native intercept ULM scores,
nominal ULM p-values and explicit bootstrap p-values. Negative ULM indicates
alignment with reduced Cyp2c38. Female/male/pooled KO contrasts match
ovarian/testicular/pooled reference networks; historical and full universes
remain distinct and feature selection is frozen.

Primary HC2 wild bootstrap constrains the tested KO contrast to zero for every
lipid while preserving nuisance mean dimensions. One shared Rademacher sign
acts on each mouse vector; weights/moderation are refitted per draw. Reference
resampling and restricted-residual tests remain separate sensitivities. Retain
within-sex genotype permutations, conditional null calibration and aligned-effect
injections. See phase 07c plan for assumptions and the original findings.
Dependent-edge nominal p-values and fitted injection curves differ from
animal-level null evidence. Inconclusive KO concordance does not establish
absence of Cyp2c38 regulation or negate independent experimental evidence.

## Phase 4: P4562 protein-lipid pairing

**Question.** Figure 4I shows lower CYP2C38 protein in hetKO livers, and
Figures 4J–K test whether the KO lipid response aligns with the FCG Cyp2c38
network. Phase 4 asks the same question per mouse. Does a mouse's own CYP2C38
protein level predict its lipid profile, and is that dose-response aligned with
the network? It also tests the premise the Results paragraph rests on: that a
female liver which has lost one allele still carries more CYP2C38 than a normal
male liver, so only males fall below a functionally limiting level. It is a
supporting analysis with no panel.

**Join.** The 32 KO mice (lipid `mouse_id` `Cyp-N`) are the CSB327 tubes
`csb327-N`. `data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv` maps each
tube to its protein column, which carries the lipidomics sample name
(`Intensity_Cyp-11_M-KO`), and records the facility's original names.
`wp1_pairing_key()` checks the key against the metadata. It also checks that each
facility REP number is the tube's four-tube block, with `REP3_2` as tube 11.

**Protein.** The facility filter (at least 2 razor peptides; quantified in at least
75% of one condition's replicates) keeps 8,349 of 8,999 proteins.
`limma::normalizeQuantiles` on log2 intensities, zeros as missing, reproduces
the facility's normalised values exactly. So the covariate is the Figure 4I
value. CYP2C38 is undetected in Cyp-16, -28 and -32, all male hetKO.

**Protein level across groups** (`wp1_pairing_levels()`). Four group summaries
and four comparisons on CYP2C38 alone, by Welch t-test and Wilcoxon rank-sum
test, with the counts of female hetKO mice at or above the wild-type male mean
and maximum. Undetected values are left out, so the male hetKO mean is an upper
bound. These are exploratory: four comparisons on one protein.

**Compensation** (`wp1_pairing_compensation()`, panel in `wp1_pairing_panel()`).
CYP2C38 epoxygenates arachidonic acid, mainly to 11,12-EET (Luo et al. 1998,
doi:10.1006/abbi.1998.0806). If a female hetKO liver were protected by anything
other than its own residual CYP2C38, a paralogue or an alternative route would
have to rise. Four group means on the 8,349 facility-normalised proteins, read
out on a panel of the Cyp2c family, the other hepatic arachidonate oxygenases
(Cyp2j, Cyp4a, Cyp4f, Cyp2e1), the epoxide hydrolases that clear EETs to DHETs,
the P450 redox partners, and the phospholipases and non-P450 oxygenases that
feed or divert free arachidonate. BH FDR is over the panel within each
contrast. A protein detected in only one sex, such as the male-specific Cyp4a12
proteins, returns NA rather than an imputed contrast; `limma` reports this as
"Partial NA coefficients for 27 probes", which is expected.

**Models** (`wp1_pairing_fit()`), on all 1,055 primary KO lipids:

- Primary: sex intercepts plus sex-specific slopes on log2 CYP2C38, centred
  within sex. Uses the 29 mice with measured protein, sex precision weights
  (`arrayWeights`) and robust trend eBayes, as in `wp1_fit()`. Contrasts:
  female, male, pooled (equal-sex average) slope and the male minus female
  interaction. Units are log2 lipid per log2 unit of CYP2C38.
- Genotype-adjusted: four group means plus sex-specific slopes, with CYP2C38
  centred within sex × genotype. Asks whether protein level matters beyond the
  genotype label.
- Left-censoring: all 32 mice, with the three undetected values set to the
  lowest measured male CYP2C38. The per-sample MinDet floor sits about 5 log2
  below every measured male value, so it would let three points set the slope.
  It is not used.
- Unweighted: the primary model without precision weights.

**Network alignment.** Slope t-values are scored by ULM against the same
755/487-lipid maps and sex-matched references as the ULM phase. **A positive
score means alignment.** This is the opposite sign to the KO-minus-WT scores,
because hetKO lowers CYP2C38. The animal-level null shuffles CYP2C38 among
mice of the same sex (primary model) or the same sex and genotype
(genotype-adjusted model). It uses 1,999 draws each, refits weights and
moderation per draw, and seed 20261209. The nominal ULM p treats correlated
lipids as independent and is not evidence on its own.

**Per-mouse score.** Each mouse's lipids are standardised within sex and
scored by ULM on the sex-matched FCG correlations. The score is an index and
is plotted against CYP2C38. It is descriptive.

**Result of the 9 December 2026 run: protein level.** The premise behind the
Results paragraph holds, and nothing compensates.

| group | mice | detected | mean log2 | range |
|---|---:|---:|---:|---|
| F +/+ | 8 | 8 | 21.26 | 20.85–21.60 |
| F +/− | 8 | 8 | 20.40 | 20.14–20.68 |
| M +/+ | 7 | 7 | 19.94 | 19.59–20.34 |
| M +/− | 9 | 6 | 19.42 | 18.86–19.70 |

- Wild-type females carry 2.50× the wild-type male level (+1.32 log2, Welch
  p = 1.4 × 10⁻⁶). This restates the Methods' "male liver at 40% of the female
  level" from the independent DIA matrix: 1/2.50 = 40.0%.
- Losing one allele costs females 0.86 log2 against the −1 expected if the
  remaining allele is not up-regulated, so there is no compensation at the
  locus. This equals the Figure 4I female effect (log2FC −0.86).
- **Female hetKO still sit above wild-type male:** +0.46 log2 (1.38×), Welch
  p = 0.0073, Wilcoxon p = 0.0093. All 8 are at or above the wild-type male
  mean and 5 of 8 above the highest wild-type male value.
- Male hetKO fall 0.52 log2 below wild-type males on the 6 detected mice, an
  upper bound, and CYP2C38 drops below detection in 3 of 9.
- Across the 37-protein arachidonate panel, Cyp2c38 is the only protein moving
  at FDR ≤ 0.05 in either sex (females −0.86, FDR 9.9 × 10⁻⁶; males −0.52,
  FDR 0.039). Nothing else is near: the next smallest female FDR is 0.84
  (Cyp4f17). So neither a Cyp2c paralogue nor an alternative arachidonate route
  rises to cover the loss. This extends the Methods' CYP2C29/CYP2C37 check.
- Four comparisons on one protein, n = 6–8 per group, reported as a set.
  They test the premise, not the lipid consequence.

**Result of the 9 December 2026 run: dose-response.** The direction is aligned,
and nothing passes the animal-level null.

| Model, full universe | Pooled | Female | Male |
|---|---:|---:|---:|
| Primary ULM score (permutation p) | 4.67 (0.55) | 1.20 (0.82) | 7.33 (0.31) |
| Genotype-adjusted ULM score (permutation p) | 6.39 (0.42) | 4.50 (0.40) | 5.92 (0.48) |

- Permuted CYP2C38 values give ULM scores with SD 5–7, so nominal p-values of
  10⁻⁶–10⁻¹³ are expected under the null.
- Slope t correlates with KO-minus-WT t at r = −0.87 (pooled), −0.95 (female)
  and −0.84 (male), so the dose-response mostly restates the genotype contrast.
- No single lipid passes FDR ≤ 0.05 in the primary model.
- Per-mouse score against CYP2C38 within sex: Spearman 0.09 in females and 0.16
  in males. In female hetKO alone it is 0.90 (n = 8, nominal p = 0.005), one
  of six exploratory subgroup correlations.
- This agrees with the KO-contrast bootstrap and permutation p of the ULM
  phase (0.46–0.95). It neither establishes nor rules out Cyp2c38 regulation of
  these lipids.

**Vulnerabilities.**
- The facility gave tubes 11 and 12 the same name. Which is which was assigned from
  the paired lipidomics (data README), so that pair is not independent evidence of
  a protein-lipid link.
- Cyp-11's CYP2C38 lies within the male WT range; its hetKO genotype rests on the
  CSB327 sheet.
- The male CYP2C38 range is narrow (about 1.5 log2) and three male values are
  censored.
- Heterozygous knockout.
- Lipids are correlated.
- Batch, litter and run order are unknown.

## CLI and defaults

```bash
Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --validate-only
Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --output=results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cyp2c38_in_vivo_reproduction
Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --pairing-only --output=results/runs/wp1
```

`--pairing-only` validates the KO intake without writing base outputs. It then runs
only phase 4 into `<output>/protein_lipid_pairing/`, which must be empty or absent.
Phase 4 takes 1,999 within-sex and 1,999 within-sex-and-genotype permutations
(`--pairing-permutations`, falling back to `--permutations`) and seed
20261209 (`--pairing-seed`). It finishes in about a minute with three workers.

| Setting | Base phase | ULM/calibration phase |
|---|---:|---:|
| Seed | 20261006 | 20261007 |
| Genotype permutations | 1,999 | 1,999 |
| Main bootstrap draws | 999 | 4,999 |
| Restricted-residual draws | — | min(main draws, 1,999) |
| Workers | 3 | 3 |
| Calibration datasets / inner draws | — | 120 / 199 |
| Injection datasets per strength/contrast | — | 399 |

Options: `--output`, `--permutations`, `--bootstraps`, `--workers`, `--seed`,
`--base-permutations`, `--base-bootstraps`, `--base-seed`,
`--calibration-datasets`, `--calibration-inner`, `--injection-datasets`,
`--pairing-permutations`, `--pairing-seed`, `--pairing-only`,
`--validate-only`. Unknown options and repeated valued options are rejected. Explicit common
permutation/bootstrap options affect both phases unless the corresponding
`--base-*` override is supplied. Omitting them preserves distinct defaults;
explicit production settings include `--bootstraps=4999 --base-bootstraps=999`.
`--seed` controls ULM; `--base-seed` controls the base phase.

`--validate-only` passes fresh raw intake directly to ULM and protein-pairing
validation; it requires no saved WP1 results and creates no outputs. It reconstructs coefficients and fits
the observed weighted KO model for validation; it does not run the resampling,
calibration, injection or plotting stages. Full runs reject nonempty output
directories. Default root is `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/`, with
ULM results in `ulm_followup/`.

## Outputs and helper ownership

Base: differential/sensitivity tables, fits and t-values, feature/QC/sample and
matching ledgers, historical concordance/influence diagnostics, plots and README.
ULM: `ULM_summary.csv`, `ULM_matched_lipid_edges.csv`, six network SIFs,
null draw banks, calibration/injection diagnostics and current README.
Pairing (`protein_lipid_pairing/`): `sample_pairing_manifest.csv`,
`CYP2C38_protein_levels_by_group.csv`, `CYP2C38_cross_sex_contrasts.csv`,
`arachidonate_pathway_compensation.csv`, per-lipid dose-response tables,
`network_alignment_ULM_summary.csv`, both permutation draw banks, KO-contrast
concordance, per-mouse network scores and their correlations,
`plots/CYP2C38_protein_by_group.pdf`,
`plots/per_mouse_network_score_vs_CYP2C38.pdf`, a generated README and
input/code hashes. Its helpers are in `cyp2c38_protein_pairing.R`.
Helpers retain `cyp2c38_*` names in `scripts/core/`. Existing PDF builders under
`scripts/reports/` remain available as separate steps from R analysis.
Original historical run hashes remain historical records; fresh runs record
new local paths/code hashes and the package manifest.

## Public-clone and phase-only prerequisites

The listed whole-cell CSVs, KO/FCG lipid tables, group/PCA export and frozen
Workflow04 full-network SIF are supplied in the curated tree. `--validate-only`
and a fresh full Workflow11 run do not require a saved WP1 model cache, a Seurat
object, Workflow05/17, the private manuscript or external original-datasets paths.
The overview workbook is also recorded in production input/code hashes. The
optional global-siRNA reference in the report is contextual, not a replacement
for the in-vivo KO data.

The `07b` wrapper calls only `wp1_run()` and produces the base outputs. The `07c`
wrapper calls only `wp1_ulm_run()` with `previous` fixed to
`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/`; `--output` changes its destination, not its
base parent. Its standalone validation needs base `log2_analysis_matrix.csv`,
`sample_manifest.csv`, `feature_annotation_and_QC_ledger.csv` and
`limma_fits.rds`; a full follow-up additionally reads
`combined_bootstrap_draws.csv` and `permutation_draws.csv`. The base fit RDS is an
ignored generated cache and must be regenerated/restored in a public clone.
There is no `--report-only` mode in Workflow11 or either phase wrapper. Python
PDF builders are optional separate commands with their own dependencies.

## Historical consolidation verification and continuing limitations

[Figure S11C](../../results/current_panels.md#figs11c) uses the complete
53-record organ collection database through the [Workflow 19 phenotype replay](19_manuscript_cohort_panels.md#cyp2c38-organ-weights).
The omics subset and its input weights remain specified above.

Actual validation of both phases passed from a nonexistent output directory;
source loading, CLI routing/defaults and overwrite protection passed independent
review. A fresh complete reduced-draw smoke run executed all analysis/report
phases. Four differential/t-value/QC/matching tables reproduced within 1e-10;
all ten observed native ULM scores/p-values matched exactly. Temporary reduced
Monte Carlo outputs were not promoted to primary results. Original full
production draws and numerical outputs were preserved; their verification is
recorded in phase plans.

Tests: `tests/test_cyp2c38_in_vivo.R`, `test_cyp2c38_sex_networks.R`,
`test_cyp2c38_ulm_bootstrap.R`, `test_wp1_wp2_local_inputs.R`,
`test_cyp2c38_protein_pairing.R` (P4562 bytes, CSB327 key rules, facility
normalisation, lipid join, slope algebra, CYP2C38 group levels and the
arachidonate panel) and `test_work_package_workflows.R`. Actual replay is available with
`Rscript tests/test_work_package_workflows.R --wp1-output=/path/to/fresh/output`.
Consolidation evidence is under `tests/outputs/wp1_wp2_migration/`.
Run every modified R script immediately and update this plan after changes.

Inherited scientific limits: heterozygous perturbation, unknown batch/litter and
upstream normalization provenance, fixed reference selection, correlated lipids,
and conditional bootstrap/simulation assumptions. Local import resolves external
paths and fresh validation resolves saved-output dependence; neither resolves
those scientific limitations.

## Lipid class harmonisation (18 December 2026)

One function, `harmonised_lipid_class()` in `scripts/core/lipid_classes.R`, now assigns the lipid class in every lipidomics
intake (FCG, WD, CF453, Cyp2c38 KO, enzyme knockdown and lipid treatment). The FCG lipidome of Figures 1-5 is the reference
vocabulary. Later facility exports annotate FAHFA, TG estolides and SM_3O, which the FCG export does not. No species is dropped:
FAHFA species are counted as FA, TG estolides as TG and SM_3O as SM, and CoQ8, CoQ9 and CoQ10 form one class, CoQ. Class-level
displays show a class only when it has at least five species in the cohort (`lipid_class_min_species`, the Workflow 03
enrichment threshold). This replaces the earlier display rule that put FAHFA in the place of LPG.

`wp1_workflow.R` uses it: the 12 FAHFA species become FA and CoQ8/CoQ9 become CoQ. Statistics do not use the class. The saved class columns and `lipid_class_descriptive_summary.csv` keep the old labels until the next run; the manuscript uses only `ulm_followup/`, which has no class.
