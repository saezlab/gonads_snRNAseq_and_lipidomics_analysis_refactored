# Task 14 (Workflow 47): human support for Figure 6

Revision control run on 20 December 2026. Plan and decision rule:
[`docs/workflow_plans/47_human_fig6_support.md`](../../../docs/workflow_plans/47_human_fig6_support.md),
written after the inventory and before any estimand was computed. Entry:
`scripts/workflows/47_human_fig6_support.R`. Every number below is read from a
file in this directory.

## Headline

**The human data do not support Figure 6.** Under the prespecified rule, none of
the three primaries is supported: P1 (transcriptome) not supported, P2
(zonation) partial, P3 (lipidome) not supported. Overall verdict: *no human
support for Figure 6*, 0 of 3 primaries supported
([`decision_rule.csv`](decision_rule.csv)).

Two qualifications matter, and neither rescues the headline. First, the Figure 6
anchor genes are modestly **more** sign-concordant with the human steatosis axis
than the rest of the transcriptome is (difference 0.069, 95% CI 0.002 to 0.139),
so what signal there is does sit preferentially on the anchors. Second, the
human SAF steatosis grade turns out to carry almost no hepatocyte
transcriptional signal in this cohort at all: **no gene** reaches BH q ≤ 0.05
along it. So P1 and P2 are tests against a nearly empty axis, and their nulls
are as much a statement about GSE202379's steatosis grading as about Figure 6.
The one human axis that is strongly populated — the disease-status ladder, 4,114
genes at BH q ≤ 0.05 — is **uncorrelated** with the mouse Western-diet response,
both genome-wide (ρ = −0.027, 95% CI −0.045 to −0.008, n = 12,497) and on the
anchors (ρ = −0.024, 95% CI −0.171 to 0.129, n = 201). That is the more damaging
of the two results, and it is a post-hoc one (plan section 9.2), so it carries no
decision.

## Inventory

[`input_inventory.csv`](input_inventory.csv): 42 candidate files, 28 used, 14 not
used, none missing. The substantive skips:

- **GSE202379_RAW.tar** (568 MB, 118 per-sample count CSVs). Not used: the
  per-sample matrices carry no cell-type annotation, so hepatocyte identity would
  have had to be re-derived. The authors' own `cell.annotation` in the deposited
  Seurat object is used instead.
- **ST000915 study download archive** (29 MB). Not used: it contains bulk liver
  RNA-seq counts for the same NAFLD cohort, not the lipidomics. The transcriptome
  arm of this task is prespecified on GSE202379 and was not substituted.
- **Figure 7K's 24 gene–lipid pairs**. Not testable in human and skipped, not
  proxied: GSE202379 and ST000915 are different cohorts, so no human sample
  carries both a transcriptome and a lipidome.
- **`cf453_direct_diet/tables/overview.csv`**. Not used as the mouse direction —
  see the next section.
- Metabolomics Workbench REST returned empty bodies for every endpoint, as
  expected; the mwTab files were fetched from `study_textformat_view.php` with an
  explicit `ANALYSIS_ID` instead.

Committed public slices: [`data/published/GSE202379/`](../../../data/published/GSE202379/) and [`data/published/ST000915/`](../../../data/published/ST000915/),
6 files, largest 2,037,756 bytes, no RDS, all well under the 50,000,000-byte
limit.

## Two places where the task framing had to be corrected

1. **There is no gene-level Western-diet main effect in the saved Figure 6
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
2. **Figure 7J is not a lipid-abundance shift.** `class_shift_rebuilt.csv` gives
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
([`tables/metadata_agreement.csv`](tables/metadata_agreement.csv)). Parsing the
series matrix by key rather than by row position was necessary, because two
samples lack a liver-lobe field and the characteristics columns shift.

Orthologues: the repository's existing babelgene/homologene resolution
(`data/published/GSE210077/human_rahman_orthologs_resolved.csv`) gives 16,515
one-to-one pairs; 12,625 of those are measured in both cohorts. **202 of the 312**
Figure 6 anchor genes map and are measured in both, and **18 of the 35** genes
drawn in Figure 7H.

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
([`decision_rule.csv`](decision_rule.csv)).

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

Figure 7H's narrower 18-gene panel subset is likewise null: ρ = 0.162
(−0.377 to 0.690), concordance 0.556 (10 of 18, CI 0.308 to 0.785).

Panel: [`panels/Task14A_anchor_genes.pdf`](panels/Task14A_anchor_genes.pdf).
Per-gene table:
[`tables/gene_level_mouse_human_comparison.csv`](tables/gene_level_mouse_human_comparison.csv).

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
([`panels/Task14B_lipid_classes.pdf`](panels/Task14B_lipid_classes.pdf)) shows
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
[`tables/lipid_class_comparison.csv`](tables/lipid_class_comparison.csv);
per-species fits:
[`tables/human_lipid_species_effects.csv`](tables/human_lipid_species_effects.csv).

## Secondary results (no decision attached)

| id | quantity | estimate | 95% CI | p |
| --- | --- | --- | --- | --- |
| S1 | anchor ρ, within-sex mouse diet vs within-sex human steatosis, women (14 samples) | 0.013 | −0.143 to 0.155 | 0.858 |
| S1 | the same, men (26 samples) | 0.150 | 0.003 to 0.293 | 0.034 |
| S1 | class ρ, women | 0.162 | −0.384 to 0.648 | 0.550 |
| S1 | class ρ, men (14 classes) | 0.187 | −0.422 to 0.643 | 0.523 |
| S2 | anchor ρ, mouse diet vs human disease ladder, 59 samples | −0.024 | −0.171 to 0.129 | 0.740 |
| S2 | sign concordance, the same | 0.493 | 0.421 to 0.564 | 0.888 |
| S3 | ρ, Figure 7J association-enrichment shift vs human class abundance shift | 0.309 | −0.219 to 0.664 | 0.244 |
| S5 | class ρ, NASH − Normal | 0.191 | −0.464 to 0.700 | 0.478 |
| S5 | sign concordance, NASH − Normal | 0.688 (11 of 16) | 0.413 to 0.890 | 0.210 |
| S5 | class ρ, Cirrhosis − Normal | **−0.721** | −0.878 to −0.364 | 0.002 |

The cirrhosis contrast is the only secondary with a large, interval-excluding
estimate, and it points the **wrong way**: the lipid classes the mouse Western
diet raises are the ones human cirrhotic liver lowers. It is reported because
the rules say report every result, not because it should be used; it is one of
ten secondaries and carries no decision.

> The five lipid-class correlations above were recomputed on 25 December 2026, after the
> 22 December lipid deduplication moved the mouse side from 295 to 248 triglyceride species.
> The previous values were 0.174, 0.147, 0.125, 0.156 and −0.691. No verdict changes.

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

- **Zonation in human.** Figure 7H is about sex-polarised **zonation** shifting
  with diet. GSE202379 carries no zone annotation, and reconstructing one would
  have been a new analysis with its own assumptions, so the human test is on
  whole hepatocytes and asks only whether the anchor genes move at all. The
  zonation *programme* is tested as a gene set (P2), not as a zonation contrast.
- **Gene–lipid circuitry.** Figure 7I, 7J and 7K are about gene–lipid
  associations. No human sample in either dataset carries both layers, so none of
  the three can be reproduced. Skipped, not proxied.
- **Sex × steatosis interaction.** Underpowered by design (see the power
  warning); fitted within sex only, as secondaries.
- **Diet.** The human cohorts have no dietary exposure variable. "Western diet"
  is matched to "steatosis/MASLD" by assumption, and that assumption is the
  weakest link in the whole comparison.

## Disagreements with the manuscript and the repository

- The Figure 6 counts reproduce exactly: 357 anchor selections, 312 unique genes,
  **299 of 357** retained, 35 genes drawn in Figure 7H. These match
  `figure6_summary.csv` and the memory of the published figure.
- No disagreement with any saved mouse number was found. The one thing this
  control contradicts is not a number but a framing: **the task brief assumed a
  saved gene-level Western-diet effect and an abundance-based Figure 7J, and
  neither exists.** Both were handled as described above rather than
  substituted.
- The mouse diet refit here is new and is not part of the manuscript. It should
  not be quoted as a Figure 6 result; it exists only to give the human comparison
  a direction.

## Files

`SECTION.md`, `all_statistics.csv` (58 rows), `decision_rule.csv`,
`input_inventory.csv`, `sessionInfo.txt`,
`tables/` (mouse diet effects, human steatosis effects, human disease-ladder
effects, gene-level comparison, zonation set test, human lipid species effects,
lipid class comparison for all three contrasts, Figure 7J comparison, metadata
agreement) and `panels/` (two PDFs, `fcgl_theme_supp()`, Arial, plain "log2"). Everything
listed here is committed on the revision branch.
