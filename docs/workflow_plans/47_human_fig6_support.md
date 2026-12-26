# Workflow 47: human support for Figure 6 (revision control, Task 14)

Written 20 December 2026, **after** the input inventory
(`results/revision_controls/task14_human_fig6/input_inventory.csv`) and
**before** any estimand was computed or printed. Thresholds fixed here are not
revised afterwards. Anything added later is confined to section 9 and carries no
decision.

Entry: `scripts/workflows/47_human_fig6_support.R`.
Output root: `results/revision_controls/task14_human_fig6/`.
Committed public slices: `data/published/GSE202379/` and `data/published/ST000915/`.

## 1. Question

Reviewers press the manuscript on human and disease relevance. Figure 6 is the
Western-diet arm: a chronic Western diet remodels the CF453 hepatocyte
gene–lipid circuitry, and part of that remodelling is sex-specific. This control
asks whether a comparable **steatosis axis in human liver** moves the same genes
and the same lipid classes.

Two public datasets, chosen before the analysis and not substitutable:

- **GSE202379** — human liver single-nucleus RNA-seq across the NAFLD spectrum
  (Nature 2024, PMID 38778114). 59 samples, 47 patients, 38 male / 21 female,
  per-sample SAF steatosis grade, disease status, age, sex, liver lobe.
- **ST000915** — Metabolomics Workbench, project PR000633, "Biomarkers of NAFLD
  progression … Part 1: Liver". Human liver tissue lipidomics, 88 samples
  (Normal 31, Steatosis 17, NASH 20, Cirrhosis 20), six analyses
  AN001485–AN001490.

## 2. What the mouse side actually is, and one correction to the task framing

Two mismatches were found while inventorying, and are resolved here rather than
papered over.

1. **There is no gene-level Western-diet main effect in the saved Figure 6
   outputs.** `cf453_direct_diet/tables/overview.csv` holds only `diet_sex`,
   `diet_zone` and `diet_sex_zone`; the Workflow 15 plan states explicitly that a
   uniform diet main effect must not be read as a changed sex difference, and
   none is saved. The direction "the way the Western diet moves a gene" is
   therefore **refitted here** from the tracked CF453 whole-hepatocyte pseudobulk
   (`data/RNA/pseudobulk_csv/wdsd_hepatocytes/`, 28 mice), which is the same
   measurement layer as the human hepatocyte pseudobulk. This is a new fit on
   tracked repository data, not a proxy for a missing file.
2. **Figure 7J is not a lipid-abundance shift.** `class_shift_rebuilt.csv` /
   `Fig6B_lipid_class_shift.csv` give the diet shift in *gene–lipid association
   enrichment* per class (`delta_E`), and every bootstrap interval there includes
   zero. A human liver lipidome gives abundance. The two are different
   estimands, so the primary lipid comparison uses the mouse per-lipid **diet
   effects on abundance** in `cf453_direct_diet/tables/lipid_results.csv`
   (contrasts `diet_female`, `diet_male`), and the 6J quantity is carried only as
   a labelled secondary.

Also skipped, with reason: **Figure 7K's 24 gene–lipid pairs cannot be tested in
human at all**, because the human transcriptome (GSE202379) and the human
lipidome (ST000915) come from different cohorts, so no human sample carries both
layers. No proxy is used.

## 3. Datasets, filters and units

### 3.1 Mouse transcriptome (refit)

`data/RNA/pseudobulk_csv/wdsd_hepatocytes/counts_part001.csv` with
`metadata_part001.csv`: 28 CF453 mice, one whole-hepatocyte profile each, group
in {female-sd, female-wd, male-sd, male-wd}. edgeR `filterByExpr` on the
group factor, TMM normalisation, `voom`, design `~ 0 + group`. Contrasts, all in
log2:

- `diet_main = ((female_wd + male_wd) - (female_sd + male_sd)) / 2`
- `diet_female = female_wd - female_sd`
- `diet_male = male_wd - male_sd`

`diet_main` is the mouse direction used by the primary.

### 3.2 Human transcriptome

Per-nucleus annotation and counts come from the authors' GEO Seurat object
(`cell.annotation`, `orig.ident`); nuclei labelled `Hepatocytes` are summed per
sample. Sample filter: at least 100 hepatocyte nuclei. Gene filter: edgeR
`filterByExpr`. TMM, `voom`, log2 throughout.

**Primary analysis set**: the samples carrying a numeric SAF steatosis grade
(S0–S3). Every such sample comes from a distinct patient, so the primary has **no
repeated measures**; this is checked in code and the check is reported.

Design: `~ steatosis + sex + age`, with `steatosis` the SAF S grade entered as a
continuous 0–3 score. The reported coefficient is the log2 change per steatosis
grade.

**Power warning, prespecified.** By patient the steatosis grade against sex is
S0 1 M / 0 F, S1 11 M / 6 F, S2 12 M / 6 F, S3 2 M / 2 F, and the healthy arm is
3 M / 1 F. A sex × steatosis interaction is underpowered and the healthy arm is
too thin to anchor a baseline sex contrast. The **steatosis main effect is the
primary**; everything sex-specific is secondary, descriptive, reported with
intervals, and may not become a headline.

### 3.3 Human lipidome

Six mwTab files, 542 named species, 88 samples, `pmol/mg` except AN001486
(`nmol/mg`); units cancel in a within-species log2 contrast. Values are
strictly positive where present; missing values are left missing and are never
imputed.

Species filter, fixed here: a species is kept if it is non-missing in at least
70% of the 88 samples **and** has at least 5 non-missing values in each of the
two groups being contrasted.

Per species: `lm(log2(value) ~ group + sex + age)` on complete cases, with
`group` in {Normal, Steatosis, NASH, Cirrhosis} and Normal as reference.
Contrasts: **Steatosis − Normal** (primary) and **NASH − Normal** (secondary
ordering). Per-sample sex, age and BMI are published in the mwTab
`SUBJECT_SAMPLE_FACTORS` block; if sex turns out to be absent the sex split is
dropped and that is stated plainly, with no imputation.

### 3.4 Class harmonisation

Both sides use `scripts/core/lipid_classes.R` (`harmonised_lipid_class`,
`lipid_class_min_species = 5`). Human names are mapped to that vocabulary by
prefix. Fixed decisions, made before any estimate:

- `FA(x:y)` → FA; the remaining AN001485 species are eicosanoids and have no
  mouse class, so they are dropped.
- AN001486 sterols and oxysterols → ST.
- `CL (x:y)` → CL; `Dolichol-n` dropped (no mouse class); `CoQ-n` → CoQ.
- `CE(...)` → CE, `TG(...)` → TG, `1,2-DG(...)` → DG.
- `C<n>[DH] Cer` → Cer; `C<n>[DH] HexCer` → HexCer; `C<n>[DH] Sphingomyelin` → SM.
- `GlcCer` and `GalCer` are **dropped as isomer-resolved duplicates of HexCer**,
  to avoid counting the same measurement three times.
- `1-deoxyCer` species and the free sphingoid bases are dropped: no mouse class.
- PA, PC, PE, PI, PS, PG, BMP, LPC, LPE, LPG, LPI keep their names.

A class enters the comparison only if it has at least 5 retained species on both
sides.

### 3.5 Orthologues

`data/published/GSE210077/human_rahman_orthologs_resolved.csv`, the repository's
existing babelgene one-to-one mouse–human resolution. Only rows with a
one-to-one mapping are used. No new mapping source is introduced. The number of
Figure 6 anchors that map, and the number that are also measured in GSE202379,
are reported.

## 4. Gene sets

- **Anchor set**: the unique mouse genes in
  `cf453_reprocessing/tables/anchors_all_eligible_rebuilt.csv` (357 selections,
  312 unique genes, 299 of 357 selections retained).
- **Panel anchor set** (secondary): the genes drawn in Figure 7H,
  `cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv` (40 selections,
  35 genes).
- **Zonation set**: the 173 sex-polarised zonation genes in
  `TableS13_selected_zonation_genes.csv`, against the 20,123-gene background in
  `TableS13_all_gene_t_statistics.csv`.

## 5. Primaries, estimands and the decision rule

Three primaries. Random seed 20261220 for every resampling step; 2,000 draws.

### P1 — Transcriptome

Across anchor genes that map one-to-one and are measured in both cohorts:

- **E1a**: Spearman ρ between the mouse `diet_main` log2 fold change and the
  human steatosis slope (log2 per grade). 95% percentile bootstrap CI over genes.
- **E1b**: proportion of those genes whose two estimates share a sign, with an
  exact binomial 95% CI, tested against 0.5.
- **E1c (specificity)**: the same two quantities on all other mapped, measured
  genes, and the anchor-minus-background difference in sign concordance with a
  95% CI.

**Rule.** P1 is *supported* when (a) the sign-concordance CI in E1b lies wholly
above 0.5, **and** (b) the ρ CI in E1a lies wholly above 0, **and** (c) the
anchor concordance is not lower than the background concordance in E1c, **and**
the BH q of section 6 is ≤ 0.05. If (a) and (b) hold but (c) or the BH step
fails, P1 is *partial*. Otherwise P1 is *not supported*.

### P2 — Zonation

Whether the sex-polarised zonation programme behaves differently along the human
steatosis axis than the rest of the transcriptome.

- **E2a**: `limma::cameraPR` on the human steatosis moderated t statistics, the
  mapped Table S13 genes against all other mapped genes, with the default
  inter-gene correlation 0.01. Reports NGenes, Direction and p.
- **E2b**: difference in mean absolute human steatosis t between the set and the
  background, with a 95% percentile bootstrap CI (descriptive).

**Rule.** P2 is *supported* when the cameraPR p ≤ 0.05 and the BH q of section 6
is ≤ 0.05; *partial* when p ≤ 0.05 but q > 0.05; otherwise *not supported*. The
direction (Up or Down) is reported but does not change the verdict, because the
mouse quantity is a zonation contrast and the human quantity is a disease slope,
which have no principled sign correspondence.

### P3 — Lipidome

Across lipid classes present with at least 5 species on both sides:

- **E3a**: Spearman ρ between the mouse per-class mean diet log2 effect (the
  mean over the class's lipids of `(diet_female + diet_male)/2`) and the human
  per-class mean log2 (Steatosis − Normal) effect. 95% percentile bootstrap CI
  over classes.
- **E3b**: sign concordance across classes with an exact binomial 95% CI.

**Rule.** P3 is *supported* when the ρ CI in E3a lies wholly above 0 and the BH q
of section 6 is ≤ 0.05; *partial* when the CI excludes 0 but q > 0.05; otherwise
*not supported*.

### Overall verdict

Figure 6 is declared to have human support when at least two of the three
primaries are *supported*; *mixed* when exactly one is; *not supported* when none
is. A null is reported in full, with estimate and interval, and is an acceptable
outcome.

## 6. Multiplicity

The primary family is the three p values: the E1b binomial p, the E2a cameraPR p
and the E3a Spearman p. Benjamini–Hochberg over those three. No other test
enters the family; every secondary is reported with its interval and carries no
decision.

## 7. Secondaries (reported with intervals, no decision attached)

1. **S1 — sex.** P1 and P3 refitted within each sex (human steatosis slope fitted
   separately in women and in men; human lipid contrasts fitted within sex), each
   against the matching mouse within-sex contrast (`diet_female`, `diet_male`).
   Underpowered by construction; stated as such in SECTION.md.
2. **S2 — disease ladder.** The human steatosis score replaced by the
   disease-status ladder (Healthy control 0, NAFLD 1, NASH w/o cirrhosis 2, NASH
   with cirrhosis 3, end stage 4) over all 59 samples. Six patients contribute
   three lobes each, so this fit uses `limma::duplicateCorrelation` blocked on
   patient and the estimated consensus correlation is reported.
3. **S3 — Figure 7J.** Spearman correlation between the 6J per-class
   association-enrichment shift (`delta_E`, averaged over the four sex × zone
   contexts) and the human per-class abundance shift, labelled throughout as a
   comparison of two different estimands.
4. **S4 — panel anchors.** P1 restricted to the 35 genes drawn in Figure 7H.
5. **S5 — NASH ordering.** P3 with NASH − Normal in place of Steatosis − Normal.
6. **S6 — metadata agreement.** The GEO series matrix attributes against the
   Seurat object attributes, sample by sample; any disagreement is reported, not
   reconciled.

## 8. Deliverables

`SECTION.md`, `all_statistics.csv` (one row per statistic: estimate, interval, p,
n, note), `input_inventory.csv`, `decision_rule.csv`, the per-gene and per-lipid
tables, one house-style PDF panel (`fcgl_theme_supp()`, Arial, plain "log2"), and
`sessionInfo.txt`. Nothing is committed by the script.

## 9. Post-hoc additions

(Any analysis added after the first estimand was printed is listed here, labelled
post-hoc, and carries no decision.)

- 9.1 **Human hepatocyte fraction against steatosis grade.** Declared here in
  advance as a descriptive check on whether the human steatosis slope could be a
  composition artefact. Carries no decision either way.
- 9.2 **Genome-wide cross-species correlation against both human axes.** Added
  after the primaries were computed. The human SAF steatosis grade turned out to
  carry almost no hepatocyte transcriptional signal (no gene at BH q ≤ 0.05),
  while the disease ladder does. Mouse `diet_main` is therefore correlated with
  both human axes over all mapped genes, and with the disease ladder over the
  anchor genes, to separate "the two axes disagree" from "the human steatosis
  axis is empty". Descriptive; no decision, and it does not enter the primary
  family of section 6.
- 9.3 **How much signal each human axis carries.** Added at the same time: the
  count of human genes at p < 0.01 on the steatosis grade against the number
  expected by chance, and the count at BH q ≤ 0.05 on the disease ladder.
  Descriptive; no decision.
