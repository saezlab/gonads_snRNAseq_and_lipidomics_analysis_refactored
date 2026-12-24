# Workflow 41 — Internal-standard renormalisation (revision control, Task 7)

**Reviewer question.** The lipidomics is reported after the facility pipeline's own
normalisation. Do the conclusions survive renormalising each sample to its spiked
internal standards (EquiSPLASH / SPLASH LIPIDOMIX mixes) instead?

Script: `scripts/workflows/41_internal_standard_renormalisation.R`
Outputs: `results/revision_controls/task07_internal_standard/`

Everything below the heading "Prespecification" was written and committed to this
file **before any result of this analysis was printed**. No threshold below was
changed after seeing an outcome.

---

## 1. Input inventory (established first, before any plan was fixed)

Every MS-DIAL-style export tracked in the repository was scanned for internal-standard
rows, defined exactly as the repository's own intake functions define them
(`scripts/core/wp1_workflow.R`, `scripts/core/wdsd_intake.R`,
`scripts/core/sorted_hepatocytes/sorted_lipidomics_clean.py`): `Metabolite name`
beginning `IS:` **or** `Ontology == "IS"`.

*Correction, recorded rather than hidden:* the first pass of this scan read every file
as if its header were on line 1. The facility's `.txt` exports carry a four-line
MS-DIAL preamble (`Class`, `File type`, `Injection order`, `Batch ID`), so that pass
reported zero standards for all of them. The corrected scan, which finds the
`Alignment ID` header line first, is the one below and the one the script reproduces
into `input_inventory.csv`. The conclusion for the FCG cohort is unchanged; the
conclusion for the in vitro and XO cohorts changed completely.

| Cohort | Tracked file | Feature rows | IS rows | Used here |
|---|---|---|---|---|
| **FCG (Figures 1–5, incl. Figure 1D)** | `data/metabolomics/fcg/lipidomics_fcg.csv` (= `Normalized-mTIC_curated_pos-and-neg-mode.csv`) | 1,386 | **0** | **cannot be run** |
| FCG, cleaned matrix Workflow 03 actually reads | `data/metabolomics/Lipid_data_file_JPC_cleaned.csv` | 48 mice x 1,386 lipids | **0** | **cannot be run** |
| **CF453 / WDSD (Figure 6, sex x diet)** | `data/metabolomics/wdsd/lipidomics_cf453.csv` | 1,240 | **14** | yes |
| **Cyp2c38 KO in vivo (Figure 3)** | `data/metabolomics/cyp2c38ko/lipidomics_cyp2c38ko.csv` | 1,319 | **16** | yes |
| **XX vs XO (Figure S2, karyotype)** | `data/lipidomics_xo/20260619_Lipidomics_YS_XXvsXO_{pos,neg}/Normalized_TIC/` | 656 / 502 | **8 / 10** | yes |
| **Sorted hepatocytes Exp1 (zonation, S20)** | `data/metabolomics/spatial_sorting/20261106_Lipidomics_Hepatocytes_Exp1/{pos,neg}/` | 662 / 525 | **10 / 10** | yes |
| **Enzyme knockdown Exp2 (in vitro)** | `data/metabolomics/enzyme_knockdown/20261111_Lipidomics_Hepatocytes_Exp2/{pos,neg}/` | 626 / 544 | **8 / 6** | yes, and `RawData` is also supplied |
| **Lipid treatment Exp3 (in vitro)** | `data/metabolomics/lipid_treatment/20261113_Lipidomics_Hepatocytes_Exp3/{pos,neg}/` | 704 / 408 | **9 / 9** | yes, and `RawData` is also supplied |
| GDX + hormone replacement, merged export | `data/metabolomics/lipidomics_gdxhr.csv` | 1,210 | **3** | yes, underpowered |
| GDX, the export behind Figure S8D / Table S10b | `data/cohorts/gdx_hormone_replacement/Normalized-TIC_curated_csb177_{neg,pos}.txt` | 506 / 904 | **0 / 3** | no |
| WD cohort | `data/metabolomics/wd/lipidomics_wd.csv` | 1,463 | **0** | cannot be run; the file itself was dropped with the CF459 cohort on 22 December 2026 (commit 0a0cdaf), so the row records what was true when the audit ran |
| Earlier transfection rounds | `data/metabolomics/lipidomics_{expt2,20250319,20250325,20250423}*.csv` | 457–941 | **0** | cannot be run |
| Sorted metabolomics Exp1 (not lipidomics) | `data/metabolomics/spatial_sorting/20261103_Metabolomics_Hepatocytes_Exp1/` | 105 / 95 | 17 / 17 | out of scope (metabolites, not lipids) |

The 14 CF453 standards are the SPLASH/EquiSPLASH panel: `IS: Cer C15 (d7)`,
`LPC 18:1(d7)`, `LPE 18:1(d7)`, `MG 18:1 (d7)`, `PE 15:0_18:1(d7)`,
`PG 15:0_18:1(d7)`, `PI 15:0_18:1(d7)`, `PS 15:0_18:1(d7)`, `SM 36:2(d9)`,
`Cer C15 (d7)` (positive mode), `DG 15:0_18:1(d7)`, `PC 15:0_18:1(d7)`,
`SM 18:1;2O/18:1(d9)`, `TG 15:0_18:1(d7)_15:0`. The 16 Cyp2c38-KO standards are the
same panel plus three d5 TG standards. The three GDX standards are `CE 18:1(d7)`,
`LPE 18:1(d7)` and `SM 18:1;2O/18:1(d9)`, all positive-mode. The exact per-cohort
roster is written to `internal_standards.csv`.

### The consequence for Figure 1D

**The FCG export carries no internal-standard rows in any tracked repository file.**
The standards were spiked — they are present in every later export from the same
facility — but the FCG export the laboratory supplied, both the MS-DIAL table and the
cleaned matrix Workflow 03 reads, has them removed upstream. There is therefore no way
to renormalise the FCG lipidome, and **the Figure 1D class-level ULM cannot be re-run
on an internal-standard-normalised matrix.**

Per the ground rules for this task nothing is substituted for the missing standards:
no proxy standard, no simulated intensity, no reconstruction of a standard from the
endogenous data. The gap is reported as a gap. What is done instead is in §3: the
identical class-level ULM, in the six cohorts that do carry standards.

---

## 2. Prespecification — normalisation arms

For each usable cohort the repository's documented exclusions are applied exactly as
its own intake does (internal standards, isotope-labelled features, and the excluded
classes `BA, DGGA, HBMP, LPE-N, NATau, PEtOH, PMeOH, SL, CAR, SPB, VAE`), giving the
primary feature set. Internal-standard rows are removed from the analysis matrix in
every arm; they are used only to build the normalisation factor.

| Arm | Definition |
|---|---|
| `pipeline` | log2 of the supplied intensities — the facility's `Normalized_TIC` / merged mTIC table. **This is the matrix the manuscript uses**, and the comparator throughout. |
| `IS_global` | **Primary IS arm.** `pipeline` minus a per-sample, **per-ion-mode** offset = median over that mode's internal standards of log2(IS intensity in that sample), centred so the offsets have mean zero. Median, not mean, so one failing standard cannot drive it. Mode-specific because positive and negative mode are separate injections with separate normalisations. |
| `IS_pooled` | Sensitivity. One offset per sample from all standards regardless of ion mode. |
| `IS_classmatched` | Sensitivity. Each lipid is offset by the standard of its own class where one exists (CE, Cer, DG, LPC, LPE, MG, PC, PE, PG, PI, PS, SM, TG); lipids with no class-matched standard keep the `IS_global` offset. Reported over all lipids and restricted to class-matched lipids. |
| `IS_leave_one_out` | Sensitivity. `IS_global` recomputed with each standard dropped in turn, to show that no single standard carries the result. |
| `IS_from_raw` | Only where the facility also supplies `RawData` (Exp2, Exp3). `IS_global` built from the raw areas instead of the TIC-normalised table, to confirm the two give the same answer. |
| `facility_BMIS` | Only where the facility also supplies `Normalized_BMIS` (Exp1, Exp2, Exp3, XO). The facility's own best-matched-internal-standard normalisation — a *per-feature* IS correction, a strictly stronger change than any per-sample scalar. Reported separately and never pooled with the `IS_*` arms. |

**Scale invariance (stated in advance, verified numerically, not assumed).** Any
per-sample normalisation — TIC, mTIC, IS, or none — multiplies every feature in a
sample by one scalar, i.e. adds one constant to every log2 value in that sample.
Two consequences are therefore *predicted before running*, and the script checks them
rather than asserting them:
  (i) for any contrast, `logFC_IS - logFC_pipeline` must be the **same constant for
      every lipid** (maximum absolute deviation expected below 1e-9);
  (ii) consequently a normalisation change cannot reorder lipids by effect size, and
      can only move the common offset of a contrast — but it *can* move individual
      lipids across a significance boundary, and it *can* change moderated t
      statistics, because the per-sample offsets vary within a group and so change
      each lipid's residual variance.
The real test is therefore (a) how large that common offset is, and (b) what it does
to the class-level and species-level calls. Prediction (i) is also checked
empirically on the one tracked cohort that ships both a raw and a normalised export
of the same run (`data/metabolomics/lipid_treatment/20261113_Lipidomics_Hepatocytes_Exp3`,
`RawData` vs `Normalized_TIC`), to confirm that the supplied normalisation really is
a per-sample scalar.

---

## 3. Prespecification — models, endpoints and the decision rule

### Models

One generic model is used for every cohort and both arms, so the arms differ only in
the matrix: `limma::lmFit(y, ~0 + group)`, contrasts below, `eBayes(trend = TRUE,
robust = TRUE)`, BH within each contrast.

| Cohort | Groups | Headline contrasts |
|---|---|---|
| CF453 / WDSD | female-SD, female-WD, male-SD, male-WD (7 mice each) | `sex_SD` = male-SD − female-SD; `sex_WD`; `diet_F`; `diet_M`; `interaction` |
| Cyp2c38 KO | F_WT 8, F_KO 8, M_WT 7, M_KO 9 | `pooled_KO_vs_WT`, `female_KO_vs_WT`, `male_KO_vs_WT`, `interaction_M_minus_F` |
| XX vs XO | XX, XO | `karyotype` = XO − XX |
| Sorted hepatocytes Exp1 | female/male x periportal/pericentral, 5 mice each | `zone_F`, `zone_M`, `sex_PP`, `sex_PC` |
| Enzyme knockdown Exp2 | Control_KD and five knockdowns, 4 wells each | each knockdown vs Control |
| Lipid treatment Exp3 | VO (vehicle) and six treatments, 4 wells each | each treatment vs VO |
| GDX (vehicle arms only) | f_g_v 5, f_s_v 6, m_g_v 5, m_s_v 6 | `sex_sham` = m_s_v − f_s_v; `gdx_F`; `gdx_M` |

For the two-mode `.txt` cohorts the features are cleaned exactly as
`scripts/core/sorted_hepatocytes/sorted_lipidomics_clean.py` cleans them — negative
and positive mode stacked, internal standards and isotope-labelled features dropped,
one ion per `Metabolite name` (the one with the higher pooled-QC mean),
`wp1_canonical_lipid()` names, the documented excluded classes and acyl-sphingolipid
ontologies removed, canonical names unique. The merged `.csv` cohorts are cleaned as
their own intake functions clean them.

Reproduction check: under the `pipeline` arm the Cyp2c38-KO cohort is additionally
fitted with the repository's own `wp1_fit()` (sex-weighted) and the result compared
with the published `differential_primary_all.csv`, so that the comparator used here is
demonstrably the published analysis and not a re-implementation that happens to differ.

### Class-level ULM — the Figure 1D recipe

Exactly the Figure 1D construction (`run_lipid_class_enrichment()` /
`decoupleR::run_ulm`): the per-lipid moderated t statistics of a contrast are the
statistic matrix; the network maps each lipid to its harmonised class
(`scripts/core/lipid_classes.R`); `minsize = 5` (`lipid_class_min_species`);
scores are the ULM t values, BH-adjusted across classes within a contrast.

A separate check confirms that `run_ulm` carries an intercept, by adding a constant
to the statistic vector and confirming the scores are unchanged — this is what makes
the class-level test insensitive to a common offset, and it is verified rather than
assumed.

### Primary endpoints and the decision rule (fixed now)

For every usable cohort and every headline contrast, comparing `pipeline` with
`IS_global`:

- **P1.** Pearson r between the class-level ULM scores. **Survives if r >= 0.90.**
- **P2.** Every class with BH q < 0.05 under `pipeline` keeps the **same sign** under
  `IS_global`. **Survives if that is 100%.**
- **P3.** No class is significant (BH q < 0.05) under `IS_global` with a sign
  *opposite* to its `pipeline` point estimate.

The conclusion "survives internal-standard renormalisation" is claimed only if P1,
P2 and P3 hold in **every** cohort tested and **every** headline contrast. A failure
of any one is reported as a failure, in full, with the estimate and interval.

### Secondary endpoints (reported in full whether positive or negative)

- **S1.** Pearson and Spearman correlation of per-lipid moderated t statistics between
  the two arms, with a 95% confidence interval (Fisher z for Pearson; bootstrap,
  2,000 draws, seed 20261219, for Spearman).
- **S2.** Of the lipids called significant under `pipeline` (BH q < 0.05): the number
  and fraction that keep their sign, and that remain q < 0.05, under `IS_global`;
  plus the number newly significant under `IS_global`.
- **S3.** The common log2 offset that IS renormalisation adds to each contrast — the
  group difference in the mean per-sample IS offset — with a 95% confidence interval
  from the two-sample t distribution. This is the *only* quantity through which the
  normalisation change can act. Reported with its interval whether or not it differs
  from zero.
- **S4.** Internal-standard quality: per-standard coefficient of variation across the
  biological samples and across the analytical QC injections, and the pairwise
  correlation of the per-sample offsets implied by each standard individually. A
  standard whose CV across QCs exceeds its CV across samples is flagged, since it
  cannot carry normalisation information.
- **S5.** The `IS_classmatched` and `IS_leave_one_out` sensitivities, summarised as the
  range of P1 across the leave-one-out replicates.

### What would count as a negative

Any of: a class-ULM correlation below 0.90; any pipeline-significant class flipping
sign; a sign-flipping significant class appearing under IS; or a per-sample IS offset
that differs systematically between the groups of a headline contrast by more than the
width of the effects being claimed. All of these are reported with estimates and
intervals regardless of direction, and none of these thresholds may be revised after
the fact.

---

## 4. Known limits, stated in advance

1. **Figure 1D itself is not testable.** The FCG export carries no standards. The
   identical class-level ULM is tested under both normalisations in six other cohorts,
   including the two in vivo mouse-liver cohorts measured by the same facility on the
   same platform. They test the *method*, not the FCG numbers.
2. **The GDX arm has three standards, all positive-mode.** It is reported as a
   sensitivity, not as evidence, and its P1–P3 outcomes are reported separately.
3. **`facility_BMIS` is a different estimator** — a per-feature correction, not a
   per-sample scalar — so it is reported separately and never pooled with the `IS_*`
   arms. It is the strongest available stress test, since it can reorder lipids.
4. **This control cannot speak to ion suppression or extraction recovery per species.**
   A single-point, class-level standard corrects a per-sample scalar; it does not make
   the data absolutely quantitative.
5. **The in vitro cohorts have four wells per arm**, so their species-level
   significance counts are small and unstable in either arm; their class-level and
   correlation endpoints carry the weight.

---

## 5. Addendum written after the run (19 December 2026)

No threshold above was changed. This records what the numbers turned out to mean.

- The decision rule is **failed in three of seven cohorts in the primary `IS_global`
  arm** (CF453 P1 = 0.887, Lipid treatment Exp3 P1 = 0.891, Cyp2c38 KO P1 = 0.666 with
  P2 = 0.778 and P3 = 2). Reported in full in `SECTION.md` §4.
- The cause is the **ion-mode split**, not the standards. `IS_global` gives positive- and
  negative-mode features different offsets, so it moves one block of lipids relative to
  the other; lipid classes are largely mode-specific, so that is exactly the operation
  that can reorder them. Its own constancy check confirms it is not a per-sample scalar
  (largest departure 0.88, against 1.9e-14 for `IS_pooled`).
- The prespecified `IS_pooled` sensitivity — one offset per sample, a genuine per-sample
  scalar — passes the same unchanged rule in six of seven cohorts (P1 0.900–0.999).
- With hindsight the pooled arm, not the mode-split arm, was the better choice of
  primary. That judgement is recorded here rather than acted on: the primary arm named
  in §2 before the run stays the primary arm, and both are reported.
- The substantive finding that was not anticipated: in CF453 the diet contrasts move by
  up to +1.08 log2 in positive mode when the standards replace the total ion current, and
  the sex contrast inside the Western-diet group moves by +0.59 log2 with it. This is the
  expected behaviour of a TIC denominator in a steatosis model and it makes the
  male-specific Western-diet triacylglycerol gain clearer, not weaker.
- Internal-standard normalisation costs roughly a quarter to a half of the significant
  lipids in every cohort, in both IS arms, because the denominator is then estimated from
  a dozen spiked features instead of a thousand measured ones. Effect sizes, their order
  and their signs are preserved.
