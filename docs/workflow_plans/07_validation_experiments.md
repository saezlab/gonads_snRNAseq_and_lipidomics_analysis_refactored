# Workflow 07: siRNA Validation Experiments

## Authoritative execution contract (updated 26 November 2026)

The public entry is `scripts/workflows/07_validation_experiments.R`.
`source()` defines functions and `Rscript` invokes
`zonation_validation_run()`. The original full body is immutable at
`scripts/core/engines/07_validation_experiments_legacy.R` (`engine_validation07`),
not a maintained direct execution entry.

| Mode | What runs | Destination and protection |
| --- | --- | --- |
| Default/current zonal | `core/zonation_update_fcg.R::zmu_run07()` uses the expanded-marker FCG reference from Workflow 05 and the saved KD effects. It produces the adaptive zonal context results and the prespecified Mtmr11 male-PP panel. | Supply `--output=ROOT`. The entry writes `ROOT/fcg07/` and `ROOT/runtime/`. A completed `fcg07_checkpoint.rds` blocks the wrapper. |
| `--global-only` | `core/validation_global.R` runs frozen engine sections 1–7 and 10–11 with the matched-lipid F–G plots. Refit original KD data and run global validation and structural consistency. | Requires explicit `--output=FRESH_DIR`. |
| `--fig3fg-only` | Use the saved knockdown t-table and global MOFA network to score and render F–G. | Requires explicit `--output=FRESH_DIR`. |
| `--enzyme-kd-only` | `core/validation_enzyme_kd.R` fits the CSB334 lipid-structure enzyme knockdowns and renders the pages behind Figures S13A and S13B and the Table S15 knockdown component. See [below](#enzyme-knockdown-lipidomics-figures-s13a-and-s13b). | Requires explicit `--output=FRESH_DIR`. |
| `--lipid-treatment-only` | `core/validation_lipid_treatment.R` fits the CSB335 lipid-treatment lipidomics against vehicle and writes Table S31, the applied-species uptake table and the per-arm counts. See [below](#lipid-treatment-lipidomics-table-s31). | Requires explicit `--output=FRESH_DIR`. |

`--validate-only` alone checks the packages, FCG checkpoint, adjacent networks
and saved KD files without writing. The fit later opens the structural reference.
`--global-only --validate-only` verifies its raw KD/global/structural inputs and
prepared runtime syntax without writing. `--fig3fg-only --validate-only` checks
the saved inputs, unique matches and matched-only ULM scores in memory.
Both independent write modes refuse nonempty destinations. The zonal checkpoint
guard protects completed zonal runs. All write modes use
`analysis_assert_not_approved_output()` to protect the approved and legacy roots.

Run zonal Workflow 07 after Workflow 05 using the same `--output=ROOT`, or pass
`--parent=PATH` to the FCG05 checkpoint in another run to choose a separate output
root. Validation without `--output` or `--parent` checks the published reference.
Workflow 17 offers a batch run. The independent in-vivo Cyp2c38 experiment is
Workflow 11, including the former 07b and 07c compatibility phases.

[Workflow 19's assay mode](19_manuscript_cohort_panels.md#local-assay-replay)
renders the companion RNA-seq measurements in 3E, 5E, S16A–B, S17C, S17A and
S24C. S17A uses the April and CSB336 blocked fits to classify shared and
target-specific responses. Table S20a exports the CSB334 contrasts and
Table S20b exports the CSB336 contrasts.

## Negative controls in the 2025 transfection rounds (recorded 19 December 2026)

Round 1 uses **two different negative controls for two different sets of targets**, and
this is deliberate rather than an inconsistency:

| Round | Assay | Control used | Targets |
| --- | --- | --- | --- |
| 2025-03-19 | bulk RNA-seq | Neg2 (n = 2) | Cyp2b9, Cyp2b13, Cyp2c38, Cyp2d9 |
| 2025-03-19 | lipidomics | **luciferase siRNA** | Cyp2b9, Cyp2b13, Cyp2c38, Cyp2d9 |
| 2025-03-25 | both | Neg2 | Sult3a1, Abcb1a, Cyp2a4, Mtmr11, Mindy3, Esco2, Kitl |
| 2025-04-23 | both | Neg2 (n = 4) | Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1, Mtmr11 |

**Why the 2025-03-19 lipidomics uses luciferase.** One of the two Neg2 replicates of that
round was lost, so Neg2 was dropped from the lipidomics of that experiment and the
luciferase siRNA, transfected alongside as a second non-targeting control, became the
control for it. `data/metabolomics/lipidomics_20250319transfections.csv` accordingly has
no Neg2 column at all: its conditions are `luc`, `cyp2b9`, `cyp2b13`, `cyp2c38`, `cyp2d9`.
The RNA-seq of the same round keeps both Neg2 replicates, which is why the RNA side is
fitted against Neg2 and only the lipid side falls back on luciferase.

**Provenance of that explanation.** It is reported by J. Cleland (19 December 2026). No
tracked file records the loss: Table S19 shows `n_control = 2` and `excluded_samples =
none` for 2025-03-19 because those columns describe the RNA-seq, where both replicates
survive, and `scripts/figures/figure_s15.R` states that no exclusion is recorded in the
round metadata. It is noted here so the two-control structure is not read as an error and
not silently "corrected" in a later pass. Excluding luciferase from the analysis would
remove the 2025-03-19 lipid round outright, and with it the only lipid data for Cyp2b13.

`scripts/workflows/38_target_expression_gate.R` encodes the split as
`LIP_CONTROL <- c("2025-03-19" = "luc", "2025-03-25" = "neg2")`, and every row of
`round1_lipid_fits.csv` carries the control it was fitted against in a `control` column.

## Actual inputs and ordering by mode

| Input | Zonal mode | Global-only mode | Producer |
| --- | --- | --- | --- |
| `<ROOT>/fcg05/fcg05_checkpoint.rds` or explicit `--parent=`, and four adjacent `networks/cormat_*_full_SIF.csv` | Required current reference. | Not read. | Workflow 05 FCG. |
| `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` | Reused directly for scoring and plots. | Not an input; a new table is fitted/written in the fresh output. | Retained original siRNA result. |
| `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_ttop_list.RData` | Entry-level prerequisite; the score calculations read the CSV. | Not an input; newly fitted. | Retained original siRNA fit. |
| `data/metabolomics/transfections_hepatocytes_20250423/transfections_hepatocytes_20250423_lipids.csv` and `data/metabolomics/lipid_crosswalk.csv` | Not read. | Required original KD measurements, read through the Workflow 50 crosswalk. | Workflow 49 + 50. |
| `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | Not read. | Required permissive global gene-lipid reference. | Workflow04. |
| `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipids_with_structure.csv` | Required for structural reference axes. | Required for structural reference axes. | Workflow06 after03. |

The curated KD/global/structural resources are public-tree artifacts with the
necessary R packages; neither mode requires a source RNA/Seurat object. Zonal
validation requires the generated Workflow 05 checkpoint, which is ignored in Git.
In a public clone, run Workflow 05 for FCG or restore the checkpoint before zonal
validation. Recompute04/06 first only when
rebuilding their global network/structural inputs. A new global-only run writes
its KD fit to its fresh output; it does not silently replace the curated canonical
`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/` inputs reused by current zonal validation.

Exact current full-network basenames are
`cormat_testes_portal_full_SIF.csv`, `cormat_testes_central_full_SIF.csv`,
`cormat_Ovaries_portal_full_SIF.csv`, `cormat_ova_central_full_SIF.csv`.
All are in `networks/` next to the selected checkpoint. Old `results/zonation/`
paths occur only inside the frozen engine and are redirected by the zonal adapter.

## Enzyme-knockdown lipidomics (Figures S13A and S13B)

`--enzyme-kd-only` (added 11 December 2026) analyses the CSB334 experiment: primary
hepatocytes from two pooled wild-type female mice, 24 wells as four consecutive sets of
Neg2, Cers6, Elovl3, Elovl6, Scd1 and Sgms1 siRNA, 48 h. 80% of each well was used for
lipidomics and 20% for the CSB334 RNA-seq of Table S20a / S19.

**Total time in culture, for all six primary-hepatocyte experiments.** The 48 h above is
the treatment window alone, and reading it as the whole experiment understates how long the
cells have been out of the liver. The Methods give the full sequence: about 3 h in plating
medium, then an exchange into William's E and more than 14 h overnight, then the
perturbation, then harvest 48 h later. That is roughly **65 h, about 2.7 days**, which is
what James means when he says the hepatocytes have been in culture for 2.5 days -- a figure
he is often asked about, and the reason Figure S24D exists. Recorded here because this plan
previously named only the 48 h, so anyone reading it alone would get the shorter number
(James, 25 December 2026: "i do an overnight step before starting the 48h treatment, hence
the 2.5 days. its actually slightly more. usually 14h overnight, and before that 3h in
plating media."). Inputs, delivery hashes
and the roster are described in
[`data/metabolomics/enzyme_kd_csb334_exp2_20261111/README.md`](../../data/metabolomics/enzyme_kd_csb334_exp2_20261111/README.md).

```sh
Rscript scripts/workflows/07_validation_experiments.R --enzyme-kd-only --validate-only
Rscript scripts/workflows/07_validation_experiments.R --enzyme-kd-only --output=results/runs/workflow07_enzyme_kd
```

**Intake.** Only the curated `Normalized_TIC` tables are read. The roster in `samples.csv`
must match both ion-mode headers (class labels and injection order). Negative and positive
mode are stacked (544 + 626 features, 9 pooled QCs each). Since 22 December 2026 the
cleaning that was done here is done once, upstream, by Workflow 49: internal standards,
isotope-labelled features and non-lipids are removed and each annotation is kept once, at
its most intense QC ion, so `<experiment>_lipids.csv` supplies 812 compounds and
`<experiment>_feature_ledger.csv` in `data/metabolomics/` records what Workflow 49 dropped.
`ekd_merge()` then names each lipid through the Workflow 50 crosswalk and drops the
repository-excluded classes and the acyl-sphingolipid ontologies (54). 758 lipids remain.
The `feature_ledger.csv` written here records the fate of those 812.

Those two counts were 798 and 744 until 24 December 2026, when Workflow 49 stopped merging
BMP into the PG of the same formula (`ISOMERIC_CLASS_PAIRS`). The tables and panels of this
workflow were re-run and promoted on 24 December 2026; everything below is that run, not the
run of 11 December 2026 on the pre-repair input. What moved: 758 lipids in every arm instead
of 744; Table S15 3,790 rows instead of 3,720; lipids at BH < 0.05 per arm 348-579 of 758
(Cers6 473, Elovl3-labelled 473, Elovl6 464, Scd1 579, Sgms1 348) against 338-567 of 744
(465, 463, 457, 567, 338); Figure S13A 458 matched lipids instead of 445, Scd1 rho -0.224
(p = 1.3e-06) and Elovl6 +0.203 (1.2e-05) instead of -0.23 (5.6e-07) and +0.19 (4.6e-05);
the prespecified tests Cers6 C16:0 -10.72 vs +3.00 (p = 8.8e-07), Sgms1 SM -6.79 vs +0.32
(1.1e-11) and Scd1 16:1/18:1 p = 3.3e-17 instead of 1.7e-16. No verdict changes, and no
lipid crosses BH 0.05 in the direction that would change one. The workflow's own
`feature_ledger.csv` goes from 798 rows (744 kept, 54 excluded classes, 8 BMP) to 812
(758 kept, the same 54, 21 BMP).

**Model.** limma on log2 TIC, one coefficient per siRNA plus an additive block for the four
replicate sets (wells 1–6, 7–12, 13–18, 19–24), the design of the paired CSB334 RNA fit.
Each knockdown is contrasted with Neg2; BH within each contrast. The unblocked fit (the
April 2025 design) is kept as a sensitivity; its t statistics correlate 0.99 with the
primary fit. Unlike the April analysis, the values are log2-transformed.

**Statistics.**

- `prespecified_chain_tests.csv`: two-sided Wilcoxon rank-sum tests of the knockdown t of
  a species set against a reference set, with chains parsed by the Figure S12A–B rule
  (`saved_panels_lipids.R::msp_lipid_chains`). Cers6: C16:0 N-acyl sphingolipids against
  the other N-acyl-resolved sphingolipids. Sgms1: SM against all other lipids, and the
  C16:0 N-acyl test. Scd1: chain-resolved glycerolipids carrying 16:1 or 18:1 against the
  other chain-resolved glycerolipids. Each test is also applied to every other siRNA
  (`prespecified = FALSE`) to separate a gene-specific effect from the shared transfection
  response.
- `fcg_gonadal_effect_spearman.csv`: Spearman correlation of each knockdown's t with the
  FCG gonadal t (testes − ovaries, `ttop_full_list.RData`) over the 495 exactly matched
  canonical names. A negative ρ means the knockdown moves the lipidome towards the
  gonadal-female state.

**Panels.** S13A: knockdown t against FCG gonadal t for Cers6, Sgms1, Scd1 and Elovl6, with
ρ and p; FCG colours mark BH-significant female- and male-biased lipids; FCG t is capped at
±20 for display. The second page, saved as `FigureS13B` and typeset for the manuscript by
`scripts/reports/enzyme_knockdown_class_survey.R`:
every species' knockdown t by lipid class (classes with ≥ 5
species), with the prespecified sets highlighted. The arm labelled Elovl3 (the siRNA as
ordered) is in the tables but not the panels: Elovl3 is not detected in these cells (Neg2
CPM < 0.1, Table S19), and the siRNA depletes Elovl1 instead (log2FC −2.0, BH FDR
9.0 × 10⁻¹⁶, Table S20a), so the manuscript reports it as an Elovl1 knockdown.

**Results (run of 11 December 2026, primary model).**

| Test | Set | Reference | Median t, set vs reference | p |
| --- | --- | --- | --- | --- |
| Cers6: C16:0 N-acyl sphingolipids | 10 | 85 | −10.7 vs +3.0 | 9.3 × 10⁻⁷ |
| Sgms1: SM vs all other lipids | 48 | 842 | −6.0 vs +0.4 | 2.8 × 10⁻¹⁴ |
| Sgms1: C16:0 N-acyl sphingolipids | 10 | 85 | −1.6 vs −0.9 | 0.58 |
| Scd1: glycerolipids with 16:1 or 18:1 | 304 | 249 | −3.8 vs +3.2 | 1.6 × 10⁻²³ |

Spearman ρ against the FCG gonadal effect (495 lipids): Scd1 −0.22 (p = 7.4 × 10⁻⁷),
Elovl6 +0.16 (p = 4.3 × 10⁻⁴), Elovl3 −0.08 (0.08), Cers6 −0.04 (0.39), Sgms1 0.00 (1.0).

**Specificity.** Each prespecified signature is far strongest in its own knockdown. The
C16:0 sphingolipid decrease reaches p = 0.004 at most in another arm (Elovl6, median −3.7).
SM falls with Sgms1 (median −6.0) and less with Elovl6 (−2.0, p = 2.8 × 10⁻⁸), and rises
with Cers6, Elovl3 and Scd1. The 16:1/18:1 decrease is p = 2.2 × 10⁻⁵ with Elovl3 against
1.6 × 10⁻²³ with Scd1.

**Vulnerabilities.** All 24 wells come from one pooled cell preparation, so the replicates
are wells, not animals, and many lipids pass BH in every contrast (348–579 of 758). That
includes the Elovl3-labelled arm (an Elovl1 knockdown in practice), which separates from the other arms on
PC1 (33% of variance; `sample_pca_variance.csv`; the 36% quoted here until
24 December 2026 did not match that table at any point it can be checked). Read the per-lipid BH calls as a description of this
experiment, and rely on the within-contrast set tests and the cross-siRNA comparison for
gene-specific claims. The facility's own pairwise t-tests in the delivery are per ion mode
and undeduplicated, and are not used.

## Lipid-treatment lipidomics (Table S31)

`--lipid-treatment-only` (added 12 December 2026) analyses the lipid arm of the CSB335
experiment: primary hepatocytes treated with Cer(d18:1/16:0), Cer(d18:1/18:0),
Cer(d18:1/22:0), Cer(d18:1/24:1(15Z)), SM(d18:0/16:0) or LPS(18:0), against vehicle, in 28
wells as four consecutive sets of the seven conditions. The paired RNA-seq is Figure S14A
and Table S21 (Workflow 19). Inputs, delivery hashes and the roster are described in
[`data/metabolomics/lipid_treatment_csb335_exp3_20261113/README.md`](../../data/metabolomics/lipid_treatment_csb335_exp3_20261113/README.md).

```sh
Rscript scripts/workflows/07_validation_experiments.R --lipid-treatment-only --validate-only
Rscript scripts/workflows/07_validation_experiments.R --lipid-treatment-only --output=results/runs/workflow07_lipid_treatment
```

**Intake.** Identical to `--enzyme-kd-only`, reusing its reader, merge and chain annotation
(`ekd_read_mode()`, `ekd_merge()` and `ekd_chains()`, which take the delivery's expected
counts as an argument). Only `Normalized_TIC` is read. Negative and positive mode are
stacked (409 + 704 features, 10 pooled QCs each; the 21 December 2026 third export, whose negative mode adds the tentative LPS 18:0*): internal standards (18) dropped; the
higher-QC ion kept where one annotation is measured more than once (237 dropped);
repository-excluded classes dropped (21); one canonical-name collision resolved. 836 lipids
remain. `feature_ledger.csv` records every feature's fate.

**Model.** limma on log2 TIC, one coefficient per arm plus an additive block for the four
replicate sets; each arm contrasted with vehicle, BH within each contrast. The unblocked fit
is kept as a sensitivity; its t statistics correlate ≥ 0.996 with the primary fit in every
arm.

**Uptake.** `applied_species_uptake.csv` looks up each arm's applied species by its
canonical name (`LTX_APPLIED`) rather than reporting the top mover, so a mislabelled arm
fails instead of being confirmed. LPS is looked up as `LPS(18:0*)`, the facility's tentative
annotation (retention time and m/z only, no MS/MS of its own), and its row is marked `tentative`.

**Results (run of 21 December 2026 on the third export, primary model; every value except the LPS row is identical to the 12 December run).**

| Arm | Applied species | Fold change | q | Rank by \|logFC\| in class | Lipids changed (q ≤ 0.05) | of which other classes |
| --- | --- | --- | --- | --- | --- | --- |
| C16-Cer | Cer(18:1;O2/16:0) | 5.2 | 4.2 × 10⁻¹⁴ | 1 of 39 | 1 | 0 |
| C18-Cer | Cer(18:1;O2/18:0) | 39.8 | 2.7 × 10⁻¹⁸ | 1 of 39 | 3 | 1 |
| C22-Cer | Cer(18:1;O2/22:0) | 23.8 | 1.2 × 10⁻¹⁸ | 1 of 39 | 285 (30 up, 255 down) | 272 |
| C24-Cer | Cer(18:1;O2/24:1) | 6.2 | 1.1 × 10⁻⁴ | 1 of 39 | 25 | 17 |
| SM | SM(18:0;O2/16:0) | 23.6 | 1.8 × 10⁻²¹ | 2 of 46 | 10 | 8 |
| LPS | LPS(18:0*), tentative | 1.26 | 0.66 | 1 of 1 | 0 (lowest q = 0.41) | 0 |

Every applied ceramide and the SM rose 5.2- to 39.8-fold (all q < 0.001), while the tentative LPS 18:0* did not rise detectably, the values the
manuscript quotes with Table S31. Only Cer(d18:1/22:0) broadly remodelled the lipidome,
mostly downwards and mostly outside the ceramide class (Figure S10H), mirroring its broad
transcriptional response (Figure S14A).

### Chain specificity of the C22:0 response (Figures 4H, S10G–H and S12C)

`scripts/reports/c22_ceramide_chain_specificity.R` (17 December 2026) reads the saved
tables of this section together with the FCG lipid effect and the CF453 diet results, and
refits nothing. It supplies the premise the lipid-treatment arm otherwise lacks:

- **4H** (Figure S15F until 18 December 2026; Figure 3G from 18 to 20 December, then split
  between S10I (S10J until 25 December 2026) and S12C; Figure 3G again from 24 December, when James asked for the
  18 December panel back; Figure 4H from the evening of 24 December, when Figure 4E was
  split into E and F and every later letter moved up one). Over the 138 N-acyl-resolved
  sphingolipids of the FCG lipidome
  (chain rule as `saved_panels_lipids.R::msp_lipid_chains`, the rule behind Figure S15),
  C22 is the only N-acyl length with a clear male bias (median gonadal t +4.93, n = 23);
  C20 is marginally positive (+0.44, n = 8) and every other length with n >= 3 is
  female-biased, as `fcg_sex_effect_by_nacyl_chain.csv` and the panel caption both record.
  C22 is also the only applied chain that
  changed transcription: 1,726 genes against 2 for C16:0, 0 for C18:0 and 0 for C24:1. The
  range of delivery across the four arms was printed on the panel from 24 December and cut
  on 25 December (James: "3g drop the delivery 5-40x in every arm"); the control it carried
  is now made in the Results from Table S31 alone, and is what keeps those three zeros from
  being read as three failed treatments.
- **S12C.** The same C22 peak appears in CF453 on both diets; Cer(18:1;O2/22:0) is
  male-biased at t = 8.54 (q = 7.4e-08) on standard and t = 5.83 (q = 2.4e-05) on Western
  diet.
- **No panel** (Figure S10G until 25 December 2026, when James dropped it: "drop"). The
  loading is specific: each of the four applied ceramides rises only in its own arm
  (+2.37, +5.31, +4.57 and +2.64 log2; q <= 1.1e-4), and no off-diagonal ceramide effect
  exceeds 0.26 log2 or reaches significance (q >= 0.19). The applied SM is the one
  exception in the matrix: it rises in its own arm (+4.56 log2, q = 3.9e-21) and also
  falls in the C22:0 arm (-0.37 log2, q = 0.0011). Figure 4F now draws the delivery of all
  four applied ceramides in a main figure and supersedes the panel, and the specificity
  sentence moves to its legend. The matrix is still computed over every applied species and
  every arm, written to `applied_species_loading_matrix.csv` and asserted on every run.
- **No panel.** Delivery does not explain the specificity: C18:0 ceramide reached 39.8-fold
  over vehicle and changed no genes, against 23.8-fold and 1,726 genes for C22:0. The
  delivery-against-response panel was dropped on 20 December 2026; the numbers are still
  computed and asserted on every run, and stay in `delivery_versus_response.csv` and
  Table S31.
- **S10G** (S10J until 25 December 2026, then S10I until 26 December). Hallmark GSEA of the C22:0 arm: MYC targets, E2F targets, G2M, mTORC1 and the
  unfolded protein response up; xenobiotic, bile-acid, coagulation, peroxisome and
  fatty-acid metabolism down.
- **S10H** (added 25 December 2026 as S10K, relettered the same day and again on
  26 December). The lipid side of the same arm, drawn beside S10G: one
  dot per changed species, stacked outward from zero, decreased left and increased right,
  with the lipid classes as rows. 238 of the 700 measured species changed, 224 of them
  downwards, across 18 of the 24 classes; 13 of the 238 are in the ceramide class that was
  applied and 225 are outside it, and the three ceramides that rose are the applied C22:0
  species and its two backbone variants. The Results had carried those counts as text alone
  and cited S10G, which draws no lipids. Per-class counts are in
  `c22_lipidome_response_by_class.csv`; all five totals are asserted against
  `lipids_changed_per_treatment.csv` on every run.

**The lipid-response counts in the table above are stale and are not this script's.** They
are the run of 21 December 2026, before the BMP/PG repair of the CSB334/CSB335 lipid tables
on 24 December. Counted from `TableS31_lipid_treatment_lipid_effects.csv` as it now stands,
the arms give C16-Cer 1, C18-Cer 2, **C22-Cer 238 (14 up, 224 down)**, C24-Cer 27 and SM 8,
against the 1, 3, 285 (30 up, 255 down), 25 and 10 printed above. Figure S10H draws the C22
arm's counts from the current table and asserts them against
`lipids_changed_per_treatment.csv`, so the panel and the saved result cannot drift apart;
the gene counts, the chain curve and the delivery folds are unchanged either way. The table
above still needs the next `--lipid-treatment-only` run before it is quoted.

**Not supported by these data.** The C22:0 response does not masculinise the hepatocyte
transcriptome: against the FCG gonadal hepatocyte effect, Spearman rho is +0.06 over all
13,163 matched genes but +0.02 (p = 0.7) over the 388 robustly sex-biased ones, and
male- and female-biased sets shift alike (median t -0.44 and -0.62, p = 0.73). It does not
reproduce the in vivo Western-diet response either (rho -0.09 to +0.04). Masculinisation of
the lipidome is weak though the strongest of the six arms (rho +0.16, p = 4e-04). Write the
claim as chain-specific bioactivity, not as recapitulation of the male liver.

**Rejected analysis.** decoupleR ULM on the MSigDB GTRD collection returns 194 of 409 TFs at
BH < 0.05 for this arm, led by chromatin factors (HSD17B8, DIDO1, KAT5, SETD1A). That is the
promoter-proximity bias of GTRD, not a regulatory result, and it is not reported.

**Vulnerabilities.** The replicates are wells from one experiment, not animals. Delivery of
LPS(18:0) is unproven: the only candidate feature is a tentative annotation that barely rises in the LPS arm, so the LPS null cannot be attributed to the lipid rather than to the
treatment. PC1 and PC2 (25% and 20% of variance; `sample_pca.csv`) are dominated by the SM
arm, which separates from all others, and C22-Cer sits with vehicle on PC1 despite its 285
changed lipids.

## Figure 4F–G from saved inputs

The December layout reads the exported matched-lipid points and scores. The 5F
renderer also reads the saved prespecified male-periportal Mtmr11 result. See
the [saved-panel replay](saved_manuscript_panels.md).

```sh
Rscript scripts/workflows/07_validation_experiments.R --fig3fg-only --output=results/runs/fig3fg_matched
```

`scripts/core/validation_fig3fg.R` joins each focal gene's retained MOFA network
targets to the saved KD table by exact lipid ID. The historical parenthesis
filter applies to reference targets. The current data yield 210 unique lipids per
gene. The points, grey regression and pointwise 95% mean interval, and panel ULM
all use this per-lipid match set. The fit and ULM use original moderated
t-statistics. The point coordinates are capped at ±10 for display.

Both independent modes export `cyp2d9_validation_scatter.pdf`,
`cyp2c38_validation_scatter.pdf`, `Fig4G-G_matched.pdf`,
`Fig3FG_matched_lipids.csv` and `Fig3FG_matched_ULM.csv`. The CSVs record both
original and displayed t-statistics, the number of capped points, and the
native ULM scores and nominal p-values. The ULM score describes the across-lipid fit.

Figure-only dependencies are the two saved CSV inputs, decoupleR, ggplot2,
ggrepel and patchwork. The global mode supplies its freshly generated KD table
and loaded network to the same panel helper.

The [current panel index](../../results/current_panels.md) links the published
PDFs and plotted data. The publication includes hashes of the two saved inputs.

## Implementation and other outputs

Both adapters source the registry and shared FCG adapter, whose `zmu_require()`
checks the full declared package set. Generated runtimes additionally source
`analysis_config.R`, `datasets.R`, `support_functions.R`, and structural helpers.
The global adapter removes workspace clearing, binds an empty zonation candidate
set to avoid inherited interactive state, redirects only validation output paths,
and supplies the t-based mean-CI plotting helper. The global adapter skips the
old edge-table plotting loop for the two Figure 3 genes. The legacy
`global_network_validation_scores.csv` records the original 661-feature
background for the independent global analysis. (24 December 2026: that
background predates the 22 December deduplication and is left as the record of
what the legacy file holds; the current knockdown matrix has 554 features.)

Zonal outputs under `<ROOT>/fcg07/` include:

- `zonation_network_validation_scores.csv`, on-target/adaptive context results in
  `fcg07_checkpoint.rds`, `warnings.csv`, and zonal validation scatter PDFs.
- `Mtmr11_male_PP_prespecified_ULM.csv`,
  `Mtmr11_male_PP_prespecified_source.csv`,
  `Mtmr11_male_PP_ULM_background_source.csv`,
  `Fig5F_Mtmr11_male_PP_prespecified.pdf`, and its `panel_manifest.csv`. A
  same-root run also adds Figure 6F to the Workflow 05 panel manifest.
- `reference_provenance.csv` records the hashes of the selected checkpoint
  and networks and the saved knockdown t table.
- `structural_consistency/[gene]_structural_consistency.pdf` and
  `structural_consistency/consistency_structural_regression_summary.csv` for zonal
  candidates. Runtime: `runtime/07_zonation_validation_versioned.R` at root level.

Global-only outputs directly under its explicit fresh directory include:

- `knockdown_PCA.pdf`, `knockdown_ttop_list.RData`, `knockdown_t_table.csv`,
  `knockdown_heatmap.pdf`, `global_network_validation_scores.csv`.
- The matched Figure 4F–G exports above and the Cyp2b9 scatter.
- `validation_summary.csv`, global `structural_consistency/` plots/regressions,
  `warnings.csv`, `runtime/07_global_validation_versioned.R` and its section ledger.

Additional old/new comparison tables and unchanged-KD-fit audits belong to the
retrospective FCG report driver/Workflow17 audit mode, not to the plain07 wrapper.

## Method and interpretation contracts

[Figure S17D and Table S19](19_manuscript_cohort_panels.md#sirna-efficiency-across-five-rounds)
use the saved April global-network on-target ULM scores from this workflow.
Workflow 19 refits the five RNA-seq rounds and pairs the outcomes with the
transcript efficiency measurements.

Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive candidates are
Sult3a1/Mtmr11 when available. Adaptive best-context scores remain distinct from
prespecified Mtmr11 male-PP validation. Structural consistency is correlation times
KD t-statistic times minus1, with SM/BMP/PG/TG focus classes. The original global
score background and the Figure 4F–G matched-only score have distinct feature
counts. Zones are paired RNA
profiles and lipids are measured at whole-liver level. Preserve lowercase gene
matching and the exact network filenames. The original parenthesis-based target
filter is historical scoring behavior, not a general lipid-name identity rule.

The base-R mean-CI helper is a plotting-dependency replacement for Hmisc's normal-
theory t interval; it does not change ULM or regression calculations. Actual
independent global reproduction previously matched all KD fits, global ULM values
and global structural regressions at1e-12 after matching tied lipid rows by ID.

## Historical engine map and production record

The frozen engine's original1113-line map was:1 configuration,2 KD import,3 PCA,
4 limma KD fitting,5 heatmap,6 global ULM,7 global scatters,8 zonal ULM,9 zonal
scatters,10 combined summary,11 structural consistency. Its original fixed
`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/` outputs and automatic combined execution are historical;
the maintained mode table above defines current behavior.

## Versioned zonation-reference update, 16 November 2026

`scripts/reports/run_zonation_update_fcg.R` and its isolated
`scripts/core/zonation_update_fcg.R` adapter rerun only the zonation-dependent
validation and structural-consistency sections against the revised FCG WF05
networks. Outputs are under `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/`;
historical validation outputs are preserved. This records the production
comparison; current defaults are the zonal wrapper mode described above. The global
MOFA validation and knockdown fit are unchanged. The saved knockdown t-table
is reused directly and independently checked against all five saved limma
toptables to numerical precision.

The historical adaptive best-context plots/scores are preserved as a separate
versioned branch. An additional prespecified **Mtmr11 male-periportal** result
and panel prevent an adaptive context choice from changing the manuscript's
stated validation target. All four historical Figure 6D genes continue to meet
the revised gene-selection rule, including Mtmr11.

Native `decoupleR::run_ulm()` uses the full 554-feature knockdown matrix and
zero prediction weights for features absent from the reference network. The
scatter contains the 345 matched lipids with measured in-vivo correlations;
it must not imply that all 554 features have measured correlation zero. A
separate background ledger distinguishes unmatched zero ULM weights from
measured correlations. Preserving this background exactly reproduces the
archived Mtmr11 score -7.211103 (`p=1.527607e-12`); the revised reference gives
-6.791136 (`p=2.487504e-11`). Both references use 22 male animals, not the
pooled FCG sample size of 43. Matched-only ULM is a different statistic and is
not substituted for the historical method. (Superseded, noted 25 December 2026: these are
the pre-deduplication values. `Mtmr11_male_PP_prespecified_ULM.csv` now holds 325 matched
lipids and a score of -6.646241, `p=7.229567e-11`.)

Comparison tables include native scores/p-values, explicitly labelled
on-target BH summaries, matched correlation vectors, selected-context
structural regression summaries and the unchanged-fit audit. The original
parenthesis-based WF07 target filter is retained for faithful replay; the
three measured FCG features without parentheses do not overlap the knockdown
data, so their omission does not change these validation scores.

The legacy `stat_summary(mean_cl_normal)` plotting layer has a local base-R
fallback because Hmisc was unavailable from the active R package repositories.
It uses the documented normal-theory t interval (mean plus/minus the
t-quantile times its standard error) and was checked against `stats::t.test`.
This is a rendering dependency repair; ULM and regression calculations are
unchanged. Final warning logs contain no failed statistical plotting layers.

## Lipid class harmonisation (18 December 2026)

One function, `harmonised_lipid_class()` in `scripts/core/lipid_classes.R`, now assigns the lipid class in every lipidomics
intake (FCG, WD, CF453, Cyp2c38 KO, enzyme knockdown and lipid treatment). The FCG lipidome of Figures 1-5 is the reference
vocabulary. Later facility exports annotate FAHFA, TG estolides and SM_3O, which the FCG export does not. No species is dropped:
FAHFA species are counted as FA, TG estolides as TG and SM_3O as SM, and CoQ8, CoQ9 and CoQ10 form one class, CoQ. Class-level
displays show a class only when it has at least five species in the cohort (`lipid_class_min_species`, the Workflow 03
enrichment threshold). This replaces the earlier display rule that put FAHFA in the place of LPG.

`validation_enzyme_kd.R` uses it for CSB334 and CSB335; there it only merges CoQ8 and CoQ9. Tables S15 and S31 keep the old CoQ8/CoQ9 labels until the next run of `--enzyme-kd-only` and `--lipid-treatment-only`; no panel shows these classes.
