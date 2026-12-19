# Lipid classes harmonised across all lipidomics cohorts (18 December 2026)

Branch `james/lipid-class-harmonisation`, from `cef141c` (`james/first-submission-style`).

## Why

Figure 6 showed lipid classes that no earlier figure had, mainly FAHFA. They are not new biology in the older CF453 mice:

- The facility's later MS-DIAL exports annotate FAHFA, TG estolides (TG_EST) and SM with an esterified acyl chain (SM_3O).
  The FCG export behind Figures 1-5 has none of these annotations, and no CF453 FAHFA m/z has a match in it.
- The same saturated FAHFA series (24:0 to 36:0) is in the Cyp2c38 KO liver export, and a similar one is in the April 2025
  in vitro transfections. The annotation follows the processing batch, not the age of the mice.
- In CF453 the 15 FAHFA species co-vary as one series (median r = 0.89 across mice, against 0.31 for fatty acids).
- CoQ8, CoQ9 and CoQ10 were three one-species classes, because the class was the text before the first bracket.
- Figure 6J, S19D and the older `figure_6.R` replaced LPG with FAHFA in the display by hand.

## What changed

- New `scripts/core/lipid_classes.R`: `harmonised_lipid_class()` and `lipid_class_min_species = 5`. The FCG lipidome is the
  reference vocabulary. **No species is dropped** (James): FAHFA species are counted as FA, TG estolides as TG and SM_3O as SM
  (the class prefix already did this), and CoQ8/9/10 form CoQ. Class-level displays show a class only with at least five
  species in that cohort, the threshold of the Workflow 03 class enrichment.
- Used by every lipidomics intake: `wdsd_intake.R` (CF453), `wd_intake.R` and `wd_crosscohort_setup.R` (WD),
  `wp1_workflow.R` (Cyp2c38 KO), `validation_enzyme_kd.R` (CSB334/335), `enrichment_analysis.R` (default class of the
  Workflow 03 enrichment) and `zonation_update_fcg.R`. Registered as evidence of Workflows 05, 07, 07b, 07c, 11, 13, 14, 17, 27.
- The FAHFA-for-LPG display rule is removed from `cf453_gene_lipid_stability.R` (6J), `cf453_sex_bias_by_diet.R` (S19D),
  `cf453_revised_figure6.R` (two-block 6J reference) and `figures/figure_6.R`. `tests/test_cf453_revised_figure6.R` checks
  the new display.

## Results rerun and promoted

Workflows 14, 15 and 16 were rerun in `results/runs/cf453_release_20261218` and replace the tracked files, as on 16 December.
The reports `cf453_manuscript_panels.R`, `cf453_revised_figure6.R`, `cf453_sex_bias_by_diet.R`,
`cf453_gene_lipid_stability.R` and `cf453_anchor_persistence.R` were rerun in `results/runs/lipid_classes_20261218`.

- **Every species-level result is identical** (maximum difference 0 in all Workflow 14-16 tables). Only the class column
  changed, for 15 FAHFA and 3 CoQ species. CF453 has 27 classes instead of 30 and still 1,129 lipids.
- Panels with identical content: 6F, 6G, 6H, 6I, 6K, S19C, S19E. PDFs that changed only in their timestamp were left as they were.
- **Figure 6J (main figure, needs redoing in Illustrator):** FAHFA and LPI (3 species) are gone; FA has 70 species. FA
  changes: female PC -3 (before -3), female PP -7 (-6), male PC +1 (-3), male PP -8 (-4). Every other class is unchanged.
  All 108 bootstrap ranges include zero.
- **Figure S19D:** 18 classes (LPI and LPG are not shown, FAHFA is in FA). BH now runs over 18 classes; p values are
  unchanged. Nine classes reach q ≤ 0.05: the same eight towards males (TG, PI, PE, LPE, DG, LPC, PS, Cer) and **CE towards
  females (q = 0.046, before 0.052)**. FA p = 0.26.
- Independent QA: `qa_cf453_diet_impact.R` 170 and `qa_cf453_diet_rewiring.R` 678 check groups pass. `--exports-only` was not
  rerun (needs a `QA/cli_replay` copy that the 16 December release did not keep), so `independent_export_checks.csv` is from
  16 December.
- Hash ledgers `current_release_artifacts.csv` and `result_layout_20261120.csv` record the 16 new files; the panel checksums
  in `results/figure_panels/panel_manifest.csv` record the new 6J and S19D. Table S30 regenerated (only its input-hash file changed).

## Not rerun (saved tables keep the old labels until their next run)

- Workflow 11 (Cyp2c38 KO): 12 FAHFA species are FA from now on. Statistics do not use the class; the manuscript uses only
  `ulm_followup/`, which has no class column.
- Workflow 07 `--enzyme-kd-only` / `--lipid-treatment-only` (Tables S15, S31) and Workflows 03, 05, 13, 17: only CoQ8/CoQ9(/CoQ10)
  merge into CoQ. No displayed panel shows these classes, and in FCG both are below the five-species threshold.
- Validated: Workflow 11 `--validate-only`, Workflow 07 `--enzyme-kd-only --validate-only` and `--lipid-treatment-only
  --validate-only`, `wd_load_inputs()`.

## For the manuscript (docs layer, not done here)

- S19D text: "eight of 20 classes" becomes 18 classes; CE now reaches q ≤ 0.05 towards females.
- 6J legend: no longer "FAHFA in place of LPG"; classes with at least five species, FAHFA counted as FA.
- Methods: one sentence on class harmonisation (FCG vocabulary, FAHFA/TG estolides/SM_3O assigned to FA/TG/SM).
- 6K keeps the facility's species names, so two male-pericentral links still read FAHFA(16:0/10:0;O) and
  FAHFA(6:0/16:0;O) (James, 18 December: keep the names). The Figure 6 legend says that FAHFA species are counted as FA in
  class-level panels. 6K is the only figure panel that shows "FAHFA".

## Checks

`verify_repository_organization.py` passed (0 byte mismatches), `audit_github_readiness.py --strict` ready,
`build_workflow_documentation.py --check-shared` passed. Tests: `test_cf453_revised_figure6.R`,
`test_cf453_manuscript_panels.R`, `test_cf453_figure6_plots.R`, `test_wdsd_lipid_overlap_audit.R` pass.
