# Every lipidome handled the same way, and CF459 dropped

**22 December 2026.** Asked after the CF453 lipids were found to have slipped through the
Workflow 49 re-run: *"all lipidomics data in the paper should get handled the same way, with
reference to fcgl dataset... please double check, given the discovery that the cf453 lipids
slipped through the cracks."* The audit below is the answer. James then read gap A and said
**"drop cf459 completely"**, which is done and recorded in the second half of this note.

The rule the audit checks: every lipidome in the paper goes through Workflow 49
(deduplication: one row per compound, the co-elution rule, internal standards and non-lipids
removed, every dropped feature in a ledger) and Workflow 50 (named through the crosswalk
against the FCG panel, `fcg_liver_csb126`), and every analysis reads *that* table rather than
a facility export or a pre-deduplication merge.

## What the data level looks like

Uniform, 13 of 13. Every folder in `data/lipidomics/` carries the same seven files, appears in
`manifest.csv`, in `lipid_feature_dedup_summary.csv` and in `lipid_crosswalk.csv`, and is
crosswalked against `fcg_liver_csb126`, which is the single `status = reference` experiment
(1,197 rows). Crosswalk row counts equal the kept counts exactly.

`scripts/maintenance/check_lipidomics_inputs.py` already checked the tables themselves. The
other half — that the analysis actually reads them — was not checked anywhere, which is how
CF453 slipped. It is now `scripts/maintenance/check_lipid_consumer_uniformity.py`, with the
per-file reasons in `docs/provenance/lipid_raw_read_allowlist.csv`. Every string literal in
`scripts/` naming a facility export, a legacy per-class table or a pre-deduplication merge must
be accounted for there, with its count: a new raw read in a file that is already listed changes
the count and fails too.

## The gaps

**A. CF459 was never in the system at all.** `data/metabolomics/wd/lipidomics_wd.csv`, the
WD-only cohort of Workflow 13 (8 mice, `cf459-1..4` and `13..16`, 1,462 feature rows), was not
in `data/lipidomics/manifest.csv`, had no Workflow 49 table and no Workflow 50 crosswalk row.
It could not be given one: the file is a facility merge carrying only `Alignment ID` and
`Metabolite name` — no retention time, no QC injections, no adduct, no formula — so neither
the co-elution rule nor the QC-CV filter can be applied to it, and **no per-mode CF459 export
exists anywhere under `/omics/odcf/analysis/OE0538_projects/DO-0012`** (searched to depth 7;
the only CF459 files are the RNA fastqs under `submissions/43329/`). `wd_intake.R` was honest
about this — it set `analytical_qc_available = FALSE`, `adduct_available = FALSE`, and refused
ambiguous canonical-name joins outright — but honest is not the same as uniform.
**Closed by dropping CF459**; see below.

**B. A second, disagreeing deduplication in the sorted-hepatocyte panels.** *Open.*
`sorted_fraction_profiles()` in `scripts/reports/cohort_panels_sorted.R` reads the raw
per-mode export, drops only features whose name starts with `IS`, defaults
`deduplicate = FALSE`, and when enabled deduplicates **by metabolite name only**, keeping the
highest mean QC. Workflow 49 keeps 797 of 1,187 features for
`sorted_hepatocytes_exp1_20261106`, by name *and* by the co-elution rule across modes. The
limma fits per zone therefore run on up to 1,187 features under a different rule.
`cohort_panels_sorted_inferred.R`, `cohort_panels_sorted_maldi.R` and
`cohort_panels_assay_reference.R` go through the same function. Fix: read
`lipid_intake_wf49("sorted_hepatocytes_exp1_20261106")`. Not done here because it changes
Workflow 19 sorted-cohort panel numbers, which is James's call.

**C. The siRNA round-1 lipids are read pre-deduplication.** *Open.*
`scripts/reports/cohort_panels_sirna.R` reads `march19-lipids` and `march25-lipids` from
`data/metabolomics/lipidomics_2025031{9,25}transfections.csv`, while `scripts/config/datasets.R`
and Workflow 38 read the Workflow 49 tables for the same two rounds (396 lipids each). The
repository reads one cohort two ways. Fix is a path swap; it changes the cross-scoring inputs,
so it is left for James.

**D. `cf453_sex_bias_by_diet` is stale — the CF453 crack itself.** *Open.* Its `sbd_paths()`
now reads the deduplicated `cf453_direct_diet/tables/lipid_results.csv` (966 lipids, canonical
names, byte-identical to `results/runs/rerun_wf15_final/`), but the component was never in
`scripts/runners/lipid_dedup_rerun_20261221.sh`, so its own promoted outputs were not
regenerated: `tables/body_weight.csv` still holds 1,129 rows keyed `WDSD_0010`-style, the
pre-deduplication WDSD feature IDs. Figures 6G, S25C and S25D are drawn from those numbers.
The fix is to add the step to the runner and re-run; the panels change, so James sees the
deltas first.

**E. Workflow 03's bubble PDFs.** *Open, cosmetic.* Step 7.5 builds
`lipidomic/bubbles_DBC/*.pdf` from the pre-deduplication per-class tables in
`data/metabolomics/for_bubbles/`, while the analysis around it runs on
`fcg_liver_csb126_matrix.csv`. No manuscript panel reads `bubbles_DBC` — Figures 1E-1H come
from `render_saved_manuscript_panels.R` off the saved `structural_model` results — so this is a
legacy side-output sitting inside `results/current`, not a wrong figure.

**F. `wp2_report.R` prose.** The generated report's `input_link()` lines still name the facility
exports, although the data is read through `wdsd_intake.R`, which reads the Workflow 49 table.
Documentation mismatch only.

**G. `lps_uptake_panel.R`.** Reads one named feature, `LPS 18:0*`, straight from the raw export.
Workflow 49 keeps that feature (neg, alignment 3333, `fate = kept`), so the plotted values equal
the deduplicated ones and the statistic comes from the saved Workflow 07 table. Fragile rather
than wrong.

## What was *not* a gap

Worth recording, because each looked like one:

- `ekd_merge()` (CSB334, CSB336, lipid treatment, pnpla3) reads the Workflow 49 table and the
  Workflow 50 crosswalk; it was rewritten to do so on 22 December. The raw delivery paths it
  also names are hashed for provenance only. The 847 → 799 and 859 → 811 gaps against the dedup
  summary are `EKD_EXCLUDED_CLASSES` and `EKD_EXCLUDED_ONTOLOGY`, not a second deduplication.
  (24 December 2026: the first gap now reads 851 → 803, the CSB336 dedup summary having gained
  four compounds in the BMP/PG repair, `docs/corrections/2026-12-24_bmp_merged_into_pg.md`. The
  second is pnpla3, which that repair does not touch, and still reads 859 → 811. The exclusions
  themselves are unchanged.)
- Everything under `scripts/figures/` is James's original source block, superseded by
  `scripts/reports/render_saved_manuscript_panels.R`. No runner and no workflow document calls
  them. `figure_1.R`, `figure_s1.R`, `figure_s2.R` and `figure_s3.R` still recompute from the
  1,254-lipid `Lipid_data_file_JPC_cleaned.csv`, which is why they must not be re-run as if they
  were producers.
- `load_lipid_structural_features()` in `structural_analysis.R` defaults to
  `for_bubbles_with_names/` and is never called anywhere.
- `datasets.R`'s `validation_expt1` and `validation_expt2` already carry their own annotation:
  the first is absent from the repository, the second is an sx42-well plate with no Workflow 49
  table.
- `build_lipidomics_inputs.py` (the intake), `audit_duplicate_features.py` and
  `31_fcg_lipid_matrix.py` (audits), `41_internal_standard_renormalisation.R` (a declared
  sensitivity analysis of the facility normalisation itself) and `30_table_s30.py` (sample
  rosters) all read raw exports because that is their subject.
- The `cf459` matches in `results/causal_modelling/` and `support/cosmos_mouse/` are substrings
  of enzyme hashes such as `Enzyme__cecf459113e1bac7`, not the cohort.

## Dropping CF459

Removed, 44 tracked files:

| What | Files |
| --- | --- |
| Workflow 13 entry and its five core modules | `scripts/workflows/13_wd_crosscohort_robustness.R`, `scripts/core/wd_crosscohort_{workflow,setup,statistics,presentation}.R`, `scripts/core/wd_fcg_comparison.R`, `scripts/core/wd_intake.R` |
| Report builder | `scripts/reports/build_wp3_report_pdf.py` |
| Tests | `tests/{qa_wd_crosscohort_actual,qa_wd_fcg_comparison_actual,test_wd_crosscohort_setup,test_wd_crosscohort_statistics,test_wd_crosscohort_workflow,test_wd_fcg_comparison,test_wd_intake}.R` |
| Plan and saved comparison | `docs/workflow_plans/13_wd_crosscohort_robustness.md`, `miscellaneous/comparisons/wd_crosscohort_robustness/` (11 files) |
| Data | `data/metabolomics/wd/lipidomics_wd.csv`, `data/RNA/pseudobulk_csv/wd_cell_types/` and `wd_zonation/` (7 files each, 42 MB) |
| Input documentation | `data/WP3_INPUTS.md`, `data/wp3_input_migration_manifest.csv` |

Edited: `scripts/config/analysis_release.json` (the `wd_cell_types_transport` and
`wd_zonation_transport` registry keys, `historical_wf13`, and the
`results/wd_crosscohort_robustness` relocation), `docs/workflow_dependencies.json` (the
Workflow 13 entry, 249 lines), `docs/manuscript_index.json` (Workflow 13 removed from the
section-05 supporting item), `docs/provenance/current_input_manifest.csv` (the 14 CF459
transport rows, 71 → 57), `scripts/maintenance/verify_repository_organization.py` and
`scripts/maintenance/audit_github_readiness.py` and `build_pseudobulk_input_index.py` (the two
registry keys and transport roles; the readiness check's hardcoded "nine" is now
`len(TRANSPORT_ROLES)`), `scripts/maintenance/export_pseudobulk_csv.R` (seven sources → five),
`scripts/workflows/41_internal_standard_renormalisation.R` (the CF459 export left its
inventory), `tests/qa_pseudobulk_csv_consumers.R` (the `wd` role), `PIPELINE.md`,
`miscellaneous/README.md`, `docs/REPOSITORY_ORGANIZATION.md`, `docs/PSEUDOBULK_CSV_INPUTS.md`,
`data/RNA/pseudobulk_csv/README.md`, `scripts/reports/README.md`,
`scripts/reports/build_zonation_update_report.py`, `data/WP1_WP2_INPUTS.md` and five workflow
plans (05b, 12, 14, 17, `_meta_cross_workflow_overview`). `docs/analysis_catalog.csv`,
`docs/workflow_dependencies.csv` and `docs/WORKFLOW_REFERENCE.md` are generated and were
rebuilt, 69 workflows → 68.

`tests/test_analysis_provenance_identity.R` used `wd_zonation_transport` as its fixture
manifest; it now uses `current_wdsd_zonation_transport` and passes. Any pseudobulk_csv
transport serves.

**Nothing in the manuscript changes.** Workflow 13 produced no manuscript panel and no
supplementary table: it is absent from `results/current_panels.md`, `docs/manuscript_index.json`'s
figure and table maps, `docs/SUPPLEMENTARY_TABLE_FILES.md` and `docs/MANUSCRIPT_RESULTS_REPLAY.md`,
its outputs lived under `miscellaneous/comparisons/`, and no CF459 reference appears in
`docs/manuscript_drafts/`. It was an internal robustness comparison. The reviewer letter was not
checked line by line against it — if any response cites a Western-diet cross-cohort robustness
check, that sentence now has no analysis behind it and must come out.

### What was deliberately left alone

The dated provenance ledgers record a state that was true when they were written and are not
rewritten to hide the removal: `docs/provenance/repository_migration_20261116.csv`,
`repository_migration_plan_20261116.csv`, `workflow_documentation_audit_20261118.json`,
`pseudobulk_csv_distribution_20261118.json`, `pseudobulk_csv_roundtrip.json`,
`pseudobulk_csv_transport_qa.json` and `archive_recovery.csv` all still name CF459, as do the
handoffs, `docs/research_plans/2026-10-05_Western_diet_and_Cyp2c38_analysis_plan.md`, and the
archived snapshots under `miscellaneous/documentation/` and `miscellaneous/quick_tests/`.
`tests/qa_cf453_*.R` keep asserting that no CF459 path appears in CF453 provenance; the guards
cost nothing and now hold trivially.

The source objects `data/RNA/wd/wd_pseudobulks.rds` and `wd_zonation_pseudobulks.rds` were never
in this checkout, so nothing was deleted there. They remain in the shared archive at
`../original_datasets/wd_snrnaseq/`, and `lipidomics_wd.csv` at
`../original_datasets/wd_lipidomics/`, should the cohort ever be wanted again; the git history of
this branch holds every removed file.

### Checks after the removal

| Check | Result |
| --- | --- |
| `check_lipid_consumer_uniformity.py --allow-open` | passes; 33 scripts, 109 raw reads, all allowed; 6 open gaps listed |
| `build_workflow_documentation.py --check` / `--check-shared` | pass, after rebuilding the generated documents and the code snapshot |
| `verify_repository_organization.py` | `passed: true` (the 14 CF459 rows had to leave `current_input_manifest.csv` first) |
| `audit_github_readiness.py --strict` | `ready=True`, 4,520 files, 0 above 100 MiB |
| `tests/test_analysis_provenance_identity.R` | passes on the new fixture |
| `tests/test_approved_output_guard.R`, `test_moon_manuscript_route.R`, `test_wdsd_lipid_overlap_audit.R` | pass |
| `tests/test_workflow_documentation.py`, `test_github_readiness_links.py`, `test_catalog_promotion.py` | pass |
| `tests/test_analysis_release.R` | stops where it did before, on the ignored `results/current/06_.../cf453_models/models.rds`, which is absent from this checkout |

---

## Addendum, 22 December 2026 (evening): every gap closed

The findings above stand as written. James asked for a judgement call on each of the six gaps
left open and then for them to be fixed, so this records what was decided and what changed.
Commits `43786ba` and `cddcd48`; gap A was already closed by `0a0cdaf`.

**B — fixed, and the design question it raised answered.** The reason the sorted panels read the
raw per-mode export is real and not a mistake: the delivery carries three normalisations
(RawData, TIC, BMIS) and Workflow 49 covers TIC alone, so a panel that needs raw areas cannot
read the Workflow 49 table. The fix separates the two things that were conflated. *Which feature
is which compound* is Workflow 49's decision and is now taken from the feature ledger and the
Workflow 50 crosswalk; *which normalisation* is still the panel's. This is the pattern
`cohort_panels_sorted_inferred.R` had already adopted on 22 December. It is opt-in through a new
`experiment =` argument, because `sorted_metabolite_sources()` reads the **metabolomics**
delivery, which has no Workflow 49 table at all — the first attempt broke S21C by assuming it did.

What moved:

| Panel | Before | After |
| --- | --- | --- |
| S3B fit | 491 features, name-deduplicated | 460 Workflow 49 compounds |
| S3B FCG match | 400 lipids, rho 0.7557, 87.27% agree | 369 (a strict subset), rho 0.7545, 87.30% |
| S21D two plotted PI lipids | — | identical to the last digit; only the feature label changed |
| S21D lipidome-wide fits | 947 lipids | 797 |
| S21E Experiment 4 ions | 121, rho 0.24, 10 concordant / 3 discordant | 125, rho 0.23, the same ten lipids / 4 |
| S21D inferred zone | 46 of 112 genes (41.1%) | 38 of 107 (35.5%) — already true in the promoted output; only the plan text was stale |

Over the 369 lipids S3B still matches, the t statistics correlate at 0.9998 (median |Δt| 0.05).
Two of them change sign, both within rounding of zero. S21E's Experiment 2 sign check crosses
0.05 the wrong way over all ions (66/110, p = 0.045 → 67/115, p = 0.093) and is unchanged on the
primary tier, which is the tier the panel reports; that is now stated in the Workflow 19 plan
rather than left for a reader to discover.

**C — fixed and verified against Workflow 38.** The decisive check was running the old facility
read and the new Workflow 49 read side by side against the saved Workflow 38 scores: the new read
reproduces Workflow 38 to 5.3e-15, the old one does not (max |ΔULM| 2.42). That settles which of
the two was right, rather than leaving it a preference.

The follow-up that could not be run in the afternoon — regenerating Table S19's round-1 ULM — was
unblocked in the evening when James supplied the bulk RNA at
`fcgl_paper/misc/data/primary_heps_rnaseq`. Checking it turned up something better: all eight of
the cohort's count and sample-sheet inputs are **byte-identical** to copies imported into
`data/RNA/primary_hepatocytes/` on 12 December. The cohort had simply never been repointed, so it
could not run from a clean checkout even though its data were present. Repointed, with the
knockdown-efficiency handoff imported beside them. Promoted Table S19 now has the deduplicated
ULM: 121 → 155 and 220 → 265 matched lipids, and three scores change sign — Cyp2b13 (+1.31 →
−1.00) and Cyp2d9 (−1.54 → +0.67) in round 1, Cyp2d9 (−0.37 → +0.72) in round 3. **All three are
non-significant before and after**, so no claim rested on their direction, but the reviewer letter
quotes round-1 scores and must be re-checked against the new table. A stale `Fig. S10A–D`
cross-reference also became `S13A–D`.

**D — fixed; this was the only gap that changed a promoted figure's numbers.** Added to the runner
as step `fig6sbd` and re-run. The gene rows of `main.csv` and `sensitivity.csv` came back
byte-identical, which is the check that the change is confined to lipids. The 6G lipid gap went
from +52% (p = 0.0066) to +56% (p = 0.0045) and S25D kept the same nine significant classes in the
same directions, so every conclusion survived — but `tables/body_weight.csv` had been serving 1,129
pre-deduplication rows to Figures 6G, S25C and S25D until now. Full delta table in the Workflow 15
plan.

**E — removed rather than rebuilt.** The 34 bubble PDFs could have been regenerated from the
deduplicated matrix, but nothing in the manuscript reads them and keeping a second, differently
computed view of the FCG lipidome inside `results/current` is how this class of problem starts.
Step 7.5, the PDFs, their 34 ledger rows and the declared outputs are gone; the
`for_bubbles/*.csv` input tables stay, so the step can be restored from history if a bubble figure
is ever wanted.

**F and G — fixed, no numbers involved.** `wp2_report.R`'s prose now names the Workflow 49 CF453
table (the FCG facility merge line stays, relabelled "for the annotation audit only").
`lps_uptake_panel.R` reads `lipid_intake_wf49()` and asserts that `LPS 18:0*` is `fate = kept`
with `n_features_merged = 1`, so the values are provably unchanged — the re-run's source CSV was
byte-identical and only the PDF's `/CreationDate` differed, so the tracked PDF was left alone.

Also fixed while here: `cf453_sex_bias_by_diet.R` wrote **absolute paths** into its promoted
`input_sha256.csv` for the two roles that resolve through `analysis_current()` and
`analysis_path()`, so the promoted manifest published this checkout's location. It now goes
through `analysis_portable_manifest()`. That is one of the 18 promoted files known to carry
absolute paths; the other 17 are still open.

### Checks after the fixes

| Check | Result |
| --- | --- |
| `check_lipid_consumer_uniformity.py` (no `--allow-open`) | **passes** — 31 scripts, 104 raw reads, 31 allowed, no open rows. First time it passes strictly |
| `build_workflow_documentation.py --check` | pass, after regenerating |
| `verify_repository_organization.py` | `passed: true` |
| `audit_github_readiness.py --strict` | `ready=True`, 4,488 files, 0 above 100 MiB |
| Workflow 19 `--cohort=sirna --validate-only` | reproduces Workflow 38; verifies all 27 Table S19 rows against the handoff |
| Workflow 19 `--cohort=sorted`, `--cohort=assays --panels=S3B` | run clean; deltas above |

### Still open after this note

- The reviewer letter's round-1 ULM quotes have not been re-checked against the new Table S19.
- 17 promoted files under `results/current` still carry absolute paths, and
  `docs/workflow_dependencies.json` plus three generated outputs still hand-write the absolute root.
- The manuscript and letter text has not been updated to any of the numbers above (register #5,
  `rerun-text-changes`).
