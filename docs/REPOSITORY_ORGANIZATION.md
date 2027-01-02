# Repository organization and provenance

The cleanup on 16 November 2026 promoted the approved expanded-marker analysis. Moves preserve bytes and copies are hash-verified. Later publication is recorded in Git history.

## Maintained locations

| Location | Role |
| --- | --- |
| `scripts/workflows/` | Numbered entry points. Workflows 05 and 14 read current zonal inputs. Workflow 17 offers a batch run. See the [script directory guide](../scripts/README.md). |
| `scripts/core/`, `scripts/config/`, `scripts/visualization/` | Shared implementations, release registry and plotting code |
| `scripts/core/engines/` | Frozen original 05/07 source bodies used by validated adapters |
| `scripts/moon/`, `scripts/pkn/` | Active optional causal workflows and resources |
| `scripts/maintenance/` | Organization, path resolution and GitHub checks |
| `tests/` | Maintained tests and independent numerical QA; generated test logs are not source |
| `data/RNA/pseudobulk_csv/` | Public pseudobulk CSV parts under 50 MB, with verified source values and original-object provenance |
| `data/RNA/zonation/current/` | Local expanded-marker source objects (excluded from Git), alongside retained scoring scripts and small compatibility CSVs |
| `results/current/` | Published results by Results section |
| `results/figure_panels/` | [Current individual manuscript panels](../results/figure_panels/README.md), grouped by figure with a portable checksum manifest |
| `results/runs/` | Git-ignored run outputs, source-data exports, local manuscript catalog and assembly proofs |
| `results/causal_modelling/` | Active optional causal outputs and priors |
| `results/legacy/` | Git-ignored complete prior result roots and access to the historical archives |
| `miscellaneous/` | Historical results, comparison branches, source, refactoring, scratch outputs and local state |

## Manuscript layout promotion

On 20 November 2026, the verified current results were published under
[the six Results sections](../results/README.md). The 16 November release remains
the scientific baseline. The [promotion ledger](provenance/result_layout_20261120.csv)
records each published path, original path, size and SHA-256. It also identifies
the verified replay additions and the two Figure 5C tables exported with only
the current rows. Preserved scientific files were copied byte for byte.

The previous flat results, including the complete 16 November bundle, were
moved into the ignored `results/legacy/pre_reorganization_baseline/` archive.
The local relocation inventory verifies 807 archived files and links. Output
versions, reports and comparisons omitted from the new tree remain available
there. Former tracked paths can also be recovered from Git commit
`8883c449f1a34675c2059e4d950264b19dffc994`. Private reviewer materials and meeting exports remain local.

Current workflow paths are documented in the [registry](../scripts/config/analysis_release.json).
Recorded paths resolve to a byte-identical published artifact when present
and to the legacy copy when a file was kept locally. Archived records and
their embedded paths retain their original bytes.

On 25 November 2026 the reviewed A4 layouts for Figure 5B and 5E were added under
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_manuscript_panels/`.
The maintained renderer reproduced the review PNGs and rendered PDFs pixel for
pixel and the source CSVs byte for byte. The [panel manifest and input hashes](../results/current/06_western_diet_and_gene_lipid_circuitry/cf453_manuscript_panels/README.md)
record the handoff. Previously published CF453 paths retain their native
workflow numbers and supply the data for the revised panels. See the [current Figure 6 index](../results/current_panels.md#section-06) for the December layout.

On 26 November 2026 the matched-lipid Figure 2I and old 3G exports were added to the
[panel index](../results/current_panels.md). Each panel uses 210 matched lipids.
The regenerated PDFs rendered identically to the review panels, and their source
tables matched byte for byte. The [input hashes](../results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/input_sha256.csv)
identify the knockdown table and hepatocyte gene–lipid network used for the export.

On 3 December 2026 the [manuscript index](../results/current_panels.md) was updated
to the revised manuscript. The [script relocation ledger](provenance/script_relocations_20261203.csv)
records the previous and archived paths, sizes and SHA256 hashes for the files
retired from `scripts/`. The release resolver maps the recorded source paths to
the [archive](../miscellaneous/older_code/retired_20261203/README.md).

On 9 December 2026 the whole-section RNA FISH zonation of 17 sham-operated and
gonadectomised csb177 livers was added as [Workflow 23](workflow_plans/23_gdx_rna_fish_zonation.md).
Its code and section metadata are byte-identical copies of the original analysis
folder. Its published results under
`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/` come
from a verified rerun in this repository. That run's panel replaced the six-core
Figure S13H formerly rendered by Workflow 19. The superseded intensity-dependent
readouts are archived in
[`miscellaneous/older_code/gdx_rna_fish_superseded_20261209/`](../miscellaneous/older_code/gdx_rna_fish_superseded_20261209/README.md).
The [import ledger](provenance/gdx_rna_fish_import_20261209.csv) records each
file's origin, size and SHA-256, and whether the rerun reproduced it.

On 10 December 2026 the MALDI-MSI analysis was added as
[Workflow 24](workflow_plans/24_maldi_msi.md). Its inputs in `data/maldi_msi/` are
derived from the MALDI upload in `DO-0012/maldi_msi` (sources and hashes in the
[data README](../data/maldi_msi/README.md)); its published results under
`results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/` are recorded in
`docs/provenance/maldi_msi_import_20261210.csv`.

On 11 December 2026 the CSB334 enzyme-knockdown lipidomics was added to
[Workflow 07](workflow_plans/07_validation_experiments.md#enzyme-knockdown-lipidomics-figure-s8c)
as `--enzyme-kd-only`. Its inputs in `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/` are the curated
MS-DIAL exports of `20261111_Lipidomics_Hepatocytes_Exp2.tar` (CRLF converted to LF); the
delivered and stored hashes of each file, and of the published results under
`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/`
and of the two panels drawn from them, are in
`docs/provenance/enzyme_knockdown_import_20261211.csv`.

On 12 December 2026 the CSB335 lipid-treatment lipidomics was added to
[Workflow 07](workflow_plans/07_validation_experiments.md#lipid-treatment-lipidomics-table-s31)
as `--lipid-treatment-only`. Its inputs in `data/metabolomics/lipid_treatment_csb335_exp3_20261113/` are the
curated MS-DIAL exports of the second delivery of `20261113_Lipidomics_Hepatocytes_Exp3.tar`
(CRLF converted to LF); the delivered and stored hashes of each file, and of the published
results under
`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/`,
are in `docs/provenance/lipid_treatment_import_20261212.csv`.

Also on 12 December 2026, the GH/STAT5 public reanalysis cited in the reviewer letter
became [Workflow 25](workflow_plans/25_gh_stat5_public_reanalysis.md). Its four GEO
workbooks are not shipped: `--fetch` places them in the gitignored
`data/RNA/public_gh_stat5/`, and each run verifies them against
`docs/provenance/gh_stat5_public_tables.csv`. The published run is
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/`.

The chain-length enzyme panel followed as [Workflow 26](workflow_plans/26_enzyme_panel.md).
It needs raw counts, so `scripts/maintenance/export_cell_type_counts.R` added two
counts-only exports, `data/RNA/cell_type_counts/{fcg,gdx}_cell_types/` (17.6 MB), from
the local `fcg_sci/fcg_pseudobulks.rds` and `gdx_sci/gdx_pseudobulks.rds`, with an exact
round trip; see [the pseudobulk input guide](PSEUDOBULK_CSV_INPUTS.md#counts-only-cell-type-exports).
The panel list is `data/RNA/enzyme_panel/enzyme_panel_97_list.csv`, and the published run is
`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/`.

[Workflow 27](workflow_plans/27_gonadectomy_reversal.md) scripts the gonadectomy reversal
numbers in Results section 2 (85.0%, GO modules, TF activity) from tracked Workflow 02
outputs; its run is in `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/`.

Three tracked-output gaps were closed the same day. Table S4 had no tracked file,
so Workflow 18's tables are now in `results/current/02_…/fcg_gonad_chromosome/`.
Figure S15E's statistics existed only in the gitignored `results/runs/`, so they are
now in `results/current/04_…/sorted_fractions/` (a byte-identical rerun).
`lipidomic/gonade_type_ttop.csv` is an older fit (773 significant lipids rather than
648) kept only as the frozen COSMOS PKN lipid universe; the guide now points to
`ttop_full_list.RData` for lipid counts.

[Workflow 28](workflow_plans/28_zonation_sex_permutation.md) adds the sex-label
permutation for the 173 sex-polarised zonation genes; its run is in
`results/current/05_sex_polarised_zonation_gene_lipid_interactions/zonation_sex_permutation/`.
[Workflow 29](workflow_plans/29_zonation_sex_neutral_markers.md) rescores the Figure 4A
hepatocyte zones without sex-biased markers; its run is in
`results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/`.
Workflow 19 reruns added tracked Tables S5, S7 and S23 to the section
`supplementary_tables/` folders, after a fix to `scripts/reports/cohort_panels_xo.R`
(reading a zip member through a pre-opened connection failed). Tables S9 and S14 are
tracked as well; both were re-exported on 24 December 2026 so that they hold the fit their
panels are drawn from. The limma 3.62.2 against 3.68.5 split that had kept them apart is
gone: since `adaptive.span = FALSE` is pinned at every `voom()` call (d5b2dae9) the two
versions give the same fits, and the pinned set is in
[`envs/R_limma_edger.txt`](../envs/R_limma_edger.txt). See the
[Workflow 19 plan](workflow_plans/19_manuscript_cohort_panels.md).
[SUPPLEMENTARY_TABLE_FILES.md](SUPPLEMENTARY_TABLE_FILES.md) maps each table number to its
tracked file.

Also on 9 December 2026, [Workflow 10](workflow_plans/10_xenium_analysis.md) became a
single script that rebuilds the Xenium workbooks from the public BioImage Archive deposit
S-BIAD3448 and checks them against the retained ones. The collaborator's four scripts it
replaces moved, unchanged, to
[`miscellaneous/older_code/xenium_collaborator_superseded_20261209/`](../miscellaneous/older_code/xenium_collaborator_superseded_20261209/README.md);
the [script relocation ledger](provenance/script_relocations_20261203.csv) records them.

On 31 December 2026 the entry scripts of Workflow 12 and its phases 05b and 05c, with two of
their tests, moved unchanged to
[`miscellaneous/older_code/retired_20261231/`](../miscellaneous/older_code/retired_20261231/README.md).
Their [relocation ledger](provenance/script_relocations_20261231.csv) records the bytes. The
saved comparison under `miscellaneous/comparisons/wdsd_network_comparison/` is unchanged.

## Archive map

| Original location | New location | Dependency/status |
| --- | --- | --- |
| `results/zonation/` | `miscellaneous/older_results/zonation_two_marker/` | Original FCG model/networks; frozen old/new and 12/13 references |
| `results/cf453_{standalone,diet_impact,diet_rewiring}_figure6/` | Same basenames under `miscellaneous/older_results/` | Superseded Figure6 versions; old/new comparison only |
| `results/wdsd_network_comparison/` | Same basename under `miscellaneous/comparisons/` | Original-compartment cross-cohort comparison, not current Figure6 |
| Old `data/RNA/*zonation*` and WDSD zonation RDS | `miscellaneous/older_inputs/two_marker_zonation/RNA/` | Historical inputs kept separate from new defaults |
| `data/RNA/legacy/` | `miscellaneous/older_inputs/legacy_rna/` | Includes culture counts still used by optional KO expression audit |
| `results/mofa/RNA/old_*/` | `miscellaneous/older_results/mofa/` | Earlier trained-model generations; current unversioned model set stays in place |
| `results/multi-omic/legacy/` | `miscellaneous/older_results/multi_omic/` | Earlier structural analysis |
| Old zonation-specific validation exports | `miscellaneous/older_results/validation_zonation_two_marker/` | Current zonal validation lives in approved release `fcg07/`; experimental KD tables stay active |
| Four historical causal runs | `miscellaneous/older_results/causal_modelling/` | Some contain mandatory frozen inputs/reference states; see causal map |
| `scripts/legacy/`, `scripts/old/`, `unused/` | `miscellaneous/older_code/` | Original source retained for interpretation, not current entry points |
| `refactoring_docs/` | `miscellaneous/refactoring/` | Historical notes/debug code/logs |
| Ad hoc `quick_*.R`, output/tmp exports | `miscellaneous/quick_tests/` and [December retirement archive](../miscellaneous/older_code/retired_20261203/README.md) | Historical scratch analyses and generated outputs |
| Workflow/package/test logs | `miscellaneous/logs/`, `quick_tests/logs/` | Execution history, not numerical source |
| Machine settings/history | `miscellaneous/local/` | Local only; excluded from Git |
| Earlier README/PIPELINE/agent instructions | `miscellaneous/documentation/pre_cleanup_20261116/` | Documentation snapshots before promotion |

Exact file paths override this compact summary. Use the machine-readable ledgers below.

## Dependency and checksum ledgers

- [Cleanup verification summary](provenance/repository_cleanup_20261116_qa.json): preservation, fresh branch equivalence and public-tree setup checks.
- [Repository migration](provenance/repository_migration_20261116.csv): every moved/snapshotted file, old/new repository-relative path, SHA256, size and role.
- [Causal migration](provenance/causal_cleanup_20261116.csv): historical causal artifacts and the original exploratory PKN probe.
- [Public current inputs](provenance/current_input_manifest.csv): distributed CSV/JSON payloads, SHA256 and size. [The original local-object ledger](provenance/current_input_manifest_20261116.csv) retains the previous byte-identical source-copy identities. See [the CSV contract](PSEUDOBULK_CSV_INPUTS.md).
- [Approved release inventory](provenance/current_release_artifacts.csv): approved result files protected against accidental modification during cleanup.
- [Git-history recovery map](provenance/archive_recovery.csv): exact Git object references where pre-cleanup tracked bytes match; otherwise an explicit local-archive requirement.
- [Causal dependency map](CAUSAL_ANALYSIS_MAP.md): active workflows versus frozen pilot/selection evidence and optional sensitivities.
- [Analysis catalog](analysis_catalog.csv): current/optional/historical workflow roles and output roots.
- [Complete workflow reference](WORKFLOW_REFERENCE.md) and [dependency inventory](workflow_dependencies.csv): exact inputs, producers, execution modes and availability, maintained through [the JSON contract](workflow_dependencies.json).
- [Documentation audit](provenance/workflow_documentation_audit_20261118.json): source review, preserved documentation snapshots, guard-only code changes and verification.

Run `python3 scripts/maintenance/verify_repository_organization.py` to verify the moves, stable inputs, historical reference resolution and approved release. Run `python3 scripts/maintenance/audit_github_readiness.py --strict` for the prospective Git tree. These checks do not stage or commit files.

## Resolving original paths

Frozen manifests keep the paths and hashes recorded at production time. They are evidence, not an editable directory index. The registry's `relocations` maps old prefixes to current archive paths. R uses `analysis_resolve_recorded_path()` from `scripts/config/analysis_release.R`; Python uses `resolve_recorded_path()` from `scripts/maintenance/repository_paths.py`.

A relocated file must still match its original SHA256. The resolver does not reinterpret the original two-marker reference as an expanded-marker result. Machine-specific historical records are retained; new default input paths are repository-relative.

## GitHub and restoration

Archive payloads remain in the local checkout; selected code, documentation and manifests are included in Git. Large generated payloads, cached models, contact sheets, repeated bundles, local settings and private manuscript source are excluded. The archive is not discarded just because `.gitignore` hides a payload.

To restore an excluded file in another checkout, locate it by its `old_path`/`new_path` in the migration ledger, copy the original bytes from the retained archive or a separately distributed artifact, then verify the SHA256 before running a historical branch. No public download URL is invented: an external data deposit has not been configured by this cleanup. Current default scientific runs use the manifest-selected expanded-marker CSV exports; manuscript auditing and older comparative branches may need additional archived/private inputs.

The optional MOON full-fit environment still enforces its original decoupleR version pin. Saved-artifact relocation/extraction checks passed; the local installed version does not meet that separate full-fit contract. See the causal map for exact versions and checks. The gate was not weakened and no package upgrade was made.
