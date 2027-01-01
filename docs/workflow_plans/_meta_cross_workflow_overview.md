# Cross-workflow dependency overview

Audited against execution code on **18 November 2026**. The current release is `expanded_markers_20261116`; its executable selection is [the release registry](../../scripts/config/analysis_release.json). This overview replaces the layered historical overview, byte-preserved in [the pre-audit snapshot](../../miscellaneous/documentation/dependency_audit_20261118/README.md).

## Which documentation to use

- [PIPELINE.md](../../PIPELINE.md): scientific graph, orchestration graph, fresh-checkout starting points and commands.
- [Complete workflow reference](../WORKFLOW_REFERENCE.md): all numbered entries, compatibility phases,5A layouts and optional PKN/MOON branches; exact inputs, producers, modes, outputs and validation scope.
- [Dependency CSV](../workflow_dependencies.csv): filter by consumer, producer or availability. [Workflow catalog](../analysis_catalog.csv): one row per workflow branch.
- [JSON contract](../workflow_dependencies.json): editable source for both generated indices and the complete reference. Keep it aligned with source and these per-workflow plans.
- The [manuscript index](../../results/current_panels.md) links each revised section, panel and table to the workflow contract, saved files and external handoffs.
- [Archive/provenance](../REPOSITORY_ORGANIZATION.md) and [causal map](../CAUSAL_ANALYSIS_MAP.md): frozen dependencies, restoration and optional extension details.

## Main handoffs

| Consumer | Data/artifact producers | Important boundary |
| --- | --- | --- |
| [Cohort preprocessing 00b–00f](00b_fcg_zonation_preprocessing.md) | Raw sci-RNA-seq alignments, public human matrices and cohort workbooks on the HPC share | HPC references, not run by the public pipeline. Each produces only some of the December handoff files; its plan lists which. |
| 01 preparation | Externally supplied original cell-type Seurat objects | 00 is a legacy HPC reference; an explicit import/name handoff is needed. Full01 requires excluded local originals. |
| 02 RNA;03 lipid;04 integration | Supplied01 cell-type CSV/metadata plus branch-specific lipids/resources | Public downstream runs can use shipped CSVs.02 DE is not an input to04's fit or current05. |
| 06 lipid structural | 03 lipid DE / curated lipid annotations | Produces `lipids_with_structure.csv`, needed by07 global and current zonal validation. |
| 07 global validation | 04 global networks,06 structure, independent KD measurements | Independent KD fit artifacts are preserved and reused by current zonal07; these are not rerun by17. |
| 07 Figures S9C and S9E replay | Saved 07 knockdown t-table and 04 global network | Produces matched-only scores and panels from the 210 unique lipids per gene. The full global validation also uses this plotting branch. |
| 05 FCG zonation | Current FCG zone transport, 03 lipid DE/class scores, original FCG lipids, TF/pathway resources | Produces the FCG models, networks and panels. |
| 07 zonal validation | Workflow 05 checkpoint and adjacent networks, saved KD table/fit and 06 structure | Uses the FCG result in the same root or the checkpoint passed with `--parent=`. |
| 05 paired GDX | Current GDX zone transport | `--cohort=gdx` selects the paired supporting analysis. |
| 14 standalone diet | Current diet zone transport, diet whole-hepatocyte transport, diet whole-liver lipids | Whole-hepatocyte intake is mandatory even in models-only mode. No original-cohort statistical dependency. |
| 15 direct diet tests | 14 `models.rds` and adjacent provenance | Manual runs must explicitly select a new parent. |
| 16 current diet presentation | 14 model cache/provenance and15 `diet_analysis.rds` | Neither parent is inferred from the latest output directory. Layouts use16 `rewiring_analysis.rds`. |
| Revised manuscript panels from saved results | 01–07, retained 10 assay output, 11 and 15 | Renders 45 labels in the manuscript section layout. The manifest traces what each panel opened. |
| [FCG gonad × chromosome](18_fcg_gonad_chromosome.md) | Workflow 01 split RNA transport and matched input conventions from 02/03 | Workflow 18 fits both assays and links Figures S1G and S4A to Table S4. |
| [Factor 1 manuscript routes and cutoff/depth replay](moon_factor1_manuscript_panels.md) | Expanded TF-to-lipid fits from the Workflow 04 factor, Workflow 03 lipid t-statistics and the KO source audit | Re-extracts the frozen scores for Figures S12A and S12C and Table S17. |
| [Nucleus, follow-up cohort, assay and published lipid panels](19_manuscript_cohort_panels.md) | Scored FCG nuclei, FCG all-nucleus exports, eight-arm GDX, P14 and human count handoffs, CF453 QC, local assays and published Soares, Surma and Beyene data | Workflow 19 records the inputs, panel values and tables from each mode. The published comparisons use the Workflow 03 roster and fit reference for S2A, 1J–L, S2B–D and Tables S3a–b. |
| Revised manuscript Figure 6E and S20C | 15 lipid contrasts, 16 anchor/class/network source tables and complete `tables/edges.csv`, 03 class order | Plot-only report. Supply the matching complete ledger explicitly. 03 contributes presentation order to S20F. |
| [Consolidated manuscript replay index](../../PIPELINE.md#consolidated-manuscript-replay-index) | Revised Figure 6E and S20C, saved panels, 18, Factor 1 panel replay and Workflow 19 cohort, assay and published lipid directories | Reads completed runs. It uses the manuscript section and producer map and records checksums for the linked outputs. |
| November A4 diet alternatives | 15 `tables/lipid_results.csv` and 16 `source_data/Fig6C_network_gain_loss.csv` | 17 passes the two saved tables from its own run. The report can also render from the shipped tables. |
| [Whole-section RNA FISH zonation](23_gdx_rna_fish_zonation.md) | Raw csb177 RNA FISH slides (external) and `data/RNA_FISH/gdx_csb177/` | Independent imaging of the GDX cohort mice; no data join to other workflows. `--from-segmentation` re-renders Figure S13H from the published maps. |
| 08 variance | Raw lipid measurements and metadata | Standalone; not03's matched-RNA lipid subset. |
| 11 Cyp2c38 in vivo | Original whole-hepatocyte inputs,02 checked groups,04 fixed network, independent KO lipids | No zonation dependency.07b/07c are compatibility phase wrappers. |
| 12 historical comparisons | Explicit historical two-marker inputs and networks |05b/05c are compatibility wrappers. Preserve both sides of the historical definition. Workflow 13 was dropped with CF459 on 22 December 2026. |
| 09 human;10 Xenium | External human/signature resources; public Xenium data (S-BIAD3448) |09's signature is not emitted by current02.10 is independent of the other workflows and is not supplied by02's panel-restricted volcano; its workbooks feed Figures 2B and 4D through the saved-panel renderer. |
| Optional PKN/MOON | Frozen factor inputs, priors, fitted/extracted states and branch-specific references | Follow the causal map; some archived pilots remain live frozen dependencies. |

The current FCG/GDX and diet branches run individually. Optional Workflow 17
coordinates the same entries and runs the anchor layouts and November A4 diet
exports. The diet cohort is analysed independently because of age differences.
RNA zones are paired within mouse and whole-liver lipids are measured once per mouse.

## Reproducibility limits and checks

Shipped tables and plots can be inspected without ignored caches. A shipped derived prerequisite can be consumed without rerunning its producer. Saved-result rendering and downstream chaining may require ignored `.rds` caches/provenance; regenerate into a fresh destination or restore the exact artifacts. A successful narrow validation command does not establish that every later plotting or private-audit input exists.

Workflows01–04/06/08 execute on source and use fixed output roots. The [parallel manuscript replay](../MANUSCRIPT_RESULTS_REPLAY.md) routes those paths within a separate workspace. It selects Workflow04's model-reuse-only mode and verifies all eleven retained HDF5 files. It routes the new Workflow02 PCA and Workflow04 network to Workflow11, the new Workflow03 lipid DE to Workflow06, the new Workflow04 network and Workflow06 annotations to global Workflow07, and the new lipid and KD artifacts to Workflow17. Workflow11 validation fits the observed model in memory, whereas Workflow17 validation checks inputs. Explicit report refresh modes can write to existing trees.

Historical source-snapshot QA compares recorded code/plan hashes with the current working tree and may flag intentional documentation drift. Preserve those hashes. Repository organization checks separately verify approved scientific bytes. The [audit record](../provenance/workflow_documentation_audit_20261118.json) records this distinction, documentation coverage and approved-output guard tests.

Figure S14G, Figures S13B and S14A, and Table S22 require nucleus-level results and confirmation of the executed retained-marker lists from James.

After changing a workflow, update its plan and JSON contract and run `python3 scripts/maintenance/build_workflow_documentation.py`, then `--check`, organization verification and strict GitHub readiness. The generator checks declared contracts and coverage; it does not infer every possible read from code or execute scientific analyses.
