# Panel and report tools

Run from the repository root. The numbered entries produce the scientific
results described in [the pipeline](../../PIPELINE.md). Existing panels are
separate files for manual assembly.

| Group | Tools | Current behavior |
| --- | --- | --- |
| Optional batch and retrospective stages | `stage_zonation_marker_update.R`, `run_zonation_update_fcg.R`, `run_zonation_update_gdx.R` | Workflow 17 stages current inputs and uses the FCG and GDX report drivers for old/new comparisons |
| Standalone Figure 6C layout alternatives | `cf453_figure6a_layouts.R` | Reads a saved Workflow 16 result and writes the heatmap and paired-dot layouts under their original Figure 6A names |
| Current tables | `prepare_zonation_update_report_sources.py --tables-only` | Public source-table copies; no manuscript required |
| Current Figure6 delivery / visual review | `package_cf453_diet_rewiring.py`, `render_cf453_diet_rewiring.py`, `review_cf453_figure6a_layouts.py` | Defaults follow current release components; recorded manifest paths are resolved externally |
| Optional November manuscript audit | `zonation_update_manuscript_audit.py`, `build_zonation_update_report.py`, `package_zonation_marker_update.py`, `compare_cf453_zonation_update.R` | Explicit Workflow 17 audit mode, using the November draft and historical comparison inputs |
| November A4 diet layouts | `cf453_manuscript_panels.R` | Within-sex t-statistic scatter and correlation trajectories from the saved Workflow 15 and 16 tables |
| Earlier Figure6 presentations | `package_cf453_figure6.py`, `package_cf453_diet_impact.py` | Require an explicit full Workflow14/15 output directory; these are not the current main Figure6 |
| Optional historical comparison PDFs | `build_wdsd_wp2_pdf.py`, `build_wp2_report_pdf.py`, `build_wdsd_pooled_followup_pdf.py`, `build_wp3_report_pdf.py` | Resolve saved WF12/13 inputs through historical release keys |
| Other optional reports | `build_cyp2c38_ulm_pdf.py`, `render_cosmos_ko_validation_pdf.py` | Separate in-vivo validation and causal follow-up reports |

Use the [revised Figure 6 index](../../results/current_panels.md#section-06) for
the December panel sources.

Review CLI help before regeneration. Some older PDF builders require an explicit `--font-dir` on a different host; default scientific R execution does not use those tools. Python report rendering requires its documented libraries, whereas repository maintenance uses the standard library.

Do not run a packaging/report command on an immutable release just to validate paths: it may replace a derived ZIP/report. Use a fresh output copy or the read-only organization/path checks. Original embedded paths/hashes are retained as provenance; the registry resolver finds moved files without rewriting those records.
