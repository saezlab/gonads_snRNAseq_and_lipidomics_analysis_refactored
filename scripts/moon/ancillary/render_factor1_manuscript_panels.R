#!/usr/bin/env Rscript
# Re-extract networks from the frozen fits and render the revised manuscript.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/moon/moon_safe_helpers.R")
source("scripts/moon/lib/workflow.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/moon/lib/manuscript_panel_data.R")
source("scripts/moon/lib/manuscript_panel_plots.R")

render_factor1_manuscript_panels <- function(args = commandArgs(TRUE)) {
  usage <- paste("Rscript scripts/moon/ancillary/render_factor1_manuscript_panels.R",
    "--output=FRESH_DIR | --validate-only")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  if (!requireNamespace("cosmosR", quietly = TRUE)) {
    stop("Install the saved extraction's cosmosR version. See docs/workflow_plans/moon_factor1_manuscript_panels.md.",
      call. = FALSE)
  }
  section <- "03_gonadal_sex_biased_regulatory_circuitry"
  lipid_path <- "01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv"
  # CSB336 readouts annotate enzyme-to-lipid edges the fit scores; they never add an edge.
  kd_path <- file.path("03_gonadal_sex_biased_regulatory_circuitry", "in_vitro_validation",
    "tf_knockdown_csb336", "csb336_prespecified_readouts.csv")
  depths <- c(4L, 6L)
  depth_paths <- stats::setNames(lapply(depths, moon_ms_paths), depths)
  source_audit <- "docs/cosmos_factor1_ko_validation_targets.md"
  provenance <- analysis_provenance(c(unlist(depth_paths),
    file.path(analysis_release()$paths$current_root, c(lipid_path, kd_path)), source_audit))
  # The signed route and the reviewed display set are assertions for the published fit and
  # reported quantities for any other, so that a fit made from different measurements cannot be
  # required to reach the published conclusion before it is allowed to report one. The panel is
  # built from the deduplicated refit, so for the panel they are reported.
  assert_route <- identical(moon_ms_fit_root(), moon_ms_published_fit_root)
  replays <- stats::setNames(lapply(depths, function(d) moon_ms_replay_depth(d,
    depth_paths[[as.character(d)]], assert_signed_route = assert_route)), depths)
  grid <- moon_ms_grid(replays)
  knockdown <- utils::read.csv(analysis_current(kd_path, mustWork = TRUE), check.names = FALSE)
  network <- moon_ms_display_edges(replays, assert_display_set = assert_route,
    knockdown = knockdown)
  lipids <- utils::read.csv(analysis_current(lipid_path, mustWork = TRUE), check.names = FALSE)
  nodes <- moon_ms_display_nodes(replays, network, lipids, assert_display_set = assert_route)
  metrics <- grid$metrics
  print(metrics[metrics$selected, c("layers", "primary", "secondary", "edges", "nodes", "upstream_tfs",
    "observed_lipids", "route_retained_all_three_PA", "node_jaccard_vs_4_layer_reference")], row.names = FALSE)
  message("Verified ", nrow(metrics), " grid pairs and two selected signed networks. ",
    sum(metrics$route_retained_all_three_PA), " grid pairs retain the signed Nr2f1/Nr4a2–Rxra–Pld1–PA route to all three PA species.")
  if (validate) return(invisible(NULL))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  panel_dir <- file.path(section, "panels")
  source_dir <- file.path(section, "source_data")
  table_dir <- file.path(section, "supplementary_tables")
  for (path in c(panel_dir, source_dir, table_dir)) dir.create(file.path(staging, path), recursive = TRUE)
  manuscript_panel_graphics(moon_ms_network_plot(nodes, network$edges),
    file.path(staging, panel_dir, "FigureS15B"), 148, 148)
  manuscript_panel_graphics(moon_ms_grid_plot(metrics),
    file.path(staging, panel_dir, "FigureS16C"), 166, 83)
  tables <- stats::setNames(list(nodes, network$edges, network$raw_paths, network$source_audit, network$knockdown_designs,
    metrics, grid$membership, analysis_portable_manifest(provenance)), c(file.path(source_dir, c("FigureS15B_nodes", "FigureS15B_edges",
    "FigureS15B_fitted_paths", "FigureS15B_source_audit", "FigureS15B_knockdown_designs")),
    file.path(table_dir, c("TableS17", "TableS17_node_membership")), "input_sha256"))
  for (name in names(tables)) moon_write_csv(tables[[name]], file.path(staging, paste0(name, ".csv")))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "sessionInfo.txt"))
  writeLines(c("# Factor 1 MOON manuscript panels", "",
    sprintf("- [Figure S15B](%s/FigureS15B.pdf) with [displayed nodes](%s/FigureS15B_nodes.csv), [edges](%s/FigureS15B_edges.csv), and [internal signed paths](%s/FigureS15B_fitted_paths.csv).",
      panel_dir, source_dir, source_dir, source_dir),
    sprintf("- [Figure S16C](%s/FigureS16C.pdf) with [Table S17](%s/TableS17.csv) and [node membership by cutoff](%s/TableS17_node_membership.csv).",
      panel_dir, table_dir, table_dir),
    "- [Replay settings](run_manifest.json) and [input file hashes](input_sha256.csv).", "",
    "The expanded Factor 1 TF-to-lipid workflow supplies the frozen fits and selected networks. Workflow 03 supplies lipid colour and Workflow 04 supplies the Factor 1 inputs.",
    "The extraction uses the same signed, adjacent-level graph at each threshold within a depth. The four-layer network at 0.75/0.75 is the node Jaccard reference.",
    "A route is retained only when the actual signed edges reach all three measured PA species through their catalyst-reaction IDs. Empty networks have blank Jaccard values.",
    "S15B draws this fit's whole network: every edge it scores, with the enzyme reaction instances collapsed into the catalyst-to-lipid edges they mediate, and nothing selected by hand. The route set reviewed for the published panel no longer decides what is shown; FigureS15B_edges.csv records, per edge, whether it is in that reviewed set, and the run log lists the reviewed routes this fit does not score.",
    "Nothing outside the fit is added except one unscored literature extension, Cebpb to Pld1, marked as such. Where the source audit disputes the citation behind an edge the fit scores, the edge is drawn and marked disputed rather than withheld; FigureS15B_source_audit.csv carries the reason.",
    "The CSB336 lipid readouts and the draft S17C transcript checks annotate edges, and never add one: the knockdown targets were chosen from an earlier network, so letting an experiment place an edge would be circular. An edge is drawn as measured only where that lipid was measured in that arm, which is why one PA edge is not, and the readouts are reported including where they do not support the edge.",
    "See docs/workflow_plans/moon_factor1_manuscript_panels.md for the full workflow and manuscript links."),
    file.path(staging, "README.md"), useBytes = TRUE)
  jsonlite::write_json(list(panels = c("Figure S15B", "Figure S16C", "Table S17"), factor = 1L, rescored = FALSE,
    selected_cutoffs = list(primary = moon_ms_threshold, secondary = moon_ms_threshold), reference_layers = 4L,
    upstream = "saved Factor 1 TF activities", downstream = "saved mapped Factor 1 lipid weights",
    RNA_evidence = "saved signed Factor 1 RNA weights for coherence",
    experimental_annotation = c(source_audit, "3 December 2026 revised manuscript, Figure S17C text"),
    runs = unname(lapply(replays, `[[`, "ledger")),
    outputs = sort(c(list.files(staging, recursive = TRUE), "run_manifest.json"))),
    file.path(staging, "run_manifest.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote Figures S15B and S16C and Table S17 to ", output)
}

if (sys.nframe() == 0L) render_factor1_manuscript_panels()
