# Render revised manuscript Figure 7F and 7H from the saved Workflow 15 and 16 tables.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/core/cf453_manuscript_panels.R")
source("scripts/core/cf453_revised_figure6.R")
source("scripts/core/cf453_revised_figure6_plots.R")
source("scripts/reports/manuscript_panel_io.R")

cf6_revised_usage <- paste(
  "Rscript scripts/reports/cf453_revised_figure6.R --output=FRESH_DIR [--full-edges=WF16/tables/edges.csv]",
  "Without --full-edges the 6K network reference is skipped; 6F and 6H need only the shipped tables.",
  "Optional overrides for saved CSVs: --lipids=PATH --anchors=PATH --classes=PATH --network=PATH --class-order=PATH",
  sep = "\n"
)

cf6_revised_input_paths <- function() {
  c(lipids = analysis_current("cf453_direct_diet/tables/lipid_results.csv"),
    anchors = analysis_current("cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv"),
    classes = analysis_current("cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv"),
    network = analysis_current("cf453_rewiring/source_data/Fig6C_network_gain_loss.csv"),
    `class-order` = analysis_current("01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv"),
    `full-edges` = NA_character_)
}

cf6_revised_export <- function(panel, plot, data, inputs, width, height, directory) {
  source_file <- file.path("source_data", paste0(panel, "_source.csv"))
  utils::write.csv(data, file.path(directory, source_file), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  stem <- file.path("panels", panel)
  files <- basename(manuscript_panel_graphics(plot, file.path(directory, stem), width, height))
  data.frame(panel = panel, file = file.path("panels", files), format = toupper(tools::file_ext(files)), width_mm = width,
    height_mm = height, source_table = source_file, input_roles = paste(inputs, collapse = "; "))
}

cf6_revised_run <- function(args = commandArgs(TRUE)) {
  if (identical(args, "--help")) {
    cat(cf6_revised_usage, "\n")
    return(invisible(NULL))
  }
  paths <- cf6_revised_input_paths()
  keys <- sub("=.*$", "", sub("^--", "", args))
  if (any(!startsWith(args, "--") | !grepl("=.+$", args)) || anyDuplicated(keys) ||
      any(!keys %in% c(names(paths), "output")) || !"output" %in% keys) {
    stop(cf6_revised_usage, call. = FALSE)
  }
  values <- stats::setNames(sub("^[^=]*=", "", args), keys)
  output <- analysis_assert_not_approved_output(values[["output"]])
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  values <- values[names(values) != "output"]
  paths[names(values)] <- path.expand(values)
  paths <- paths[!is.na(paths)]
  with_network <- "full-edges" %in% names(paths)
  missing <- !file.exists(paths) | dir.exists(paths)
  if (any(missing)) {
    stop("Missing input CSV: ", paste(paste(names(paths)[missing], paths[missing], sep = "="), collapse = ", "),
      call. = FALSE)
  }
  paths <- normalizePath(paths, winslash = "/", mustWork = TRUE) |> stats::setNames(names(paths))
  input_sha256 <- unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256"))
  input_bytes <- file.info(paths)$size
  saved <- lapply(paths, utils::read.csv, na.strings = c("", "NA"))
  b <- cf6_revised_lipids(saved$lipids)
  c <- cf6_revised_anchors(saved$anchors)
  programmes <- unique(c[c("context", "gene")])
  d <- cf6_revised_classes(saved$classes, saved[["class-order"]], b, programmes)
  e <- if (with_network) cf6_revised_network(saved$network, saved[["full-edges"]], b, programmes)
  if (!identical(input_sha256, unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")))) {
    stop("A source CSV changed while being read. Retry with a stable set of workflow results.", call. = FALSE)
  }

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staged <- tempfile("cf453_revised_figure6_", tmpdir = dirname(output))
  if (!dir.create(staged)) stop("Could not create the staging directory beside ", output, call. = FALSE)
  on.exit(unlink(staged, recursive = TRUE), add = TRUE)
  dir.create(file.path(staged, "panels"))
  dir.create(file.path(staged, "source_data"))

  manifest <- rbind(
    cf6_revised_export("Figure7F", cf6_revised_plot_b(b), b, "lipids", 42, 46, staged),
    # 126 x 56 mm (357 x 158 pt) since 27 December 2026, up from 120 mm (James: "7G slightly narrower, 7H
    # wider"). Figure 7G gave up 20 pt of its right edge; 17 of them are added to this panel's left edge and
    # the other 3 widen the gutter between the two from 10.659 to 13.659 pt, the figure's own 13.756 pt to
    # within a tenth of a point. The right edge the figure's panels share does not move, and the panel is
    # redrawn at the wider page rather than scaled to it.
    cf6_revised_export("Figure7H", cf6_revised_plot_c(c), c, "anchors", 126, 56, staged),
    cf6_revised_export("Heatmap6J_two_blocks", cf6_revised_reference_6j(d), d, c("classes", "class-order"), 118, 70, staged),
    if (with_network) cf6_revised_export("Network6K_reference", cf6_revised_plot_e(e$source), e$source,
      c("network", "full-edges"), 121, 94, staged)
  )
  utils::write.csv(manifest, file.path(staged, "panel_manifest.csv"), row.names = FALSE)
  root <- paste0(normalizePath(".", winslash = "/", mustWork = TRUE), "/")
  opened_paths <- ifelse(startsWith(paths, root), substring(paths, nchar(root) + 1L), paths)
  utils::write.csv(data.frame(role = names(paths), path = opened_paths, bytes = input_bytes, sha256 = input_sha256),
    file.path(staged, "input_sha256.csv"), row.names = FALSE)
  counts <- c(lipid_interaction_tests = nrow(b), female_larger_diet_effect = sum(b$larger_diet_effect == "female"),
    male_larger_diet_effect = sum(b$larger_diet_effect == "male"), anchor_selections = nrow(c),
    anchor_genes = length(unique(c$gene)), direct_threeway_genes_q_le_0_05 = length(unique(c$gene[c$labelled])),
    displayed_lipid_classes = length(unique(d$display_order[!is.na(d$display_order)])),
    class_context_estimates = nrow(d), class_intervals_defined = sum(!is.na(d$bootstrap_includes_zero)),
    class_intervals_including_zero = sum(d$bootstrap_includes_zero, na.rm = TRUE),
    if (with_network) c(selected_gene_lipid_pairs = sum(e$source$row_type == "selected_edge"),
      full_gene_lipid_pairs = e$pairs, conditional_correlation_tests = e$tests,
      conditional_correlations_q_le_0_05 = e$discoveries))
  utils::write.csv(data.frame(metric = names(counts), count = unname(counts)),
    file.path(staged, "panel_checks.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staged, "sessionInfo.txt"))
  writeLines(c(
    "# Revised manuscript Figure 7F and 7H", "",
    "- [6F · Diet × sex interaction in whole-liver lipids](panels/Figure7F.pdf). Positive values are a more positive WD-minus-SD log₂ change in males. The y axis is written as \"Lipid significance\" but is −log₁₀ of the BH-adjusted q of the diet × sex interaction, not an abundance or an effect size; the dashed line marks BH q = 0.05 across the Workflow 15 lipid interaction family. The legend has to state the statistic, because the axis title no longer does.",
    "- [6H · Bidirectional tracking of sex-polarised zonation](panels/Figure7H.pdf). Each column is one of the 35 tracked genes. Open circles are SD and filled circles are WD. All 35 genes are named and all are drawn at full colour; the ten named in bold carry a black star in the gap between the two panels and have a direct diet × sex × zone BH q ≤ 0.05. Selection can induce regression towards zero.",
    "- [Two-block layout of 6J · Lipid-class association shifts](panels/Heatmap6J_two_blocks.pdf), for reference; cf453_gene_lipid_stability.R draws Figure 7K. Labels show signed WD-minus-SD changes in percentage points. Shading shows the magnitude, capped at 25. The source retains all class estimates and bootstrap intervals. The display follows the Figure 1 class order and shows classes with at least five species; FAHFA species are counted as FA (scripts/core/lipid_classes.R).",
    "- [Network reference for 6K · Selected gene–lipid networks](panels/Network6K_reference.pdf). cf453_gene_lipid_stability.R draws the manuscript Figure 7L; this network shows the same selected pairs. The boxes give the same pairs’ Pearson correlations on SD and WD. Black edges mark higher |r| on WD and grey edges mark lower |r|. The pooled BH family tests within-diet correlations. Changes in 6J and 6K are exploratory.",
    "", "Red indicates female and blue indicates male. PC is darker and PP is lighter. RNA is zone-specific and lipids are measured in whole liver.",
    "", "The [panel manifest](panel_manifest.csv) lists PDF exports, placement dimensions and plotted CSVs. The [input hashes](input_sha256.csv) identify the saved inputs. The [panel checks](panel_checks.csv) contain the counts computed from those inputs."
  ), file.path(staged, "README.md"), useBytes = TRUE)

  if (file.exists(output) || !file.rename(staged, output)) {
    stop("Could not move the completed render to a fresh directory: ", output, call. = FALSE)
  }
  message("Rendered revised Figure 7F and 7H to ", output)
  invisible(manifest)
}

if (sys.nframe() == 0L) cf6_revised_run()
