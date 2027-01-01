# Render the saved-result layouts from the December manuscript scripts.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
suppressPackageStartupMessages(source("scripts/core/data_loading.R"))
source("scripts/core/lipid_classes.R")
source("scripts/core/cf453_manuscript_panels.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/saved_panels_common.R")
source("scripts/reports/saved_panels_lipids.R")
source("scripts/reports/saved_panels_expression.R")
source("scripts/reports/saved_panels_networks.R")
source("scripts/reports/saved_panels_zonation.R")

# S2B-S2E stood here until 27 December 2026, when Figure S2 gave that area to the sub-class
# drill-downs; they are drawn by scripts/reports/cohort_panels_subclass.R under Workflow 19.
saved_panel_groups <- list(lipids = c("1B", "1C", "1D", "1E", "1F", "1G", "1H", "S1A", "S1B", "S1C", "S1D", "S1E",
  "S8A", "S8B", "S19C", "lipid_classes_below_enrichment_threshold"),
  expression = c("old_2B", "old_2C", "old_2D", "2B", "2D", "S3I", "S4E", "cell_type_pseudobulk_pca",
    "xx_testes_vs_ovaries_hepatocyte_genes", "xenium_panel_gene_selection", "xenium_sex_against_zonation"),
  networks = c("3A", "3B", "3C", "3F", "3G", "3G_male", "5F", "S9C", "S9A"),
  zonation = c("old_4B", "5A", "5B", "5C", "5D", "S14C", "S14F", "S17B"))

# Panels that are in no figure have no entry in the manuscript index.
saved_unplaced_panels <- list(
  lipid_classes_below_enrichment_threshold = list(sections = list("01"), workflows = list("03"),
    title = "Lipid classes below the Figure 1D display threshold"),
  cell_type_pseudobulk_pca = list(sections = list("02"), workflows = list("01"),
    title = "Pseudobulk PCA across liver cell types"),
  xx_testes_vs_ovaries_hepatocyte_genes = list(sections = list("02"), workflows = list("02"),
    title = "XX-testes versus XX-ovaries in hepatocytes"),
  xenium_panel_gene_selection = list(sections = list("02"), workflows = list("02"),
    title = "FCG hepatocyte expression of Xenium panel genes"),
  # The data and the first layout of Figure 4A, which scripts/reports/figure_4_panels.R draws from the same function.
  xenium_sex_against_zonation = list(sections = list("04"), workflows = list("10"),
    title = "Xenium sex bias against zonation bias, first layout"))

saved_panel_usage <- function() {
  paste0("Rscript scripts/reports/render_saved_manuscript_panels.R --output=FRESH_DIR",
    " [--panels=1B,2B,...] [--input-root=RESULT_TREE] [--lipid-matrix=FCG_MATRIX_CSV]\n",
    "Available panels: ", paste(unlist(saved_panel_groups, use.names = FALSE), collapse = ", "))
}

msp_relative_paths <- function(paths) {
  prefix <- paste0(normalizePath(".", winslash = "/", mustWork = TRUE), "/")
  ifelse(startsWith(paths, prefix), substring(paths, nchar(prefix) + 1L), paths)
}

msp_write_csv <- function(data, path) {
  utils::write.csv(data, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

render_saved_manuscript_panels <- function(args = commandArgs(TRUE)) {
  if (identical(args, "--help")) {
    cat(saved_panel_usage(), "\n")
    return(invisible(NULL))
  }
  keys <- sub("=.*$", "", sub("^--", "", args))
  if (any(!grepl("^--(output|panels|input-root|lipid-matrix)=.+$", args)) || anyDuplicated(keys) || !"output" %in% keys) {
    stop(saved_panel_usage(), call. = FALSE)
  }
  options <- as.list(stats::setNames(sub("^[^=]*=", "", args), keys))
  output <- analysis_assert_not_approved_output(options$output)
  if (file.exists(output)) stop("Choose a fresh output directory.", call. = FALSE)
  all_panels <- unlist(saved_panel_groups, use.names = FALSE)
  requested <- if (is.null(options$panels)) all_panels else trimws(strsplit(options$panels, ",", fixed = TRUE)[[1L]])
  if (!length(requested) || anyDuplicated(requested) || any(!requested %in% all_panels)) stop(saved_panel_usage(), call. = FALSE)
  root <- if (is.null(options[["input-root"]])) analysis_current() else path.expand(options[["input-root"]])
  if (!dir.exists(root)) stop("Missing manuscript-shaped result input tree: ", root, call. = FALSE)

  index <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
  sections <- stats::setNames(vapply(index$sections, `[[`, character(1L), "folder"),
    vapply(index$sections, `[[`, character(1L), "id"))
  figure_entries <- manuscript_panel_entries(index)
  io <- msp_readers()
  paths <- msp_file_paths(root, sections)
  # FCG samples x lipids matrix behind the 1B/S1A PCA (21 Dec 2026: the deduplicated matrix is
  # data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv)
  if (!is.null(options[["lipid-matrix"]])) paths$fcg_matrix <- options[["lipid-matrix"]]

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile("saved_manuscript_panels_", tmpdir = dirname(output))
  if (!dir.create(staging)) stop("Could not create staging directory beside ", output, call. = FALSE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  manifest <- sources <- inputs <- list()

  for (panel in requested) {
    group <- names(saved_panel_groups)[vapply(saved_panel_groups, function(x) panel %in% x, logical(1L))]
    entry <- saved_unplaced_panels[[panel]]
    if (is.null(entry)) entry <- figure_entries[[manuscript_panel_reference(panel)]]
    section <- sections[[entry$sections[[1L]]]]
    message("Rendering ", manuscript_panel_stem(panel))
    render <- get(paste0("msp_", group), mode = "function")
    result <- render(panel, io, paths)
    dir.create(file.path(staging, section, "panels"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(staging, section, "source_data"), recursive = TRUE, showWarnings = FALSE)
    stem <- file.path(section, "panels", manuscript_panel_stem(panel))
    files <- file.path(section, "panels", basename(manuscript_panel_graphics(result$plot,
      file.path(staging, stem), result$width, result$height, result$bg)))
    manifest[[panel]] <- data.frame(panel = panel, section = entry$sections[[1L]], title = entry$title,
      upstream_workflows = paste(unlist(entry$workflows), collapse = ", "), format = toupper(tools::file_ext(files)),
      file = files, width_mm = result$width, height_mm = result$height)
    tables <- file.path(section, "source_data", paste0(manuscript_panel_stem(panel), "_", names(result$data), ".csv"))
    for (i in seq_along(tables)) msp_write_csv(result$data[[i]], file.path(staging, tables[[i]]))
    sources[[panel]] <- data.frame(panel = panel, role = names(result$data), path = tables)
    inputs[[panel]] <- data.frame(panel = panel, path = msp_relative_paths(io$panel_paths()))
  }
  manifest <- do.call(rbind, manifest)
  hashes <- io$hashes()
  msp_write_csv(manifest, file.path(staging, "panel_manifest.csv"))
  msp_write_csv(do.call(rbind, sources), file.path(staging, "panel_sources.csv"))
  msp_write_csv(do.call(rbind, inputs), file.path(staging, "panel_inputs.csv"))
  msp_write_csv(data.frame(path = msp_relative_paths(names(hashes)), bytes = file.info(names(hashes))$size,
    sha256 = unname(hashes)), file.path(staging, "input_sha256.csv"))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "sessionInfo.txt"))
  pdf <- subset(manifest, format == "PDF")
  writeLines(c("# Revised manuscript panels from saved results", "",
    sprintf("- %s · %s. [PDF](%s)", sub("^Figure", "Figure ", manuscript_panel_stem(pdf$panel)), pdf$title, pdf$file), "",
    "[Panel manifest](panel_manifest.csv) · [Plotted source tables](panel_sources.csv) · [Upstream files by panel](panel_inputs.csv) · [Input SHA256 hashes](input_sha256.csv)"),
    file.path(staging, "README.md"), useBytes = TRUE)
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh destination ", output)
  message("Rendered ", length(requested), " saved-result panels to ", output)
  invisible(manifest)
}

if (sys.nframe() == 0L) render_saved_manuscript_panels()
