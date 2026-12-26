# Render the saved-result layouts from James's December manuscript scripts.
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

saved_panel_groups <- list(lipids = c("1B", "1C", "1D", "1E", "1F", "1G", "1H", paste0("S1", LETTERS[1:9]),
  "S2D", "S12A", "S12B", "S25B"), expression = c("2B", "2C", "2D", "2F", "5D", "S4G", "S5B", "S6D", "S6B", "S6E"),
  networks = c("4A", "4B", "4C", "4G", "4K", "4L", "6F", "S14E", "S15A"),
  zonation = c("5C", "6A", "6B", "6C", "6D", "S19C", "S20B", "S24A"))

saved_panel_usage <- function() {
  paste0("Rscript scripts/reports/render_saved_manuscript_panels.R --output=FRESH_DIR",
    " [--panels=1B,2F,...] [--input-root=RESULT_TREE] [--lipid-matrix=FCG_MATRIX_CSV]\n",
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
  figure_entries <- stats::setNames(rep(index$entries, lengths(lapply(index$entries, `[[`, "refs"))),
    unlist(lapply(index$entries, `[[`, "refs"), use.names = FALSE))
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
    entry <- figure_entries[[paste0("Fig", panel)]]
    section <- sections[[entry$sections[[1L]]]]
    message("Rendering Figure ", panel)
    render <- get(paste0("msp_", group), mode = "function")
    result <- render(panel, io, paths)
    dir.create(file.path(staging, section, "panels"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(staging, section, "source_data"), recursive = TRUE, showWarnings = FALSE)
    stem <- file.path(section, "panels", paste0("Figure", panel))
    files <- file.path(section, "panels", basename(manuscript_panel_graphics(result$plot,
      file.path(staging, stem), result$width, result$height, result$bg)))
    manifest[[panel]] <- data.frame(panel = panel, section = entry$sections[[1L]], title = entry$title,
      upstream_workflows = paste(unlist(entry$workflows), collapse = ", "), format = toupper(tools::file_ext(files)),
      file = files, width_mm = result$width, height_mm = result$height)
    tables <- file.path(section, "source_data", paste0("Figure", panel, "_", names(result$data), ".csv"))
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
    sprintf("- Figure %s · %s. [PDF](%s)", pdf$panel, pdf$title, pdf$file), "",
    "[Panel manifest](panel_manifest.csv) · [Plotted source tables](panel_sources.csv) · [Upstream files by panel](panel_inputs.csv) · [Input SHA256 hashes](input_sha256.csv)"),
    file.path(staging, "README.md"), useBytes = TRUE)
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh destination ", output)
  message("Rendered ", length(requested), " saved-result panels to ", output)
  invisible(manifest)
}

if (sys.nframe() == 0L) render_saved_manuscript_panels()
