# Shared manuscript panel publication for the cohort handoffs.
cohort_csv <- function(path) {
  data <- utils::read.csv(path, check.names = FALSE, na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
  if (length(data) && identical(names(data)[1L], "")) {
    if ("row.names" %in% names(data)) stop("Duplicate row-identifier fields in ", path)
    names(data)[1L] <- "row.names"
  }
  data
}

cohort_paths <- function(input, files, alternatives = character()) {
  paths <- stats::setNames(file.path(input, unname(files)), names(files))
  paths[names(alternatives)] <- unname(alternatives)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing cohort inputs:\n  ", paste(missing, collapse = "\n  "), call. = FALSE)
  paths
}

cohort_publish <- function(result, output) {
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  outputs <- character()
  write_table <- function(path, value) {
    dir.create(dirname(file.path(staging, path)), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(value, file.path(staging, path), row.names = FALSE, na = "", fileEncoding = "UTF-8")
    outputs <<- c(outputs, path)
  }
  write_panel_sources <- function(panel, section, data) {
    for (label in names(data)) {
      write_table(file.path(section, "source_data", paste0(manuscript_panel_stem(panel), "_", label, ".csv")), data[[label]])
    }
  }
  for (panel in names(result$panels)) {
    rendered <- result$panels[[panel]]
    section <- result$panel_sections[[panel]]
    if (is.null(section)) section <- result$section
    stem <- file.path(section, "panels", manuscript_panel_stem(panel))
    dir.create(dirname(file.path(staging, stem)), recursive = TRUE, showWarnings = FALSE)
    graphics <- manuscript_panel_graphics(rendered$plot, file.path(staging, stem), rendered$width, rendered$height,
      rendered$bg)
    outputs <- c(outputs, file.path(dirname(stem), basename(graphics)))
    write_panel_sources(panel, section, rendered$data)
  }
  for (panel in names(result$partial_sources)) {
    write_panel_sources(panel, result$section, result$partial_sources[[panel]])
  }
  for (name in names(result$tables)) {
    section <- result$table_sections[[name]]
    if (is.null(section)) section <- result$section
    write_table(file.path(section, "supplementary_tables", paste0(name, ".csv")), result$tables[[name]])
    # A column whose meaning is not in its name needs a note that survives
    # regeneration, so a cohort may hand back table_notes[[name]] as markdown lines
    # and they are published beside the CSV. Same mechanism as table_sections.
    note <- result$table_notes[[name]]
    if (!is.null(note)) {
      path <- file.path(section, "supplementary_tables", paste0(name, "_README.md"))
      writeLines(note, file.path(staging, path), useBytes = TRUE)
      outputs <- c(outputs, path)
    }
  }
  if (!is.null(result$panel_inputs)) {
    write_table("panel_inputs.csv", result$panel_inputs)
    actual <- vapply(result$provenance$resolved_path, digest::digest, character(1L), file = TRUE, algo = "sha256")
    changed <- unname(actual) != result$provenance$sha256
    if (any(changed)) stop("Input changed during rendering: ", paste(result$provenance$path[changed], collapse = ", "))
  }
  write_table("input_sha256.csv", analysis_portable_manifest(result$provenance))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "sessionInfo.txt"))
  writeLines(c(paste("#", result$title), "", result$description, "",
    sprintf("- [%s](%s)", basename(outputs[!grepl("\\.(svg|png)$", outputs)]),
      outputs[!grepl("\\.(svg|png)$", outputs)])), file.path(staging, "README.md"), useBytes = TRUE)
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh destination ", output)
  what <- if (length(result$panels)) paste(names(result$panels), collapse = ", ") else "source tables"
  message("Wrote ", what, " to ", output)
  invisible(outputs)
}
