#!/usr/bin/env Rscript
# Manuscript outputs from cohort handoffs, local assays and published lipidomics.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/core/followup_pseudobulk.R")
source("scripts/core/cell_type_counts.R")   # gdx: the 22-vehicle-mouse rule-B transport

run_manuscript_cohort_panels <- function(args = commandArgs(TRUE)) {
  panel_sets <- list(fcg = c("4A", "S18B", "S18A", "S19A"), atlas = c("S4A", "S4B", "S4C", "S4D", "S4E", "S4F", "S4H", "S5A"),
    cf453 = c("6B", "6C", "6E", "S25A"),
    gdx = c("S8C", "S8D"), p14 = c("S8A", "S8B"), human = c("2I", "2J", "2K", "S9A", "S9B", "S9C", "S9D"),
    assays = c("S10F", "3E", "3F", "S14D", "3J", "5E", "S3A", "S5C", "S7A", "S16A", "S16B", "S17C", "S17A", "S14A", "S24C"),
    plasma = c("1J", "1K", "S3B", "S3C"), mouse = "S2A", xo = "S2B", binding = "S6C",
    sorted = c("S22C", "S22D", "S22E", "S22F"), assignment = "S19B", phenotype = "S14B", sirna = "S17D")
  files <- list(fcg = c("scores", "markers", "object"), atlas = c("nuclei", "genes", "markers", "expression"),
    cf453 = c("cells", "scores", "phenotype"),
    gdx = c("metadata", "rna", "lipids"), p14 = c("p14", "fcg", "gdx"),
    human = c("pseudobulk", "orthologs", "cells", "donors"),
    assays = c("april", "april-sdrf", "csb334", "csb335", "csb336", "ko-intensities", "ko-limma", "sorted-lipids", "fcg-lipids",
      "fcg", "gdx", "markers", "csb334-metadata", "csb335-metadata", "csb336-metadata", "lipid-treatment-samples"),
    plasma = c("sex-effects", "figure-data", "lipids", "fcg-reference", "class-order"), mouse = c("soares-pdf", "surma-data"),
    xo = c("xo-neg", "xo-pos"),
    binding = c("ar", "era", "gtf", "chain"),
    sorted = c("sorted-metabolites", "sorted-lipids", "sorted-rna", "facs-cpm", "metabolite-reference", "maldi-expt4", "maldi-expt2"),
    assignment = c("per-gene", "summary"), phenotype = c("organ-weights", "omics-key"),
    sirna = c("march19", "march19-metadata", "march25", "march25-metadata", "april", "april-metadata",
      "april-sdrf", "csb334", "csb334-metadata", "csb336", "csb336-metadata", "ulm", "knockdown",
      "network", "fig3fg", "march19-lipids", "march25-lipids", "table-s13",
      "network-ova_central", "network-Ovaries_portal", "network-testes_central",
      "network-testes_portal", "task04", "table-s19"))
  usage <- paste(
    "Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg|atlas|cf453|gdx|p14|human|assays|plasma|mouse|xo|binding|sorted|assignment|phenotype|sirna",
    "--input=INPUT_DIRECTORY [--panels=CSV] --output=FRESH_DIRECTORY | --validate-only",
    "Optional file overrides use --KEY=PATH. Supply --sorted-rna=PATH to render S22C in sorted mode.")
  if (identical(args, "--help")) {
    cat(usage, "\n")
    for (cohort in names(panel_sets)) cat(cohort, paste(panel_sets[[cohort]], collapse = ", "), "\n")
    return(invisible(NULL))
  }
  validate <- "--validate-only" %in% args
  stopifnot(sum(args == "--validate-only") <= 1L)
  args <- setdiff(args, "--validate-only")
  keys <- sub("=.*$", "", sub("^--", "", args))
  if (!length(args) || any(!grepl("^--[a-z0-9-]+=.+$", args)) || length(args) != length(keys) ||
    anyDuplicated(keys) || !"cohort" %in% keys || (!validate && !"output" %in% keys) ||
    (validate && "output" %in% keys)) stop(usage, call. = FALSE)
  options <- stats::setNames(sub("^[^=]*=", "", args), keys)
  cohort <- options[["cohort"]]
  if (!cohort %in% names(panel_sets)) stop("Unknown cohort: ", cohort, call. = FALSE)
  if (any(!keys %in% c("cohort", "input", "output", "panels", files[[cohort]]))) {
    stop("Unsupported option for ", cohort, ". Expected input overrides: ", paste(files[[cohort]], collapse = ", "))
  }
  if (!validate) {
    output <- analysis_assert_not_approved_output(options[["output"]])
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  panels <- if ("panels" %in% keys) trimws(strsplit(options[["panels"]], ",", fixed = TRUE)[[1L]]) else panel_sets[[cohort]]
  if (!length(panels) || anyDuplicated(panels) || any(!panels %in% panel_sets[[cohort]])) {
    stop("Available panels for ", cohort, ": ", paste(panel_sets[[cohort]], collapse = ", "), call. = FALSE)
  }
  overrides <- options[keys %in% files[[cohort]]]
  input <- if ("input" %in% keys) options[["input"]] else "."
  source(file.path("scripts/reports", paste0("cohort_panels_", cohort, ".R")), local = TRUE)
  analysis <- get(paste0(cohort, "_cohort_panels"), inherits = FALSE)
  result <- analysis(input, panels, overrides)
  stopifnot(setequal(panels, names(c(result$panels, result$partial_sources))))
  if (validate) {
    message("Verified inputs and calculations for ", paste(panels, collapse = ", "), " in memory.")
    return(invisible(result))
  }
  cohort_publish(result, output)
}

if (sys.nframe() == 0L) run_manuscript_cohort_panels()
