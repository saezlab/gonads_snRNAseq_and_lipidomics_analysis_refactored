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
  panel_sets <- list(fcg = c("5A", "S13B", "S13A", "S14A"), atlas = c("S3A", "S3B", "S3C", "S3D", "S3E", "S3F", "S3G", "S3H"),
    cf453 = c("7B", "7C", "S18B", "S18A"),
    gdx = c("S5C", "S5D"), p14 = c("S5A", "S5B"),
    # The gene-agreement cloud left Figure 2 on 28 December 2026: it was 2J and is S6F now, the
    # mouse-human scatter that was 2K is 2J, and S6's old F and G moved down to G and H.
    human = c("2I", "2J", "human_direction_agreement", "S6E", "S6F", "S6G", "S6H"),
    assays = c("4E", "4F", "cyp2d9_knockdown_efficiency", "4J", "6E", "S1G", "S4C", "S4D", "S9B", "prespecified_knockdown_efficiency", "S10C", "S10A", "S11A", "S11E", "S17D"),
    plasma = c("1J", "S2D"), subclass = c("S2B", "S2C"), mouse = "S2A", xo = "S1C", binding = "S4B",
    sorted = c("S16D", "S16E", "S16F", "S16G", "6I", "5F", "5H_zonation", "5I_zonation"), assignment = "S14B", phenotype = "S11C", sirna = "S10B")
  files <- list(fcg = c("scores", "markers", "object"), atlas = c("nuclei", "genes", "markers", "expression"),
    cf453 = c("cells", "scores", "phenotype"),
    gdx = c("metadata", "rna", "lipids"), p14 = c("p14", "fcg", "gdx"),
    human = c("pseudobulk", "orthologs", "cells", "donors"),
    assays = c("april", "april-sdrf", "csb334", "csb335", "csb336", "ko-intensities", "ko-limma", "sorted-lipids", "fcg-lipids",
      "fcg", "gdx", "markers", "csb334-metadata", "csb335-metadata", "csb336-metadata", "lipid-treatment-samples"),
    plasma = c("sex-effects", "figure-data", "lipids", "fcg-reference", "class-order"),
    subclass = c("sex-effects", "figure-data", "lipids", "fcg-reference"), mouse = c("soares-pdf", "surma-data"),
    xo = c("xo-neg", "xo-pos"),
    binding = c("ar", "era", "gtf", "chain"),
    sorted = c("sorted-metabolites", "sorted-lipids", "sorted-rna", "facs-cpm", "metabolite-reference", "maldi-expt4", "maldi-expt2",
      "s16f-ions", "sorted-sex-bias"),
    assignment = c("per-gene", "summary"), phenotype = c("organ-weights", "omics-key"),
    sirna = c("march19", "march19-metadata", "march25", "march25-metadata", "april", "april-metadata",
      "april-sdrf", "csb334", "csb334-metadata", "csb336", "csb336-metadata", "ulm", "knockdown",
      "network", "fig3fg", "march19-lipids", "march25-lipids", "table-s13",
      "network-ova_central", "network-Ovaries_portal", "network-testes_central",
      "network-testes_portal", "task04", "table-s19"))
  usage <- paste(
    "Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg|atlas|cf453|gdx|p14|human|assays|plasma|subclass|mouse|xo|binding|sorted|assignment|phenotype|sirna",
    "--input=INPUT_DIRECTORY [--panels=CSV] --output=FRESH_DIRECTORY | --validate-only",
    "Optional file overrides use --KEY=PATH. Supply --sorted-rna=PATH to render S16D in sorted mode.")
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
