# Local assay mode for the manuscript cohort workflow.
source("scripts/reports/cohort_panels_assay_reference.R", local = TRUE)
source("scripts/reports/cohort_panels_assay_transcripts.R", local = TRUE)
source("scripts/reports/cohort_panels_assay_responses.R", local = TRUE)
source("scripts/core/lipid_intake_wf49.R", local = TRUE)
source("scripts/reports/cohort_panels_lipid_loading.R", local = TRUE)

assays_cohort_panels <- function(input, panels, overrides = character()) {
  bulk <- file.path(input, "bulk_rnaseq")
  proteome <- file.path(input, "cyp2c38ko_proteomics/JamesCleland_P4562_QuantUMS_PGlevel1_V1/data_analysis_results_V1")
  paths <- c(
    april = file.path(bulk, "merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
    csb334 = file.path(bulk, "salmon.merged.gene_counts_length_scaled_csb334.tsv"),
    csb335 = file.path(bulk, "salmon.merged.gene_counts_length_scaled_csb335.tsv"),
    csb336 = file.path(bulk, "salmon.merged.gene_counts_length_scaled_csb336.tsv"),
    "ko-intensities" = file.path(proteome, "Full_dataset_V1.csv"),
    "ko-limma" = file.path(proteome, "Limma_results_V1.csv"),
    "sorted-lipids" = SORTED_DELIVERIES[["lipids"]],
    "fcg-lipids" = analysis_current("01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"),
    fcg = "data/RNA/fcg_pseudobulks.rds", gdx = "data/RNA/gdx_pseudobulks.rds",
    markers = "data/RNA/zonation/current/Zonation_Genes.csv",
    # Figure 3F reads tracked files only. The sample sheet stands for them in the input ledger:
    # it is what says which well had which treatment, and the panel is wrong if it changes. The
    # saved uptake table and the saved FCG chain axis the panel also reads are named in its
    # manuscript-index entry.
    "lipid-treatment-samples" = "data/metabolomics/lipid_treatment/samples.csv")
  paths[names(overrides)] <- unname(overrides)
  required <- list("S10F" = "csb334", "3E" = "april", "3F" = "lipid-treatment-samples",
    "S14D" = "april", "3J" = c("ko-intensities", "ko-limma"), "5E" = "april",
    S3A = c("sorted-lipids", "fcg-lipids"), S5C = "fcg", S7A = c("fcg", "gdx"),
    S16A = "april", S16B = "csb336", S17C = "csb336", S17A = c("april", "csb336"),
    S14A = "csb335", S24C = c("april", "markers"))
  for (panel in c("S10F", "S16B", "S17C", "S17A", "S14A")) {
    optional <- paste0(intersect(required[[panel]], c("csb334", "csb335", "csb336")), "-metadata")
    required[[panel]] <- c(required[[panel]], intersect(optional, names(paths)))
  }
  required[["S17A"]] <- c(required[["S17A"]], intersect("april-sdrf", names(paths)))
  required <- required[panels]
  csb334_table <- "S17A" %in% panels && (file.exists(paths[["csb334"]]) || "csb334" %in% names(overrides))
  table_inputs <- if (csb334_table) intersect(c("csb334", "csb334-metadata"), names(paths))
  used <- unique(c(unlist(required, use.names = FALSE), table_inputs))
  paths <- cohort_paths(".", character(), paths[used])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(all(!dir.exists(paths[setdiff(names(paths), "sorted-lipids")])))
  provenance <- cohort_file_provenance(unname(paths))
  panel_inputs <- dplyr::bind_rows(lapply(panels, function(panel) {
    keys <- required[[panel]]
    data.frame(panel = panel, input = keys, path = unname(paths[keys]))
  }))
  paths <- as.list(paths)

  index <- jsonlite::read_json("docs/manuscript_index.json")
  section_for <- function(ref) {
    entry <- Filter(function(x) ref %in% x$refs, index$entries)
    stopifnot(length(entry) == 1L)
    section <- Filter(function(x) x$id == entry[[1L]]$sections[[1L]], index$sections)
    stopifnot(length(section) == 1L)
    section[[1L]]$folder
  }
  panel_sections <- stats::setNames(vapply(paste0("Fig", panels), section_for, character(1L)), panels)
  result <- list(panels = list(), tables = list(), provenance = provenance, panel_inputs = panel_inputs,
    panel_sections = panel_sections, table_sections = c(
      TableS3c_sorted_hepatocyte_lipid_sex_bias = section_for("TableS3"),
      TableS8_hormone_receptor_expression_by_celltype = section_for("TableS8"),
      TableS20a_csb334_knockdowns_limma_vs_Neg2 = section_for("TableS20"),
      TableS20b_csb336_knockdowns_limma_vs_Neg2 = section_for("TableS20"),
      TableS20c_april_round_knockdowns_limma_vs_Neg2 = section_for("TableS20"),
      TableS21_csb335_lipid_treatments_limma = section_for("TableS21")), title = "Manuscript panels from local assays")
  if ("april" %in% names(paths)) {
    counts <- assay_april_counts(paths[["april"]])
    # Cyp2c38 only again from 24 December 2026 (James: "we can get rid of teh Cyp2d9 from E as
    # well, to make space for a new panel to the right, with Cer22 loading"). The panel was
    # Cyp2c38 only once before, between 18 and 20 December, when the Cyp2d9 knockdown was a
    # supplementary panel; it is one again, as Figure S14D.
    #
    # The loading of the applied C22:0 ceramide, which shared this letter for a few hours on
    # 24 December, is its own panel from the same evening: James, "please split E into E+F and
    # renumber everything accordingly". Each perturbation of Figure 3D therefore has its own
    # letter -- E the knockdown, F the loading -- and Figure 3 runs A-L.
    if ("3E" %in% panels) result$panels[["3E"]] <- assay_april_efficiency(counts, "Cyp2c38")
    if ("S14D" %in% panels) result$panels[["S14D"]] <- assay_april_efficiency(counts, "Cyp2d9")
    if ("5E" %in% panels) result$panels[["5E"]] <- assay_april_efficiency(counts, "Mtmr11")
    if ("S16A" %in% panels) result$panels[["S16A"]] <- assay_april_markers(counts)
    if ("S24C" %in% panels) result$panels[["S24C"]] <- assay_april_markers(counts, cohort_csv(paths[["markers"]]))
    if ("S17A" %in% panels) april_response <- counts
    rm(counts)
  }
  # The loading of the applied ceramides reads tracked files only -- the Workflow 49 intake, the
  # sample sheet, the saved uptake table and the saved FCG chain axis -- so it needs no delivery
  # path and sits outside the April block.
  if ("3F" %in% panels) result$panels[["3F"]] <- assay_applied_loading_panel()
  if ("3J" %in% panels) result$panels[["3J"]] <- assay_ko_proteomics_panel(paths[["ko-intensities"]], paths[["ko-limma"]])
  if ("S3A" %in% panels) {
    result$panels[["S3A"]] <- assay_sorted_lipid_panel(paths[["sorted-lipids"]], paths[["fcg-lipids"]])
    # Table S3c is the full sorted-hepatocyte fit behind this panel, matched feature by feature to
    # the FCG lipidome. It used to be written by the S3B block of scripts/figures/figure_s3.R, which
    # matches by a name rewrite the Workflow 50 crosswalk replaced and ran on the superseded
    # 1,254-feature FCG matrix; the tracked copy was its 491-row / 388-matched output. The table is
    # the panel's own data from 25 December 2026, so the table and the published rho cannot drift
    # apart again. It keeps the old column names and row order and adds two identifier columns;
    # what a hand-exported copy really has to catch up with is the rows.
    result$tables$TableS3c_sorted_hepatocyte_lipid_sex_bias <-
      sorted_lipid_sex_bias_table(result$panels[["S3A"]]$data$sorted_lipid_effects)
  }
  if ("S5C" %in% panels) {
    receptors <- assay_receptor_panel(paths[["fcg"]])
    result$panels[["S5C"]] <- receptors$panel
    result$tables$TableS8_hormone_receptor_expression_by_celltype <- receptors$table
  }
  if ("S7A" %in% panels) result$panels[["S7A"]] <- assay_growth_hormone_panel(paths[["fcg"]], paths[["gdx"]])
  if ("csb336" %in% names(paths)) {
    rna <- assay_csb_counts(paths[["csb336"]], "CSB336", c("Neg2", "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"),
      paths[["csb336-metadata"]])
    fit <- assay_csb_fit(rna, "Neg2", c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a", "Ptgs2"))
    if ("S16B" %in% panels) {
      result$panels[["S16B"]] <- assay_csb_knockdown_panel(fit, efficiency = TRUE)
      result$panels[["S16B"]]$data$limma <- fit$table
      result$panels[["S16B"]]$data$roster <- fit$metadata
    }
    if ("S17C" %in% panels) {
      result$panels[["S17C"]] <- assay_csb_knockdown_panel(fit, efficiency = FALSE)
      result$panels[["S17C"]]$data$roster <- fit$metadata
    }
    if ("S17A" %in% panels) {
      result$panels[["S17A"]] <- assay_shared_response(april_response, rna, paths[["april-sdrf"]])
      result$tables$TableS20b_csb336_knockdowns_limma_vs_Neg2 <- fit$table
      # Table S20c: the April 2025 round (Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1, Mtmr11), the five
      # knockdowns Reviewer 2 point 5 is about. The fit is the one Figure S17A classifies; before
      # 19 December 2026 it reached the repository only inside that panel's source data, so the
      # documents' promise of "all 16,351 genes in Table S20" had no Table S20 file behind it.
      april_classified <- result$panels[["S17A"]]$data$classifications
      result$tables$TableS20c_april_round_knockdowns_limma_vs_Neg2 <-
        april_classified[april_classified$assay == "2025-04-23",
          c("contrast", "control", "gene_id", "gene_name", "logFC", "AveExpr", "t",
            "P.Value", "adj.P.Val", "significant", "shared", "category")]
      rm(april_response)
    }
    rm(rna, fit)
  }
  if (csb334_table || "S10F" %in% panels) {
    targets <- c("Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1")
    rna <- assay_csb_counts(paths[["csb334"]], "CSB334", c("Neg2", targets),
      if ("csb334-metadata" %in% names(paths)) paths[["csb334-metadata"]])
    if ("S10F" %in% panels) result$panels[["S10F"]] <- assay_csb334_dosage(rna)
    if (csb334_table) {
      fit <- assay_csb_fit(rna, "Neg2", targets)
      result$tables$TableS20a_csb334_knockdowns_limma_vs_Neg2 <- fit$table
      rm(fit)
    }
    rm(rna)
  }
  if ("S14A" %in% panels) {
    rna <- assay_csb_counts(paths[["csb335"]], "CSB335", c("VO", "C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer", "SM", "LPS"),
      paths[["csb335-metadata"]])
    lipid_treatment <- assay_lipid_treatment_panel(assay_csb_fit(rna, "VO"))
    result$panels[["S14A"]] <- lipid_treatment$panel
    result$tables$TableS21_csb335_lipid_treatments_limma <- lipid_treatment$table
  }
  result$panels <- result$panels[panels]
  result$description <- c(
    "The panel input ledger identifies the exact files opened for each exported panel.",
    "CSB count headers supply sample IDs and condition blocks. Each roster records whether the separate sequencing sheet was checked.",
    "The S3A fit supplies the sorted-lipid component of Table S3. The S16B fit supplies the CSB336 component of Table S20.")
  result
}
