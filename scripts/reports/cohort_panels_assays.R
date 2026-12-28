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
    # Figure 4F reads tracked files only. The sample sheet stands for them in the input ledger:
    # it is what says which well had which treatment, and the panel is wrong if it changes. The
    # saved uptake table and the saved FCG chain axis the panel also reads are named in its
    # manuscript-index entry.
    "lipid-treatment-samples" = "data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv")
  paths[names(overrides)] <- unname(overrides)
  required <- list("4E" = "april", "4F" = "lipid-treatment-samples",
    "cyp2d9_knockdown_efficiency" = "april", "4J" = c("ko-intensities", "ko-limma"), "6E" = "april",
    S1G = c("sorted-lipids", "fcg-lipids"), S4C = "fcg", S4D = c("fcg", "gdx"),
    S9B = "april", prespecified_knockdown_efficiency = "csb336", S10C = "csb336", S10A = c("april", "csb336"),
    S11A = "csb335", S11E = "csb335", S17D = c("april", "markers"))
  for (panel in c("prespecified_knockdown_efficiency", "S10C", "S10A", "S11A", "S11E")) {
    optional <- paste0(intersect(required[[panel]], c("csb334", "csb335", "csb336")), "-metadata")
    required[[panel]] <- c(required[[panel]], intersect(optional, names(paths)))
  }
  required[["S10A"]] <- c(required[["S10A"]], intersect("april-sdrf", names(paths)))
  required <- required[panels]
  csb334_table <- "S10A" %in% panels && (file.exists(paths[["csb334"]]) || "csb334" %in% names(overrides))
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
  # The two knockdown-efficiency panels are in no figure; they belong to the section of Figure S9B.
  panel_ref <- function(panel) paste0("Fig", if (endsWith(panel, "_knockdown_efficiency")) "S9B" else panel)
  panel_sections <- stats::setNames(vapply(vapply(panels, panel_ref, character(1L)), section_for, character(1L)), panels)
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
    # Figure 4E is the Cyp2c38 knockdown alone. The Cyp2d9 knockdown is in Figure S10B and Table S19,
    # and is drawn by itself as cyp2d9_knockdown_efficiency.
    # HEIGHT, 28 December 2026. James: "4E-F: please make the plots a bit shorter so that their
    # bottom can be aligned with the bottom of G-H". 4E comes down from a 42 mm (119 pt) page to
    # 117 pt, which is as far as the PAIR can go: 4F beside it has a measured floor of 111 pt (its
    # rotated two-line y-axis title is clipped by the page below that, see
    # cohort_panels_lipid_loading.R), and E and F are levelled on their x-axis rules, which holds
    # only while E stays 6 pt taller than F - their top and bottom margins differ by that much.
    # Shortening the pair is therefore not what brings the row's feet together; 4G and 4H are
    # dropped onto E and F's x-axis rule instead. The default single-gene page is unchanged and is
    # still what cyp2d9_knockdown_efficiency draws on.
    if ("4E" %in% panels) result$panels[["4E"]] <- assay_april_efficiency(counts, "Cyp2c38",
      height_mm = msp_page_mm(117))
    if ("cyp2d9_knockdown_efficiency" %in% panels) result$panels[["cyp2d9_knockdown_efficiency"]] <- assay_april_efficiency(counts, "Cyp2d9")
    if ("6E" %in% panels) result$panels[["6E"]] <- assay_april_efficiency(counts, "Mtmr11",
      width_mm = msp_page_mm(ASSAY_FIG6E_WIDTH_PT), height_mm = msp_page_mm(ASSAY_FIG6E_HEIGHT_PT))
    if ("S9B" %in% panels) result$panels[["S9B"]] <- assay_april_markers(counts)
    if ("S17D" %in% panels) result$panels[["S17D"]] <- assay_april_markers(counts, cohort_csv(paths[["markers"]]))
    if ("S10A" %in% panels) april_response <- counts
    rm(counts)
  }
  # The loading of the applied ceramides reads tracked files only -- the Workflow 49 intake, the
  # sample sheet, the saved uptake table and the saved FCG chain axis -- so it needs no delivery
  # path and sits outside the April block.
  if ("4F" %in% panels) result$panels[["4F"]] <- assay_applied_loading_panel()
  if ("4J" %in% panels) result$panels[["4J"]] <- assay_ko_proteomics_panel(paths[["ko-intensities"]], paths[["ko-limma"]])
  if ("S1G" %in% panels) {
    result$panels[["S1G"]] <- assay_sorted_lipid_panel(paths[["sorted-lipids"]], paths[["fcg-lipids"]])
    # Table S3c is the full sorted-hepatocyte fit behind this panel, matched feature by feature to
    # the FCG lipidome. It used to be written by the S2F block of scripts/figures/figure_s3.R, which
    # matches by a name rewrite the Workflow 50 crosswalk replaced and ran on the superseded
    # 1,254-feature FCG matrix; the tracked copy was its 491-row / 388-matched output. The table is
    # the panel's own data from 25 December 2026, so the table and the published rho cannot drift
    # apart again. It keeps the old column names and row order and adds two identifier columns;
    # what a hand-exported copy really has to catch up with is the rows.
    result$tables$TableS3c_sorted_hepatocyte_lipid_sex_bias <-
      sorted_lipid_sex_bias_table(result$panels[["S1G"]]$data$sorted_lipid_effects)
  }
  if ("S4C" %in% panels) {
    receptors <- assay_receptor_panel(paths[["fcg"]])
    result$panels[["S4C"]] <- receptors$panel
    result$tables$TableS8_hormone_receptor_expression_by_celltype <- receptors$table
  }
  if ("S4D" %in% panels) result$panels[["S4D"]] <- assay_growth_hormone_panel(paths[["fcg"]], paths[["gdx"]])
  if ("csb336" %in% names(paths)) {
    rna <- assay_csb_counts(paths[["csb336"]], "CSB336", c("Neg2", "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"),
      paths[["csb336-metadata"]])
    fit <- assay_csb_fit(rna, "Neg2", c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a", "Ptgs2"))
    if ("prespecified_knockdown_efficiency" %in% panels) {
      result$panels[["prespecified_knockdown_efficiency"]] <- assay_csb_knockdown_panel(fit, efficiency = TRUE)
      result$panels[["prespecified_knockdown_efficiency"]]$data$limma <- fit$table
      result$panels[["prespecified_knockdown_efficiency"]]$data$roster <- fit$metadata
    }
    if ("S10C" %in% panels) {
      result$panels[["S10C"]] <- assay_csb_knockdown_panel(fit, efficiency = FALSE)
      result$panels[["S10C"]]$data$roster <- fit$metadata
    }
    if ("S10A" %in% panels) {
      result$panels[["S10A"]] <- assay_shared_response(april_response, rna, paths[["april-sdrf"]])
      result$tables$TableS20b_csb336_knockdowns_limma_vs_Neg2 <- fit$table
      # Table S20c: the April 2025 round (Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1, Mtmr11), the five
      # knockdowns Reviewer 2 point 5 is about. The fit is the one Figure S10A classifies; before
      # 19 December 2026 it reached the repository only inside that panel's source data, so the
      # documents' promise of "all 16,351 genes in Table S20" had no Table S20 file behind it.
      april_classified <- result$panels[["S10A"]]$data$classifications
      result$tables$TableS20c_april_round_knockdowns_limma_vs_Neg2 <-
        april_classified[april_classified$assay == "2025-04-23",
          c("contrast", "control", "gene_id", "gene_name", "logFC", "AveExpr", "t",
            "P.Value", "adj.P.Val", "significant", "shared", "category")]
      rm(april_response)
    }
    rm(rna, fit)
  }
  if (csb334_table) {
    targets <- c("Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1")
    rna <- assay_csb_counts(paths[["csb334"]], "CSB334", c("Neg2", targets),
      if ("csb334-metadata" %in% names(paths)) paths[["csb334-metadata"]])
    if (csb334_table) {
      fit <- assay_csb_fit(rna, "Neg2", targets)
      result$tables$TableS20a_csb334_knockdowns_limma_vs_Neg2 <- fit$table
      rm(fit)
    }
    rm(rna)
  }
  if (any(c("S11A", "S11E") %in% panels)) {
    rna <- assay_csb_counts(paths[["csb335"]], "CSB335", c("VO", "C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer", "SM", "LPS"),
      paths[["csb335-metadata"]])
    # Cyp2c38 is held in the fit whether or not filterByExpr would keep it, as every other
    # assay_csb_fit() call holds the genes its arm is about (see cohort_panels_sirna.R). The
    # lipid arms were chosen FROM the Cyp2c38 network, so whether the applied ceramides move
    # Cyp2c38 is the question the experiment exists to answer, and it cannot be answered by a
    # gene that was filtered out. Held in the fit it is measured in all 28 wells and does not move
    # on the C22:0 contrast: logFC +0.003, p 0.997, BH q 0.999. That is the answer, and it is
    # reported as the null it is - no low-expression flag anywhere (James, 28 December 2026:
    # "please dont flag lowly expressed genes"). The counts stay in the source data.
    csb335_fit <- assay_csb_fit(rna, "VO", "Cyp2c38")
    if ("S11A" %in% panels) {
      lipid_treatment <- assay_lipid_treatment_panel(csb335_fit)
      result$panels[["S11A"]] <- lipid_treatment$panel
      result$tables$TableS21_csb335_lipid_treatments_limma <- lipid_treatment$table
    }
    # Figure S11E, 28 December 2026: the Cyp2c family's own answer to the question the paragraph's
    # opening sentence raises, drawn from the same fit (cohort_panels_assay_transcripts.R).
    if ("S11E" %in% panels) result$panels[["S11E"]] <- assay_cyp2c_family_panel(csb335_fit)
    rm(csb335_fit, rna)
  }
  result$panels <- result$panels[panels]
  result$description <- c(
    "The panel input ledger identifies the exact files opened for each exported panel.",
    "CSB count headers supply sample IDs and condition blocks. Each roster records whether the separate sequencing sheet was checked.",
    "The S1G fit supplies the sorted-lipid component of Table S3. The prespecified_knockdown_efficiency fit supplies the CSB336 component of Table S20.")
  result
}
