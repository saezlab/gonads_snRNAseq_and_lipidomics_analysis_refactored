# CF453 per-animal QC (Figure S24A).
cf453_quality_data <- function(cells, hepatocytes, external_qc, phenotype, lipids) {
  msp_require(cells, c("sample", "cell_type_scanvi", "sex", "diet"))
  msp_require(hepatocytes, c("sample_name", "cf453_id", "nCount_RNA", "nFeature_RNA", "zonation_type_score"))
  msp_require(external_qc, c("sample", "n_cells"))
  msp_require(lipids, c("sex", "diet", "total_primary_lipid_intensity", "median_primary_log2_intensity"), "mouse_id")
  msp_require(phenotype, c("Group", "Body weight (g)", "Liver absolute weight (g)"), "Cf, library index")
  stopifnot(!anyNA(cells[c("sample", "cell_type_scanvi", "sex", "diet")]),
    !anyNA(hepatocytes[c("sample_name", "cf453_id", "nCount_RNA", "nFeature_RNA")]),
    all(external_qc$n_cells >= 0), all(nzchar(lipids$mouse_id)),
    all(hepatocytes$zonation_type_score[!is.na(hepatocytes$zonation_type_score)] %in% c("Pericentral", "Periportal")))
  qc_tot <- dplyr::summarise(dplyr::group_by(external_qc, sample),
    n_external = sum(n_cells), .groups = "drop")
  all_nuclei <- dplyr::summarise(dplyr::group_by(cells, sample, sex, diet),
    n_nuclei = dplyr::n(), n_hep = sum(cell_type_scanvi == "Hep"), .groups = "drop")
  all_nuclei$pct_hep <- 100 * all_nuclei$n_hep / all_nuclei$n_nuclei
  map <- unique(hepatocytes[c("sample_name", "cf453_id")])
  stopifnot(!anyDuplicated(map$sample_name), !anyDuplicated(map$cf453_id),
    !anyDuplicated(all_nuclei$sample), setequal(all_nuclei$sample, qc_tot$sample),
    setequal(all_nuclei$sample, map$sample_name), setequal(lipids$mouse_id, map$cf453_id),
    setequal(lipids$mouse_id, phenotype[["Cf, library index"]]))
  all_nuclei$n_external <- qc_tot$n_external[match(all_nuclei$sample, qc_tot$sample)]
  all_nuclei$relative_count_difference <- abs(all_nuclei$n_external - all_nuclei$n_nuclei) / all_nuclei$n_nuclei
  stopifnot(all(all_nuclei$relative_count_difference < .01))
  hep <- dplyr::summarise(dplyr::group_by(hepatocytes, cf453_id, sample_name),
    med_umi = stats::median(nCount_RNA), med_genes = stats::median(nFeature_RNA),
    n_pc = sum(zonation_type_score %in% "Pericentral"), n_pp = sum(zonation_type_score %in% "Periportal"),
    n_hepatocyte_score_rows = dplyr::n(), .groups = "drop")
  # Compare the assigned and all-nucleus cohorts by the explicit RNA-to-animal map.
  hep <- hep[match(lipids$mouse_id, hep$cf453_id), ]
  all_nuclei <- all_nuclei[match(hep$sample_name, all_nuclei$sample), ]
  phenotype <- phenotype[match(lipids$mouse_id, phenotype[["Cf, library index"]]), ]
  stopifnot(identical(hep$cf453_id, lipids$mouse_id), identical(hep$sample_name, all_nuclei$sample),
    all(tolower(all_nuclei$sex) == tolower(lipids$sex)), all(toupper(all_nuclei$diet) == toupper(lipids$diet)),
    all(tolower(phenotype$Group) == paste(tolower(lipids$sex), tolower(lipids$diet), sep = "-")))
  body_weight <- as.numeric(phenotype[["Body weight (g)"]])
  liver_weight <- suppressWarnings(as.numeric(phenotype[["Liver absolute weight (g)"]]))
  levels_group <- c("female_sd", "female_wd", "male_sd", "male_wd")
  group <- factor(paste(tolower(lipids$sex), tolower(lipids$diet), sep = "_"), levels = levels_group)
  stopifnot(all(is.finite(body_weight) & body_weight > 0), all(liver_weight[!is.na(liver_weight)] > 0),
    !anyNA(group), all(table(group) == 7L))
  data.frame(mouse_id = lipids$mouse_id, group, body_weight, liver_weight,
    liver_body_pct = 100 * liver_weight / body_weight, all_nuclei[, c("sample", "n_nuclei", "n_hep",
      "pct_hep", "n_external", "relative_count_difference")],
    hep[, c("med_umi", "med_genes", "n_pc", "n_pp", "n_hepatocyte_score_rows")],
    lipids[, c("total_primary_lipid_intensity", "median_primary_log2_intensity")], row.names = NULL)
}

cf453_quality_panel <- function(per_mouse) {
  labels <- c(body_weight = "Body weight (g)", liver_weight = "Liver weight (g)", liver_body_pct = "Liver / body weight (%)",
    n_nuclei = "Nuclei per animal", pct_hep = "Hepatocytes\n(% of nuclei)", med_umi = "Median hepatocyte\nUMIs",
    med_genes = "Median hepatocyte\ngenes", n_pc = "Pericentral\nhepatocytes", n_pp = "Periportal\nhepatocytes",
    total_primary_lipid_intensity = "Total normalised\nlipid intensity",
    median_primary_log2_intensity = "Median log₂\nlipid intensity")
  points <- tidyr::pivot_longer(per_mouse[, c("mouse_id", "group", names(labels))], dplyr::all_of(names(labels)),
    names_to = "metric", values_to = "value", values_drop_na = TRUE)
  points$metric <- factor(points$metric, levels = names(labels), labels = unname(labels))
  # Draw the subscript as plotmath so it survives the Quartz PDF export.
  strips <- function(facets) {
    labels_for_plot <- as.list(as.character(facets$metric))
    labels_for_plot[facets$metric == labels[["median_primary_log2_intensity"]]] <- list(
      expression(atop("Median log"[2], "lipid intensity")))
    list(metric = labels_for_plot)
  }
  class(strips) <- "labeller"
  colors <- get_color_palette("zonation_gonad")
  colors <- stats::setNames(unname(colors[c("OPP", "OPC", "TPP", "TPC")]), levels(per_mouse$group))
  plot <- ggplot2::ggplot(points, ggplot2::aes(group, value, colour = group)) +
    ggplot2::stat_summary(fun = stats::median, fun.min = stats::median, fun.max = stats::median, geom = "crossbar",
      width = .55, linewidth = .28, colour = "black") +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .15, height = 0, seed = 1), size = .9) +
    ggplot2::facet_wrap(~metric, ncol = 4, scales = "free_y", labeller = strips) +
    ggplot2::scale_colour_manual(values = colors, guide = "none") +
    ggplot2::scale_x_discrete(labels = c(female_sd = "F SD", female_wd = "F WD", male_sd = "M SD", male_wd = "M WD")) +
    ggplot2::scale_y_continuous(labels = scales::label_comma()) +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7.4))
  msp_panel(plot, list(points = points, per_mouse = per_mouse), 148, 99)
}

cf453_cohort_panels <- function(input, panels, overrides = character()) {
  path <- cohort_paths(input, c(cells = "cell_metadata.csv", scores = "zonation_score_per_nucleus.csv.gz",
    qc = "qc_cells_per_sample.csv", phenotype = "Supplementary_file_1.xlsx"), overrides)
  model <- analysis_current("cf453_models/tables/metadata.csv", mustWork = TRUE)
  provenance <- analysis_provenance(c(path, model))
  per_mouse <- cf453_quality_data(cohort_csv(path[["cells"]]), cohort_csv(path[["scores"]]),
    cohort_csv(path[["qc"]]), as.data.frame(readxl::read_excel(path[["phenotype"]], sheet = "Mouse_phenotypes")),
    cohort_csv(model))
  list(panels = list(S24A = cf453_quality_panel(per_mouse)), tables = list(), provenance = provenance,
    title = "CF453 per-animal quality control", section = "06_western_diet_and_gene_lipid_circuitry",
    description = "S24A pairs nucleus QC and recorded phenotypes with the frozen Workflow 14 lipid intake metrics.")
}
