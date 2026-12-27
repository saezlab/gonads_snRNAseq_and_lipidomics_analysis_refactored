# CF453 per-animal QC (Figure S25A) and the phenotype plots in Figure 7B, 7C and 7E. Figure 7D (liver images and
# histology) is artwork; its H&E tiles are written by cf453_histology_tiles.py.
cf453_quality_data <- function(cells, hepatocytes, phenotype, lipids) {
  msp_require(cells, c("sample", "cell_type", "sex", "diet"))
  msp_require(hepatocytes, c("sample_name", "cf453_id", "nCount_RNA", "nFeature_RNA", "zonation_type_score"))
  msp_require(lipids, c("sex", "diet", "total_primary_lipid_intensity", "median_primary_log2_intensity"), "mouse_id")
  msp_require(phenotype, c("Group", "Body weight (g)", "Liver absolute weight (g)", "Composite pathology score"), "Cf, library index")
  stopifnot(!anyNA(cells[c("sample", "cell_type", "sex", "diet")]),
    !anyNA(hepatocytes[c("sample_name", "cf453_id", "nCount_RNA", "nFeature_RNA")]),
    all(nzchar(lipids$mouse_id)),
    all(hepatocytes$zonation_type_score[!is.na(hepatocytes$zonation_type_score)] %in% c("Pericentral", "Periportal")))
  all_nuclei <- dplyr::summarise(dplyr::group_by(cells, sample, sex, diet),
    n_nuclei = dplyr::n(), n_hep = sum(cell_type == "Hepatocytes"), .groups = "drop")
  all_nuclei$pct_hep <- 100 * all_nuclei$n_hep / all_nuclei$n_nuclei
  map <- unique(hepatocytes[c("sample_name", "cf453_id")])
  stopifnot(!anyDuplicated(map$sample_name), !anyDuplicated(map$cf453_id),
    !anyDuplicated(all_nuclei$sample),
    setequal(all_nuclei$sample, map$sample_name), setequal(lipids$mouse_id, map$cf453_id),
    setequal(lipids$mouse_id, phenotype[["Cf, library index"]]))
  hep <- dplyr::summarise(dplyr::group_by(hepatocytes, cf453_id, sample_name),
    med_umi = stats::median(nCount_RNA), med_genes = stats::median(nFeature_RNA),
    n_pc = sum(zonation_type_score %in% "Pericentral"), n_pp = sum(zonation_type_score %in% "Periportal"),
    n_hepatocyte_score_rows = dplyr::n(), .groups = "drop")
  # Compare the assigned and all-nucleus cohorts by the explicit RNA-to-animal map.
  hep <- hep[match(lipids$mouse_id, hep$cf453_id), ]
  all_nuclei <- all_nuclei[match(hep$sample_name, all_nuclei$sample), ]
  phenotype <- phenotype[match(lipids$mouse_id, phenotype[["Cf, library index"]]), ]
  stopifnot(identical(hep$cf453_id, lipids$mouse_id), identical(hep$sample_name, all_nuclei$sample),
    all(hep$n_hepatocyte_score_rows == all_nuclei$n_hep),
    all(tolower(all_nuclei$sex) == tolower(lipids$sex)), all(toupper(all_nuclei$diet) == toupper(lipids$diet)),
    all(tolower(phenotype$Group) == paste(tolower(lipids$sex), tolower(lipids$diet), sep = "-")))
  body_weight <- as.numeric(phenotype[["Body weight (g)"]])
  liver_weight <- suppressWarnings(as.numeric(phenotype[["Liver absolute weight (g)"]]))
  pathology_score <- as.numeric(phenotype[["Composite pathology score"]])
  levels_group <- c("female_sd", "female_wd", "male_sd", "male_wd")
  group <- factor(paste(tolower(lipids$sex), tolower(lipids$diet), sep = "_"), levels = levels_group)
  stopifnot(all(is.finite(body_weight) & body_weight > 0), all(liver_weight[!is.na(liver_weight)] > 0),
    !anyNA(group), all(table(group) == 7L), all(is.finite(pathology_score) & pathology_score >= 0))
  data.frame(mouse_id = lipids$mouse_id, group, pathology_score, body_weight, liver_weight,
    liver_body_pct = 100 * liver_weight / body_weight, all_nuclei[, c("sample", "n_nuclei", "n_hep", "pct_hep")],
    hep[, c("med_umi", "med_genes", "n_pc", "n_pp", "n_hepatocyte_score_rows")],
    lipids[, c("total_primary_lipid_intensity", "median_primary_log2_intensity")], row.names = NULL)
}

cf453_quality_panel <- function(per_mouse) {
  labels <- c(body_weight = "Body weight (g)", liver_weight = "Liver weight (g)", liver_body_pct = "Liver / body weight (%)",
    n_nuclei = "Nuclei per animal", pct_hep = "Hepatocytes\n(% of nuclei)", med_umi = "Median hepatocyte\nUMIs",
    med_genes = "Median hepatocyte\ngenes", n_pc = "Pericentral\nhepatocytes", n_pp = "Periportal\nhepatocytes",
    total_primary_lipid_intensity = "Total normalised\nlipid intensity",
    median_primary_log2_intensity = "Median log2\nlipid intensity")
  points <- tidyr::pivot_longer(per_mouse[, c("mouse_id", "group", names(labels))], dplyr::all_of(names(labels)),
    names_to = "metric", values_to = "value", values_drop_na = TRUE)
  points$metric <- factor(points$metric, levels = names(labels), labels = unname(labels))
  colors <- get_color_palette("zonation_gonad")
  colors <- stats::setNames(unname(colors[c("OPP", "OPC", "TPP", "TPC")]), levels(per_mouse$group))
  plot <- ggplot2::ggplot(points, ggplot2::aes(group, value, colour = group)) +
    ggplot2::stat_summary(fun = stats::median, fun.min = stats::median, fun.max = stats::median, geom = "crossbar",
      width = .55, linewidth = .28, colour = "black") +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .15, height = 0, seed = 1), size = .9) +
    ggplot2::facet_wrap(~metric, ncol = 4, scales = "free_y") +
    ggplot2::scale_colour_manual(values = colors, guide = "none") +
    # Sex above diet. On one line the four labels left a 1.3 pt gap in a 17.6 pt slot, so the panel
    # read "F SD F WDM SDM WD" (24 December 2026). Two lines keep the 6.4 pt tick size and the page.
    ggplot2::scale_x_discrete(labels = c(female_sd = "F\nSD", female_wd = "F\nWD", male_sd = "M\nSD", male_wd = "M\nWD")) +
    ggplot2::scale_y_continuous(labels = scales::label_comma()) +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7.4))
  msp_panel(plot, list(points = points, per_mouse = per_mouse), 148, 99)
}

# Figure 7B, 7C and 7E (phenotype plots): composite pathology score, body weight and liver weight per mouse. The
# statistics are the diet x sex interaction of a linear model and two-sided Wilcoxon WD-versus-SD tests
# within each sex.
cf453_phenotype_stats <- function(per_mouse, metrics) {
  sex <- sub("_.*", "", as.character(per_mouse$group))
  diet <- toupper(sub(".*_", "", as.character(per_mouse$group)))
  do.call(rbind, lapply(names(metrics), function(metric) {
    keep <- !is.na(per_mouse[[metric]])
    y <- per_mouse[[metric]][keep]; s <- sex[keep]; d <- diet[keep]
    fit <- stats::lm(y ~ d * s)
    within <- vapply(c("female", "male"), function(x) suppressWarnings(stats::wilcox.test(
      y[s == x & d == "WD"], y[s == x & d == "SD"], exact = FALSE)$p.value), numeric(1))
    med <- tapply(y, factor(per_mouse$group[keep], levels = levels(per_mouse$group)), stats::median)
    n <- table(factor(per_mouse$group[keep], levels = levels(per_mouse$group)))
    data.frame(metric, label = metrics[[metric]],
      n_female_sd = n[["female_sd"]], n_female_wd = n[["female_wd"]], n_male_sd = n[["male_sd"]], n_male_wd = n[["male_wd"]],
      median_female_sd = med[["female_sd"]], median_female_wd = med[["female_wd"]],
      median_male_sd = med[["male_sd"]], median_male_wd = med[["male_wd"]],
      p_wd_vs_sd_female = within[["female"]], p_wd_vs_sd_male = within[["male"]],
      p_diet_sex_interaction = summary(fit)$coefficients["dWD:smale", "Pr(>|t|)"], row.names = NULL)
  }))
}

cf453_phenotype_metrics <- c(pathology_score = "Pathology score", body_weight = "Body weight (g)",
  liver_weight = "Liver weight (g)")

# Two significant figures throughout (0.0020, not 0.002); below 0.001 in plain exponent notation.
cf453_p_text <- function(p) {
  if (p >= .001) return(formatC(signif(p, 2), digits = 2, format = "fg", flag = "#"))
  # Written out rather than as "9.6 × 10^-4": the caller turned the exponent into a plotmath
  # superscript, which R draws at 0.7 em - 4.9 pt against this title's 7 pt - and which Illustrator
  # opens as loose pieces, the same objection the subscript below answers. The first submission
  # writes these values plainly ("p = 1.01e-06", "p = 1.53e-12"), as msp_p_plotmath() now does.
  formatC(p, digits = 2, format = "g")
}

# One phenotype per panel (6B body weight, 6C liver weight, 6E pathology score) in the Figure 4E/4I box
# format: Female and Male facets, SD versus WD boxes filled with the sex colour, black points and the
# within-sex Wilcoxon WD-versus-SD p. The diet x sex interaction p of lm(y ~ diet * sex) is not printed (James,
# 24 December 2026); it stays in the *_stats.csv source table of each panel, as p_diet_sex_interaction.
cf453_phenotype_panel <- function(per_mouse, metric) {
  stats <- cf453_phenotype_stats(per_mouse, cf453_phenotype_metrics)
  stats <- stats[stats$metric == metric, ]
  keep <- !is.na(per_mouse[[metric]])
  points <- data.frame(mouse_id = per_mouse$mouse_id[keep], group = per_mouse$group[keep], value = per_mouse[[metric]][keep])
  points$metric <- metric
  points$facet <- factor(ifelse(startsWith(as.character(points$group), "female"), "Female", "Male"), levels = c("Female", "Male"))
  points$diet <- factor(toupper(sub(".*_", "", as.character(points$group))), levels = c("SD", "WD"))
  top <- max(points$value)
  tests <- data.frame(facet = factor(c("Female", "Male"), levels = c("Female", "Male")),
    p_value = c(stats$p_wd_vs_sd_female, stats$p_wd_vs_sd_male))
  tests$label <- ifelse(tests$p_value < .001, msp_p_plotmath(tests$p_value),
    sprintf('italic(p) == "%s"', vapply(tests$p_value, cf453_p_text, character(1))))
  colours <- stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("Female", "Male"))
  plot <- ggplot2::ggplot(points, ggplot2::aes(diet, value, fill = facet)) +
    ggplot2::geom_boxplot(width = .55, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .08, height = 0, seed = 1L), shape = 16, size = 1) +
    msp_box_bracket(tests$facet, tests$label, y = top * 1.12, drop = top * .04) +
    ggplot2::coord_cartesian(ylim = c(0, top * 1.28), clip = "off") +
    ggplot2::labs(x = NULL, y = cf453_phenotype_metrics[[metric]]) + msp_theme() + msp_box_format(colours) +
    # 6E sits directly over 6F in the right-hand column, and the two plot rectangles have to agree at
    # both ends. Their left rules were put on 510.50 pt on 25 December 2026 by widening 6F's own left
    # margin; the right ends were left 1.586 pt apart, 6E's at 602.109 pt and 6F's at 600.523 pt
    # (measured off the panel PDFs' content streams and mapped onto the 612 x 792 pt artboard).
    # 6F cannot take that 1.586 pt: rendered with the margin given back, its PI(17:0_20:3) label
    # reaches 119.04 pt on a 119 pt page and is cut. 6E can give it instead, because narrowing a plot
    # only adds white. So the right margin is msp_theme's 2 mm plus 1.5847 pt (= 2.559045 mm), which
    # puts 6E's right rule on 600.523 pt and makes the two plot rectangles the same width, 90.027 pt.
    # 6B and 6C are drawn by this same function and move with it: they keep their own right ends
    # level with each other (233.005 pt) and gain 1.586 pt of air before 6D. Every page is
    # 124 x 122 pt, short enough to leave the figure's row spacing between 7B and 7C and between 7E and 7F.
    # 6C's left rule stays 1.945 pt right of 6B's and 6E's: its "2.5" tick labels are that much wider
    # than their "40", and the only ways to close it would either misalign the three axis titles or
    # leave the three plot rectangles different widths. Equal rectangles win; see the Figure 6 type
    # and layout report of 25 December 2026.
    ggplot2::theme(plot.margin = ggplot2::margin(2, 2.559045, 2, 2, "mm"))
  msp_panel(plot, list(points = points, stats = stats), 44, msp_page_mm(122))
}

# The tracked Mouse_phenotypes.csv is the "Mouse_phenotypes" sheet of the handoff workbook
# Supplementary_file_1.xlsx; either form is accepted.
cf453_read_phenotype <- function(path) {
  if (grepl("\\.xlsx$", path)) return(as.data.frame(readxl::read_excel(path, sheet = "Mouse_phenotypes")))
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

cf453_cohort_panels <- function(input, panels, overrides = character()) {
  path <- cohort_paths(input, c(cells = "reprocessed/nuclei.csv.gz",
    scores = "reprocessed/zonation_score_per_nucleus.csv.gz", phenotype = "Mouse_phenotypes.csv"), overrides)
  model <- analysis_current("cf453_models/tables/metadata.csv", mustWork = TRUE)
  provenance <- analysis_provenance(c(path, model))
  per_mouse <- cf453_quality_data(cohort_csv(path[["cells"]]), cohort_csv(path[["scores"]]),
    cf453_read_phenotype(path[["phenotype"]]),
    cohort_csv(model))
  rendered <- list(S25A = function() cf453_quality_panel(per_mouse),
    `7B` = function() cf453_phenotype_panel(per_mouse, "body_weight"),
    `7C` = function() cf453_phenotype_panel(per_mouse, "liver_weight"),
    `7E` = function() cf453_phenotype_panel(per_mouse, "pathology_score"))
  list(panels = lapply(rendered[panels], function(render) render()), tables = list(), provenance = provenance,
    title = "CF453 per-animal quality control", section = "06_western_diet_and_gene_lipid_circuitry",
    description = c("S25A pairs nucleus QC and recorded phenotypes with the frozen Workflow 14 lipid intake metrics.",
      "6B, 6C and 6E plot the composite pathology score, body weight and liver weight per mouse; the diet x sex interaction p is in their stats tables."))
}
