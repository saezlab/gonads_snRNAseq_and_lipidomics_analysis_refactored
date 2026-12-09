# Whole-cohort Cyp2c38 organ weights (Figure S16B).
# The six-core RNA FISH area panel formerly rendered here as Figure 4B was retired on
# 9 December 2026: Figure 4B is now the whole-section segmentation of Workflow 23.
phenotype_organ_weight_panel <- function(path) {
  records <- cohort_csv(path)
  msp_require(records, c("Label", "Sex", "Genotype", "BW (g)", "LW (g)"))
  stopifnot(!anyNA(records[c("Label", "Sex", "Genotype")]), all(records$Sex %in% c("f", "m")),
    all(records$Genotype %in% c("ctrl", "ko")))
  animals <- data.frame(collection_row = seq_len(nrow(records)), collection_label = records$Label,
    sex = factor(records$Sex, levels = c("f", "m"), labels = c("Female", "Male")),
    genotype = factor(records$Genotype, levels = c("ctrl", "ko"), labels = c("+/+", "+/\u2212")),
    body_g = records[["BW (g)"]], liver_g = records[["LW (g)"]])
  stopifnot(identical(as.integer(table(animals$genotype, animals$sex)), c(13L, 13L, 14L, 13L)),
    all(is.finite(animals$body_g) & animals$body_g > 0),
    all(is.finite(animals$liver_g) & animals$liver_g > 0 & animals$liver_g < animals$body_g))
  # A collection label can recur across records. Keep both measurements.
  animals$repeated_label <- duplicated(animals$collection_label) | duplicated(animals$collection_label, fromLast = TRUE)
  animals$liver_body_pct <- 100 * animals$liver_g / animals$body_g
  measures <- c(body_g = "Body (g)", liver_g = "Liver (g)", liver_body_pct = "Liver/body (%)")
  points <- tidyr::pivot_longer(animals, cols = dplyr::all_of(names(measures)),
    names_to = "measure", values_to = "value")
  points$measure <- factor(points$measure, levels = names(measures), labels = unname(measures))
  tests <- points |>
    dplyr::group_by(measure, sex) |>
    dplyr::summarise(n_wt = sum(genotype == "+/+"), n_het = sum(genotype == "+/\u2212"),
      median_wt = stats::median(value[genotype == "+/+"]), median_het = stats::median(value[genotype == "+/\u2212"]),
      p_wilcoxon = stats::wilcox.test(value[genotype == "+/+"], value[genotype == "+/\u2212"])$p.value,
      .groups = "drop")
  ranges <- points |>
    dplyr::group_by(measure) |>
    dplyr::summarise(bracket_y = max(value) + .08 * diff(range(value)),
      label_y = max(value) + .11 * diff(range(value)), .groups = "drop")
  annot <- dplyr::left_join(tests, ranges, by = "measure")
  annot$label <- paste("p =", trimws(formatC(annot$p_wilcoxon, digits = 2L, format = "g")))
  sizes <- tests[tests$measure == measures[["body_g"]], ]
  strips <- stats::setNames(sprintf("%s\nn = %d +/+, %d +/\u2212", sizes$sex, sizes$n_wt, sizes$n_het), sizes$sex)

  plot <- ggplot2::ggplot(points, ggplot2::aes(genotype, value)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = sex), width = .62, alpha = .8, linewidth = .25, outlier.shape = NA) +
    ggplot2::geom_point(size = .85, position = ggplot2::position_jitter(width = .11, height = 0, seed = 1)) +
    ggplot2::geom_segment(data = annot, ggplot2::aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
      linewidth = .25, inherit.aes = FALSE) +
    ggplot2::geom_text(data = annot, ggplot2::aes(x = 1.5, y = label_y, label = label),
      size = 6.5 / ggplot2::.pt, family = manuscript_panel_font, vjust = 0, inherit.aes = FALSE) +
    ggplot2::facet_grid(measure ~ sex, scales = "free_y", switch = "y", labeller = ggplot2::labeller(sex = strips)) +
    ggplot2::scale_fill_manual(values = c(Female = "#D54D48", Male = "#526FB1"), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.05, .15)), n.breaks = 4) +
    ggplot2::labs(x = expression(italic(Cyp2c38) ~ genotype), y = NULL) +
    msp_theme(7.5) +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.placement = "outside",
      panel.spacing = grid::unit(1.4, "mm"))
  msp_panel(plot, list(points = points, wilcoxon = tests, collection_records = animals), 72, 81)
}

phenotype_cohort_panels <- function(input, panels, overrides = character()) {
  keys <- c(S16B = "organ-weights")
  defaults <- c("organ-weights" = "Organ-collection-database---both-batches.csv")
  selected <- unname(keys[panels])
  paths <- cohort_paths(input, defaults[selected], overrides[names(overrides) %in% selected])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  render <- list(S16B = phenotype_organ_weight_panel)
  output <- stats::setNames(lapply(panels, function(panel) render[[panel]](paths[[keys[[panel]]]])), panels)
  list(panels = output,
    panel_sections = c(S16B = "03_gonadal_sex_biased_regulatory_circuitry"),
    provenance = provenance, panel_inputs = data.frame(panel = panels, input = selected, path = unname(paths[selected])),
    title = "Cyp2c38 organ weights",
    description = c(
      "Figure S16B uses the 53 organ collection records and the within-sex genotype contrasts. Both rows sharing a collection label are retained."))
}
