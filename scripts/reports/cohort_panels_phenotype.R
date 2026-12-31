# Cyp2c38 organ weights of the 32 omics mice (Figure S11A).
# The six-core RNA FISH area panel formerly rendered here as Figure S13H was retired on
# 9 December 2026: Figure 3B is now the whole-section segmentation of Workflow 23.
# The 53 organ-collection records hold two batches. Rows 1-32 (batch 1) are the 32
# mice of the CSB327 omics sample key, which supplied tissue for the lipidomics and
# proteomics of Figures 3E and 3G. Two batch-1 rows carry label 19 and none carries label 20;
# both rows are male hetKO. Row 4 is label 20: the sample sheet of laboratory notebook
# entry CSB327 gives label 20 the weights and time of death of row 4, and label 19 those
# of row 8. Labels 23, 24 and 27 have opposite genotypes in the two tables. The key is
# used: that sample sheet agrees with it, and so does the proteomics (every female hetKO in the key has less
# CYP2C38 than every female WT, and Cyp-11, label 27, sits at the male hetKO level;
# data/phenotyping/cyp2c38ko/README.md).
phenotype_omics_subset <- function(records, key) {
  msp_require(key, c("mouse_id", "mouse_label", "sex", "genotype"))
  batch1 <- seq_len(nrow(key))
  stopifnot(nrow(key) == 32L, !anyDuplicated(key$mouse_label), nrow(records) > 32L,
    !any(records$Label[-batch1] %in% key$mouse_label),
    identical(which(records$Label[batch1] == 19), c(4L, 8L)), !any(records$Label[batch1] == 20))
  label <- records$Label[batch1]
  label[4L] <- 20L
  stopifnot(setequal(label, key$mouse_label))
  matched <- key[match(label, key$mouse_label), ]
  stopifnot(identical(toupper(records$Sex[batch1]), matched$sex))
  genotype_record <- ifelse(records$Genotype[batch1] == "ko", "KO", "WT")
  stopifnot(identical(sort(matched$mouse_label[genotype_record != matched$genotype]), c(23L, 24L, 27L)))
  data.frame(collection_row = batch1, collection_label = records$Label[batch1], mouse_label = label,
    mouse_id = matched$mouse_id, collection_genotype = records$Genotype[batch1],
    key_genotype = matched$genotype, genotype_corrected = genotype_record != matched$genotype,
    Sex = records$Sex[batch1], Genotype = ifelse(matched$genotype == "KO", "ko", "ctrl"),
    body_g = records[["BW (g)"]][batch1], liver_g = records[["LW (g)"]][batch1])
}

phenotype_organ_weight_panel <- function(path, key_path = NULL) {
  records <- cohort_csv(path)
  msp_require(records, c("Label", "Sex", "Genotype", "BW (g)", "LW (g)"))
  stopifnot(!anyNA(records[c("Label", "Sex", "Genotype")]), all(records$Sex %in% c("f", "m")),
    all(records$Genotype %in% c("ctrl", "ko")))
  if (is.null(key_path)) {
    selected <- data.frame(collection_row = seq_len(nrow(records)), collection_label = records$Label,
      Sex = records$Sex, Genotype = records$Genotype, body_g = records[["BW (g)"]], liver_g = records[["LW (g)"]])
    expected <- c(13L, 13L, 14L, 13L)
  } else {
    selected <- phenotype_omics_subset(records, cohort_csv(key_path))
    expected <- c(8L, 8L, 7L, 9L)
  }
  animals <- data.frame(selected[setdiff(names(selected), c("Sex", "Genotype", "body_g", "liver_g"))],
    sex = factor(selected$Sex, levels = c("f", "m"), labels = c("Female", "Male")),
    genotype = factor(selected$Genotype, levels = c("ctrl", "ko"), labels = c("+/+", "+/\u2212")),
    body_g = selected$body_g, liver_g = selected$liver_g)
  stopifnot(identical(as.integer(table(animals$genotype, animals$sex)), expected),
    all(is.finite(animals$body_g) & animals$body_g > 0),
    all(is.finite(animals$liver_g) & animals$liver_g > 0 & animals$liver_g < animals$body_g))
  # Whole cohort only: a collection label can recur across records. Keep both measurements.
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

  # One strip across the page, a block per measure with the two sexes side by side in it: Figure S11A
  # has a row of the assembled page to itself.
  block <- function(name) {
    mine <- annot[annot$measure == name, ]
    ggplot2::ggplot(points[points$measure == name, ], ggplot2::aes(genotype, value)) +
      ggplot2::geom_boxplot(ggplot2::aes(fill = sex), width = .62, alpha = .8, linewidth = .25, outlier.shape = NA) +
      ggplot2::geom_point(size = .85, position = ggplot2::position_jitter(width = .11, height = 0, seed = 1)) +
      ggplot2::geom_segment(data = mine, ggplot2::aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
        linewidth = .25, inherit.aes = FALSE) +
      ggplot2::geom_text(data = mine, ggplot2::aes(x = 1.5, y = label_y, label = label),
        size = 6.5 / ggplot2::.pt, family = manuscript_panel_font, vjust = 0, inherit.aes = FALSE) +
      ggplot2::facet_wrap(~sex, nrow = 1, labeller = ggplot2::labeller(sex = strips)) +
      ggplot2::scale_fill_manual(values = c(Female = "#D54D48", Male = "#526FB1"), guide = "none") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.05, .15)), n.breaks = 4) +
      ggplot2::labs(x = expression(italic(Cyp2c38) ~ genotype), y = name) +
      msp_theme(7.5) +
      ggplot2::theme(strip.background = ggplot2::element_blank(), panel.spacing = grid::unit(1.4, "mm"))
  }
  plot <- patchwork::wrap_plots(lapply(unname(measures), block), nrow = 1)
  msp_panel(plot, list(points = points, wilcoxon = tests, collection_records = animals), 170, 48)
}

phenotype_cohort_panels <- function(input, panels, overrides = character()) {
  keys <- c(S11A = "organ-weights")
  defaults <- c("organ-weights" = "Organ-collection-database---both-batches.csv",
    "omics-key" = "cyp2c38ko_liver_samples.csv")
  # S11A shows the 32 omics mice; --omics-key=all restores the 53-record whole cohort.
  whole_cohort <- identical(unname(overrides["omics-key"]), "all")
  selected <- c(unname(keys[panels]), if (!whole_cohort) "omics-key")
  overrides <- overrides[names(overrides) %in% selected]
  paths <- cohort_paths(input, defaults[selected], overrides)
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  key_path <- if (whole_cohort) NULL else paths[["omics-key"]]
  render <- list(S11A = function(path) phenotype_organ_weight_panel(path, key_path))
  output <- stats::setNames(lapply(panels, function(panel) render[[panel]](paths[[keys[[panel]]]])), panels)
  list(panels = output,
    panel_sections = c(S11A = "03_gonadal_sex_biased_regulatory_circuitry"),
    provenance = provenance, panel_inputs = data.frame(panel = rep(panels, length(selected)), input = selected, path = unname(paths[selected])),
    title = "Cyp2c38 organ weights",
    description = c(
      if (whole_cohort) "Figure S11A (whole cohort) uses the 53 organ collection records and the within-sex genotype contrasts. Both rows sharing a collection label are retained." else
        "Figure S11A uses the 32 omics mice of the CSB327 sample key (batch-1 organ records; genotypes from the key) and the within-sex genotype contrasts."))
}
