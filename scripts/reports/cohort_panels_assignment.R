# Figure S14B and Table S23 from the executed B1 assignment comparison.
assignment_comparison_summary <- function(data) {
  data |>
    dplyr::mutate(same_sign = sign(t_original) == sign(t_alternate),
      two_marker_sig = fdr_original < .05, score_sig = fdr_alternate < .05,
      either_sig = two_marker_sig | score_sig) |>
    dplyr::group_by(contrast) |>
    dplyr::summarise(n_genes = dplyr::n(), r_t = stats::cor(t_original, t_alternate),
      sign_agreement_all = mean(same_sign), n_sig_either = sum(either_sig),
      sign_agreement_sig = mean(same_sign[either_sig]), n_sig_two_marker = sum(two_marker_sig),
      n_sig_score = sum(score_sig), n_sig_both = sum(two_marker_sig & score_sig), .groups = "drop") |>
    as.data.frame()
}

assignment_comparison_panel <- function(data, summary) {
  facets <- c(zonation = "Zonation\n(PP vs PC)", Testes_vs_Ovaries = "Sex, hepatocyte\npseudobulk",
    Testes_vs_Ovaries_in_PC = "Sex, within\npericentral", Testes_vs_Ovaries_in_PP = "Sex, within\nperiportal")
  displayed <- data[data$contrast %in% names(facets), ]
  displayed$facet <- factor(facets[displayed$contrast], levels = unname(facets))
  annotations <- summary[match(names(facets), summary$contrast), ]
  annotations$facet <- factor(facets[annotations$contrast], levels = unname(facets))
  annotations$label <- sprintf("r = %.3f\n%.1f%% sign agreement\n%.1f%% among BH hits\n(n = %s)",
    annotations$r_t, 100 * annotations$sign_agreement_all, 100 * annotations$sign_agreement_sig,
    format(annotations$n_sig_either, big.mark = ",", trim = TRUE))
  # Put both axes on the same range within each contrast, including annotation headroom.
  limits <- displayed |>
    dplyr::group_by(facet) |>
    dplyr::summarise(lo = min(t_original, t_alternate), hi = max(t_original, t_alternate), .groups = "drop") |>
    dplyr::mutate(top = hi + .36 * (hi - lo))
  bounds <- rbind(transform(limits, t_original = lo, t_alternate = lo),
    transform(limits, t_original = top, t_alternate = top))
  plot <- ggplot2::ggplot(displayed, ggplot2::aes(t_original, t_alternate)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = .2) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey75", linewidth = .2) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey45", linetype = "dashed", linewidth = .25) +
    ggplot2::geom_point(size = .16, alpha = .25, stroke = 0) +
    ggplot2::geom_blank(data = bounds) +
    ggplot2::geom_text(data = annotations, ggplot2::aes(x = -Inf, y = Inf, label = label),
      inherit.aes = FALSE, hjust = -.04, vjust = 1.12, size = 6.2 / ggplot2::.pt,
      family = manuscript_panel_font, lineheight = .95) +
    ggplot2::facet_wrap(~ facet, nrow = 1, scales = "free") +
    ggplot2::scale_x_continuous(n.breaks = 4) +
    ggplot2::scale_y_continuous(n.breaks = 4) +
    ggplot2::labs(x = expression(italic(t) * ", two-marker assignment (" * italic("Cyp2e1") *
      "/" * italic("Cyp2f2") * ")"), y = expression(italic(t) * ", score-based assignment")) +
    msp_theme(8) +
    ggplot2::theme(strip.background = ggplot2::element_blank(), panel.spacing = grid::unit(2.5, "mm"),
      aspect.ratio = 1, strip.text = ggplot2::element_text(size = 7.5))
  msp_panel(plot, list(points = displayed, statistics = summary), 156, 56)
}

assignment_cohort_panels <- function(input, panels, overrides = character()) {
  files <- c("per-gene" = file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
    "zonation_assignment_comparison/fcg/B1_per_gene_tstats.csv.gz"),
    summary = "results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS23_summary.csv")
  files[names(overrides)] <- overrides
  paths <- cohort_paths(input, character(), files)
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  data <- cohort_csv(paths[["per-gene"]])
  numeric_fields <- c("t_original", "t_alternate", "fdr_original", "fdr_alternate")
  msp_require(data, numeric_fields, c("gene", "contrast"))
  stopifnot(all(is.finite(as.matrix(data[numeric_fields]))),
    all(data$fdr_original >= 0 & data$fdr_original <= 1),
    all(data$fdr_alternate >= 0 & data$fdr_alternate <= 1))
  summary <- assignment_comparison_summary(data)
  reference <- cohort_csv(paths[["summary"]])
  msp_require(reference, names(summary), "contrast")
  stopifnot(setequal(summary$contrast, reference$contrast))
  reference <- reference[match(summary$contrast, reference$contrast), names(summary)]
  rownames(reference) <- NULL
  if (!isTRUE(all.equal(summary, reference, tolerance = 1e-10))) {
    stop("Recomputed assignment comparison differs from the supplied Table S23 summary.", call. = FALSE)
  }
  message("Verified ", nrow(data), " gene–contrast rows across ", nrow(summary), " contrasts against Table S23.")
  list(panels = list(S14B = assignment_comparison_panel(data, summary)),
    tables = list(TableS23_per_gene_t = data, TableS23_summary = summary), provenance = provenance,
    panel_inputs = data.frame(panel = panels, input = names(paths), path = unname(paths)),
    section = "04_pericentral_and_periportal_hepatocyte_bias", title = "Score-based and two-marker assignments",
    description = c("Recomputes Pearson correlations, sign agreement and BH hit counts from the executed B1 fit exports.",
      "Figure S14B displays four contrasts. Table S23 includes all seven and the per-gene fitted statistics."))
}
