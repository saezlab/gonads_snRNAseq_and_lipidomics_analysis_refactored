# P14 hepatocyte comparison against count-based FCG and vehicle GDX fits.
p14_adult_reference <- function(fcg, gdx) {
  fgonad <- factor(fcg$metadata$gonadal_type, levels = c("Ovaries", "Testes"))
  ggroup <- factor(gsub("-", "_", gdx$metadata$group), levels = c("f_g_v", "f_s_v", "m_g_v", "m_s_v"))
  stopifnot(ncol(fcg$counts) == 43L, ncol(gdx$counts) == 22L,
    identical(as.integer(table(fgonad)), c(21L, 22L)), identical(as.integer(table(ggroup)), c(5L, 6L, 5L, 6L)))
  design <- stats::model.matrix(~ fgonad)
  full <- followup_voom(fcg$counts, fgonad, design)
  adult <- followup_fit_table(limma::eBayes(full), "fgonadTestes")
  design <- followup_cell_design(ggroup)
  coef <- limma::makeContrasts(gdx = m_g_v - m_s_v, levels = design)
  surgery <- limma::eBayes(limma::contrasts.fit(followup_voom(gdx$counts, ggroup, design), coef))
  gdx_fit <- followup_fit_table(surgery, "gdx")
  adult <- data.frame(gene = adult$gene, fcg_t = adult$t, fcg_fdr = adult$adj.P.Val, adult_logFC = adult$logFC,
    gdx_t = gdx_fit$t[match(adult$gene, gdx_fit$gene)])
  adult$sex_biased <- adult$fcg_fdr < .05
  eligible <- adult$sex_biased & !is.na(adult$gdx_t)
  adult$gonad_dependent <- eligible & sign(adult$gdx_t) != sign(adult$fcg_t)
  cutoff <- stats::quantile(abs(adult$fcg_t[eligible]), .75)
  top <- eligible & abs(adult$fcg_t) >= cutoff
  adult$top_quartile <- top & adult$gonad_dependent
  check <- data.frame(selection = c("Matched FCG sex-biased", "Top adult |t| quartile"),
    n_tested = c(sum(eligible), sum(top)), n_gdx_reversed = c(sum(adult$gonad_dependent), sum(adult$top_quartile)),
    james_n_tested = c(3932L, 983L), james_n_gdx_reversed = c(3279L, 921L))
  check$matches_james <- check$n_tested == check$james_n_tested & check$n_gdx_reversed == check$james_n_gdx_reversed
  print(check, row.names = FALSE)
  if (!all(check$matches_james)) warning("Adult reversal counts differ from James's recorded check; both are stored in the run.", call. = FALSE)
  list(features = adult, check = check)
}

p14_fit <- function(input) {
  sex <- factor(input$metadata$sex, levels = c("female", "male"))
  stopifnot(ncol(input$counts) == 6L, !anyNA(sex), all(table(sex) == 3L))
  design <- stats::model.matrix(~ sex)
  term <- "sexmale"
  fit <- limma::eBayes(followup_voom(input$counts, sex, design))
  tt <- followup_fit_table(fit, term)
  stopifnot(identical(tt$gene, rownames(fit$coefficients)))
  se <- sqrt(fit$s2.post) * fit$stdev.unscaled[, term]
  margin <- stats::qt(.975, fit$df.total) * se
  data.frame(gene = tt$gene, p14_logFC = tt$logFC, p14_t = tt$t, p14_fdr = tt$adj.P.Val, p14_p = tt$P.Value,
    p14_se = se, ci_lo = tt$logFC - margin, ci_hi = tt$logFC + margin,
    min_detectable_logFC = margin, row.names = NULL)
}

p14_comparison <- function(adult, p14) {
  matched <- merge(adult, p14, by = "gene", sort = FALSE)
  matched$agrees <- sign(matched$p14_t) == sign(matched$fcg_t)
  eligible <- matched$gonad_dependent
  matched$adult_exceeds_nominal_threshold <- NA
  matched$ci_excludes_adult <- NA
  matched$adult_exceeds_nominal_threshold[eligible] <- with(matched[eligible, ], abs(adult_logFC) >= min_detectable_logFC)
  matched$ci_excludes_adult[eligible] <- with(matched[eligible, ], adult_logFC < ci_lo | adult_logFC > ci_hi)
  sets <- list(all = rep(TRUE, nrow(matched)), adult_sex_biased = matched$sex_biased,
    gonad_dependent = eligible, top_quartile = matched$top_quartile)
  summary <- dplyr::bind_rows(lapply(sets, function(keep) {
    r <- matched[keep, ]
    n <- nrow(r)
    stopifnot(n > 1L)
    data.frame(n_genes = n, pct_same_direction = 100 * mean(r$agrees),
      binomial_p = stats::binom.test(sum(r$agrees), n, .5)$p.value,
      spearman_rho = stats::cor(r$fcg_t, r$p14_t, method = "spearman"),
      n_p14_bh_q_lt_05 = sum(r$p14_fdr < .05))
  }), .id = "set")
  control_ids <- c("Xist", "Ddx3y", "Uty", "Kdm5d", "Eif2s3y")
  controls <- merge(data.frame(gene = control_ids), p14, by = "gene", all.x = TRUE, sort = FALSE)
  controls$detected <- !is.na(controls$p14_logFC)
  controls$adult_logFC <- adult$adult_logFC[match(controls$gene, adult$gene)]
  controls$adult_fdr <- adult$fcg_fdr[match(controls$gene, adult$gene)]
  list(features = matched, summary = summary, controls = controls)
}

p14_interval_summary <- function(features) {
  genes <- features[features$gonad_dependent, , drop = FALSE]
  msp_require(genes, c("adult_logFC", "adult_exceeds_nominal_threshold", "ci_excludes_adult"), "gene")
  stopifnot(all(is.finite(genes$adult_logFC)), !anyNA(genes$adult_exceeds_nominal_threshold),
    !anyNA(genes$ci_excludes_adult))
  genes <- genes[order(-abs(genes$adult_logFC), genes$gene), , drop = FALSE]
  n <- nrow(genes)
  labels <- c("Top 10%", "10–25%", "25–50%", "Bottom 50%")
  sizes <- diff(c(0L, n %/% 10L, n %/% 4L, n %/% 2L, n))
  bands <- factor(rep(labels, sizes), levels = labels)
  summary <- dplyr::summarise(dplyr::group_by(dplyr::mutate(genes, band = bands), band, .drop = FALSE),
    n_genes = dplyr::n(),
    n_meeting_threshold = sum(adult_exceeds_nominal_threshold),
    n_ci_excludes_adult = sum(adult_exceeds_nominal_threshold & ci_excludes_adult),
    .groups = "drop")
  summary$pct_meeting_threshold <- with(summary, 100 * n_meeting_threshold / replace(n_genes, n_genes == 0, NA))
  summary$pct_ci_excludes_adult <- with(summary,
    100 * n_ci_excludes_adult / replace(n_meeting_threshold, n_meeting_threshold == 0, NA))
  summary
}

p14_adult_panel <- function(comparison) {
  big <- comparison$features[comparison$features$gonad_dependent & abs(comparison$features$adult_logFC) >= 1, ]
  controls <- comparison$controls[is.finite(comparison$controls$adult_logFC) & comparison$controls$detected, ]
  stopifnot(nrow(big) > 0L, nrow(controls) > 0L)
  big$direction <- ifelse(big$adult_logFC > 0, "Testes", "Ovaries")
  lim <- 1.13 * max(abs(c(big$adult_logFC, big$p14_logFC, controls$adult_logFC, controls$p14_logFC)))
  plot <- ggplot2::ggplot(big, ggplot2::aes(adult_logFC, p14_logFC)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .26, colour = "grey65") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .26, colour = "grey65") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .3, colour = "grey55") +
    ggplot2::geom_point(ggplot2::aes(colour = direction), alpha = .55, size = .8) +
    ggplot2::geom_point(data = controls, shape = 21, size = 2, fill = "#F0C808", colour = "black", stroke = .3) +
    msp_labels(controls, ggplot2::aes(label = gene), italic = TRUE) +
    ggplot2::scale_colour_manual(values = get_color_palette("gonadal"), name = "Adult bias") +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    ggplot2::labs(x = expression("Adult gonadal log"[2] * " fold change (testes − ovaries)"),
      y = expression("P14 log"[2] * " fold change (male − female)")) +
    msp_theme() + ggplot2::theme(legend.position = "top")
  msp_panel(plot, list(gonad_dependent = big, sex_chromosome_controls = controls), 113, 96)
}

p14_interval_panel <- function(summary) {
  points <- summary[is.finite(summary$pct_ci_excludes_adult), , drop = FALSE]
  points$label <- sprintf("%.0f%%\n(%.0f%% met threshold)", points$pct_ci_excludes_adult, points$pct_meeting_threshold)
  plot <- ggplot2::ggplot(points, ggplot2::aes(band, pct_ci_excludes_adult)) +
    ggplot2::geom_col(fill = "grey35", width = .68) +
    ggplot2::geom_text(ggplot2::aes(label = label), vjust = -.27, lineheight = .92,
      family = manuscript_panel_font, size = 6.7 / ggplot2::.pt) +
    ggplot2::scale_x_discrete(drop = FALSE, expand = ggplot2::expansion(add = .65)) +
    ggplot2::scale_y_continuous(breaks = c(0, 50, 100), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_cartesian(ylim = c(0, 125)) +
    ggplot2::labs(x = expression("Rank by absolute adult log"[2] * " fold change"),
      y = "P14 interval excludes\nthe adult estimate (%)") +
    msp_theme()
  msp_panel(plot, summary, 104, 66)
}

p14_cohort_panels <- function(input, panels, overrides = character()) {
  paths <- c(p14 = file.path(input, "p14_pseudobulks.rds"),
    fcg = "data/RNA/fcg_pseudobulks.rds", gdx = "data/RNA/gdx_pseudobulks.rds")
  paths[names(overrides)] <- overrides
  paths <- cohort_paths(".", character(), paths)
  provenance <- analysis_provenance(paths)
  adult <- p14_adult_reference(followup_hepatocyte_counts(paths[["fcg"]]), followup_hepatocyte_counts(paths[["gdx"]]))
  p14 <- followup_hepatocyte_counts(paths[["p14"]])
  fit <- p14_fit(p14)
  comparison <- p14_comparison(adult$features, fit)
  interval <- p14_interval_summary(comparison$features)
  plots <- list()
  if ("S8A" %in% panels) plots$S8A <- p14_adult_panel(comparison)
  if ("S8B" %in% panels) plots$S8B <- p14_interval_panel(interval)
  list(panels = plots, provenance = provenance,
    tables = list(TableS9_p14_gonad_dependent_sex_bias = comparison$features,
      TableS9_interval_exclusion_by_adult_effect = interval,
      TableS9_direction_agreement = comparison$summary, TableS9_positive_control = comparison$controls,
      TableS9_adult_reversal_check = adult$check, TableS9_all_P14_genes = fit),
    title = "P14 hepatocyte gene expression", section = "02_gonadal_sex_and_hepatocyte_gene_expression",
    description = c("S8A compares adult and P14 effects and labels five sex-chromosome markers.",
      "S8B uses the four adult effect-size rank bands in Table S9 and reports interval exclusion among genes meeting the nominal P14 threshold."))
}
