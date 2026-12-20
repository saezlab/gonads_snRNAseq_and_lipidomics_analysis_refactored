# Figure 1J–K and S3A from the rebuilt human plasma lipid comparison.
suppressPackageStartupMessages(source("scripts/core/beyene_plasma_lipidomics.R", local = TRUE))

plasma_scatter_data <- function(matched, contrast, supplementary = FALSE) {
  points <- data.frame(lipid = matched$lipid, fcg_log2FC = matched$fcg_log2FC,
    human_log2FC = matched[[paste0("human_", contrast, "_log2")]],
    agree = matched[[paste0("agree_", contrast)]], contrast = contrast)
  points$direction <- ifelse(points$agree & points$fcg_log2FC != 0,
    ifelse(points$fcg_log2FC > 0, "positive", "negative"), "discordant")
  # Retain the original S3A test for untied ranks and the Figure 1J asymptotic test.
  use_as89 <- supplementary && !anyDuplicated(points$fcg_log2FC) && !anyDuplicated(points$human_log2FC)
  test <- stats::cor.test(points$fcg_log2FC, points$human_log2FC, method = "spearman", exact = use_as89)
  list(points = points, statistics = data.frame(contrast = contrast, n = nrow(points), rho = unname(test$estimate),
    p_spearman = test$p.value, spearman_p_method = if (use_as89) "AS89" else "asymptotic_t",
    n_agree = sum(points$agree), agree_pct = 100 * mean(points$agree)))
}

plasma_scatter_plot <- function(data, palette, supplementary = FALSE) {
  stats <- data$statistics
  meno <- stats$contrast == "meno"
  # Bold-keyword, two-line axis titles and dashed zero lines follow first-submission Figure 1C-D.
  y <- if (meno) msp_axis_title("Human plasma", "menopause effect (log2FC)", TRUE) else
    msp_axis_title("Human plasma", "sex bias (log2FC)", TRUE)
  title <- if (meno) "Menopause (ages 40–60)" else "Human sex"
  annotation <- if (supplementary) {
    p <- if (stats$p_spearman < .001) "p < 0.001" else sprintf("p = %.2g", stats$p_spearman)
    sprintf("n = %d, ρ = %.2f\n%s, %.0f%% agree", stats$n, stats$rho, p, stats$agree_pct)
  } else {
    sprintf("ρ = %.2f\n%.0f%% agree", stats$rho, stats$agree_pct)
  }
  ggplot2::ggplot(data$points, ggplot2::aes(fcg_log2FC, human_log2FC)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = .75, stroke = 0, alpha = .9) +
    ggplot2::annotate("text", label = annotation, x = -Inf, y = Inf, hjust = -.06, vjust = 1.12,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = c(palette, discordant = "grey73"), guide = "none") +
    ggplot2::scale_x_continuous(n.breaks = 4) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_extended(n = 4),
      expand = ggplot2::expansion(mult = c(.05, if (supplementary) .44 else .26))) +
    ggplot2::labs(x = msp_axis_title("Mouse liver", "gonadal sex bias (log2FC)", TRUE), y = y,
      title = if (supplementary) title) +
    msp_theme(if (supplementary) 7 else 7.5) + msp_markdown_titles() +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 8, hjust = .5))
}

plasma_sm_panel <- function(matched, palette, supplementary = FALSE) {
  species <- matched[matched$class == "SM", c("lipid", "fcg_log2FC", "human_sex_log2", "human_meno_log2")]
  species$n_acyl <- as.integer(sub("^SM ([0-9]+):.*$", "\\1", species$lipid)) - 18L
  stopifnot(nrow(species) == 21L, all(species$n_acyl %in% 14:25))
  contrasts <- c(mouse = "Mouse liver\nTestes / ovaries", sex = "Human plasma\nmen / women",
    meno = "Human plasma\npost / pre")
  if (supplementary) {
    species <- species[grepl("^SM [0-9]+:1;O2$", species$lipid), ]
  } else {
    contrasts <- contrasts[c("mouse", "sex")]
  }
  chain <- dplyr::transmute(species, n_acyl, mouse = fcg_log2FC, sex = human_sex_log2, meno = human_meno_log2) |>
    tidyr::pivot_longer(cols = dplyr::all_of(names(contrasts)), names_to = "contrast", values_to = "log2FC") |>
    dplyr::group_by(contrast, n_acyl) |>
    dplyr::summarise(log2FC = mean(log2FC), matched_compositions = dplyr::n(), .groups = "drop") |>
    dplyr::mutate(contrast = factor(contrast, levels = names(contrasts)),
      highlighted = n_acyl == ifelse(contrast == "mouse", 22L, 24L))
  band <- chain[chain$highlighted, ]
  stopifnot(nrow(band) == length(contrasts), all(band$log2FC > 0))
  plot <- ggplot2::ggplot(chain, ggplot2::aes(n_acyl, log2FC)) +
    ggplot2::geom_rect(data = band, ggplot2::aes(xmin = n_acyl - .5, xmax = n_acyl + .5, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE, fill = "grey90") +
    ggplot2::geom_col(ggplot2::aes(fill = ifelse(log2FC > 0, "positive", "negative")), width = .75) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25) +
    ggplot2::facet_wrap(~contrast, ncol = 1, scales = "free_y", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = if (supplementary) seq(14, 24, 2) else c(14, 18, 22)) +
    ggplot2::scale_y_continuous(n.breaks = 3) +
    ggplot2::labs(x = "N-acyl carbons", y = if (supplementary) "log2 ratio" else msp_axis_title("SM", "log2 ratio"),
      title = if (supplementary) "SM chain length") +
    msp_theme(if (supplementary) 7 else 8) +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7, colour = "black", lineheight = .95),
      plot.title = ggplot2::element_text(size = 8, hjust = .5), panel.spacing = grid::unit(2, "mm"))
  if (!supplementary) species$human_meno_log2 <- NULL
  msp_panel(plot, list(sm_species = species, sm_chain_summary = chain), if (supplementary) 39 else 68, 66)  # 1K widened when 1J was dropped
}

# Figure 1J (the class panel, 1L before 20 December 2026) shows the class means only; the per-class n
# and direction agreement stay in its source data.
# Figure S3A keeps them as a text block beside the bars (agreement = TRUE).
plasma_class_panel <- function(matched, palette, agreement_text = TRUE) {
  classes <- matched |>
    dplyr::group_by(class) |>
    dplyr::summarise(n = dplyr::n(), mouse_pct = 100 * (2^mean(fcg_log2FC) - 1),
      sex_pct = 100 * (2^mean(human_sex_log2) - 1), meno_pct = 100 * (2^mean(human_meno_log2) - 1),
      n_agree_sex = sum(agree_sex), n_agree_meno = sum(agree_meno),
      agree_sex_pct = 100 * mean(agree_sex), agree_meno_pct = 100 * mean(agree_meno), .groups = "drop") |>
    dplyr::arrange(mouse_pct)
  contrast_labels <- c(mouse_pct = "Mouse liver\nTestes /\novaries", sex_pct = "Human\nplasma\nmen / women",
    meno_pct = "Human\nplasma\npost / pre")
  effects <- classes |>
    tidyr::pivot_longer(cols = dplyr::all_of(names(contrast_labels)), names_to = "contrast", values_to = "percent") |>
    dplyr::mutate(class = factor(class, levels = classes$class), contrast = factor(contrast, levels = names(contrast_labels)))
  agreement <- dplyr::mutate(classes, class = factor(class, levels = classes$class),
    heading = "n    Agree (%)\n      Sex | Meno\n ")

  theme <- msp_theme(7) + ggplot2::theme(axis.text = ggplot2::element_text(size = 6.2),
    strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 6.5, lineheight = .95),
    panel.spacing.x = grid::unit(1.2, "mm"))
  means <- ggplot2::ggplot(effects, ggplot2::aes(percent, class)) +
    ggplot2::geom_col(ggplot2::aes(fill = ifelse(percent > 0, "positive", "negative")), width = .72) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25) +
    ggplot2::facet_grid(~contrast, scales = "free_x", labeller = ggplot2::as_labeller(contrast_labels)) +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 4)) +
    ggplot2::labs(x = "Mean difference (%)", y = NULL) + theme +
    ggplot2::theme(plot.margin = ggplot2::margin(2, .6, 2, 2, "mm"))
  concordance <- ggplot2::ggplot(agreement, ggplot2::aes(y = class)) +
    ggplot2::geom_text(ggplot2::aes(x = 0, label = sprintf("%d", n)), family = manuscript_panel_font,
      size = 6 / ggplot2::.pt) +
    ggplot2::geom_text(ggplot2::aes(x = 1, label = sprintf("%.0f | %.0f", agree_sex_pct, agree_meno_pct)),
      family = manuscript_panel_font, size = 6 / ggplot2::.pt) +
    ggplot2::facet_grid(~heading) +
    ggplot2::scale_x_continuous(limits = c(-.38, 1.67), breaks = 1, labels = "") +
    ggplot2::labs(x = " ", y = NULL) + theme +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(), plot.margin = ggplot2::margin(2, 2, 2, 0, "mm"))
  # The class panel: widened when the species scatter was dropped from the row (20 December 2026).
  if (!agreement_text) return(msp_panel(means, list(classes = classes), 99, 66))
  plot <- patchwork::wrap_plots(means, concordance, nrow = 1, widths = c(3, 1.1))
  msp_panel(plot, list(classes = classes), 78, 66)
}

plasma_cohort_panels <- function(input, panels, overrides = character()) {
  books <- c("sex-effects" = "journal.pbio.3000870.s024.xlsx", "figure-data" = "journal.pbio.3000870.s037.xlsx")
  paths <- c(cohort_paths(input, books, overrides), fcg_lipidome_inputs())
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(!any(dir.exists(paths)))
  dois <- c("sex-effects" = "https://doi.org/10.1371/journal.pbio.3000870.s024",
    "figure-data" = "https://doi.org/10.1371/journal.pbio.3000870.s037")
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes", source_url = unname(dois[names(paths)]))
  panel_inputs <- data.frame(panel = rep(panels, each = length(paths)),
    input = rep(names(paths), times = length(panels)), path = rep(unname(paths), times = length(panels)))

  human <- beyene_read_effects(paths[["sex-effects"]], paths[["figure-data"]])
  fcg <- fcg_lipidome_reference(paths)
  matched <- beyene_match_lipidomes(fcg$fit, human)
  message("Table S3b: ", nrow(matched), " matched sum compositions across ", length(unique(matched$class)), " classes.")
  result <- list(panels = list(), tables = list(TableS3b_human_plasma_lipidome_comparison = matched),
    provenance = provenance, panel_inputs = panel_inputs, section = "01_gonadal_sex_and_hepatic_lipid_homeostasis",
    title = "Mouse liver and human plasma lipidomics",
    description = sprintf(paste("Matches FCG liver Testes minus Ovaries to the published Beyene plasma lipid effects",
      "by class and sum composition. See [Beyene S5 Table](%s) and [Beyene S1 Data](%s) for the human effects."),
      dois[["sex-effects"]], dois[["figure-data"]]))
  colors <- get_color_palette("gonadal")
  palette <- c(positive = colors[["Testes"]], negative = colors[["Ovaries"]])
  if (any(c("1J", "S3A") %in% panels)) classes <- plasma_class_panel(matched, palette)
  # 20 December 2026: the species scatter was dropped from Figure 1 and the class panel
  # took its letter, so 1J is the class panel and 1K keeps its own. Figure S3A still
  # draws both scatters through plasma_scatter_data()/plasma_scatter_plot().
  if ("1J" %in% panels) result$panels[["1J"]] <- plasma_class_panel(matched, palette, agreement_text = FALSE)
  if ("1K" %in% panels) result$panels[["1K"]] <- plasma_sm_panel(matched, palette)
  if ("S3A" %in% panels) {
    sex <- plasma_scatter_data(matched, "sex", supplementary = TRUE)
    meno <- plasma_scatter_data(matched, "meno", supplementary = TRUE)
    sm <- plasma_sm_panel(matched, palette, supplementary = TRUE)
    scatters <- patchwork::wrap_plots(plasma_scatter_plot(sex, palette, TRUE),
      plasma_scatter_plot(meno, palette, TRUE), ncol = 1)
    plot <- patchwork::wrap_plots(scatters, sm$plot, classes$plot, nrow = 1, widths = c(46, 42, 92))
    audit <- cbind(fcg$audit, data.frame(beyene_measures = nrow(human), harmonized_measures = sum(!is.na(human$lipid)),
      matched_beyene_measures = sum(matched$n_beyene), matched_fcg_features = sum(matched$n_fcg_features)))
    result$panels[["S3A"]] <- msp_panel(plot, c(list(points = rbind(sex$points, meno$points),
      statistics = rbind(sex$statistics, meno$statistics)), sm$data, classes$data,
      list(fcg_roster = fcg$roster, match_audit = audit)), 180, 102)
  }
  result
}
