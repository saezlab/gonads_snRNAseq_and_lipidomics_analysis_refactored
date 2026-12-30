# Published Soares and Surma mouse liver comparison for Figure S2A and Table S3a.
suppressPackageStartupMessages(source("scripts/core/published_mouse_lipidomics.R", local = TRUE))

soares_figure5_bars <- function(path) {
  python <- Sys.getenv("FCG_PANEL_PYTHON", "python3")
  output <- tempfile("soares_fig5_", fileext = ".csv")
  on.exit(unlink(output), add = TRUE)
  log <- suppressWarnings(system2(python,
    shQuote(c("scripts/reports/digitize_soares_figure5.py", path, output)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(log, "status")) || !file.exists(output)) {
    stop("Soares Figure 5 needs the vector PDF and a Python interpreter with pdfplumber via FCG_PANEL_PYTHON.\n",
      paste(log, collapse = "\n"), call. = FALSE)
  }
  cohort_csv(output)
}

mouse_lipidome_panel <- function(table, bars, surma, fcg) {
  statistics <- table |>
    dplyr::group_by(dataset, level) |>
    dplyr::summarise(n = dplyr::n(), n_agree = sum(agree), agree_pct = 100 * mean(agree),
      r = stats::cor(fcg_log2FC, published_log2FC),
      p_r = stats::cor.test(fcg_log2FC, published_log2FC)$p.value,
      rho = stats::cor(fcg_log2FC, published_log2FC, method = "spearman"),
      .groups = "drop")
  points <- dplyr::mutate(table, direction = ifelse(agree & fcg_log2FC != 0,
    ifelse(fcg_log2FC > 0, "positive", "negative"), "discordant"))
  palette <- get_color_palette("gonadal")
  colors <- c(positive = palette[["Testes"]], negative = palette[["Ovaries"]], discordant = "grey65")
  plot_level <- function(kind, title) {
    plotted <- points[points$level == kind, ]
    stat <- statistics[statistics$level == kind, ]
    p <- ifelse(stat$p_r < .001, "p < 0.001", sprintf("p = %.2g", stat$p_r))
    labels <- stats::setNames(sprintf("%s\nn = %d, %.0f%% agree, r = %.2f (%s)",
      stat$dataset, stat$n, stat$agree_pct, stat$r, p), stat$dataset)
    plot <- ggplot2::ggplot(plotted, ggplot2::aes(fcg_log2FC, published_log2FC)) +
      ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey70") +
      ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey70") +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = .32) +
      ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1, stroke = 0, alpha = .9) +
      ggplot2::scale_colour_manual(values = colors, guide = "none") +
      ggplot2::scale_x_continuous(n.breaks = 4, expand = ggplot2::expansion(mult = .09)) +
      ggplot2::scale_y_continuous(n.breaks = 4, expand = ggplot2::expansion(mult = .09)) +
      ggplot2::facet_wrap(~dataset, ncol = 1, scales = "free", labeller = ggplot2::as_labeller(labels)) +
      ggplot2::labs(title = title, x = "FCG log2 fold change (Testes / Ovaries)",
        y = if (kind == "species") "Published log2 fold change (male / female)") +
      msp_theme(8) +
      ggplot2::theme(strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = 7, lineheight = 1, margin = ggplot2::margin(1, 1, 5, 1)),
        axis.text = ggplot2::element_text(size = 6.6),
        plot.title = ggplot2::element_text(size = 9, hjust = .5),
        panel.spacing = grid::unit(3, "mm"))
    if (kind == "class") {
      plot <- plot + msp_labels(plotted, ggplot2::aes(fcg_log2FC, published_log2FC, label = lipid),
        size = 5.9, colour = "grey25")
    }
    plot
  }
  plot <- patchwork::wrap_plots(plot_level("species", "Species level"), plot_level("class", "Class level"), nrow = 1)
  msp_panel(plot, list(points = points, statistics = statistics, soares_bars = bars,
    surma_roster = surma$roster, surma_species_fits = surma$species, surma_class_fits = surma$classes,
    fcg_roster = fcg$roster, fcg_fit_audit = fcg$audit), 176, 85)
}

mouse_cohort_panels <- function(input, panels, overrides = character()) {
  files <- c("soares-pdf" = "soares2017_nbm3761.pdf", "surma-data" = "41598_2021_98702_MOESM1_ESM.xlsx")
  paths <- c(cohort_paths(input, files, overrides), fcg_lipidome_inputs())
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(!any(dir.exists(paths)))
  sources <- c("soares-pdf" = paste0("https://infoscience.epfl.ch/server/api/core/bitstreams/",
    "b21fd14a-ffd2-4272-8e5d-af683e4ec44d/content"),
    "surma-data" = paste0("https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/",
      "MediaObjects/41598_2021_98702_MOESM1_ESM.xlsx"))
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes", source_url = unname(sources[names(paths)]))

  bars <- soares_figure5_bars(paths[["soares-pdf"]])
  surma <- surma_liver_effects(paths[["surma-data"]])
  fcg <- fcg_lipidome_reference(paths)
  table <- match_mouse_lipidomes(fcg, bars, surma)
  message("Table S3a: ", nrow(table), " rows from the Soares and Surma species- and class-level comparisons.")
  list(panels = list(S2A = mouse_lipidome_panel(table, bars, surma, fcg)),
    tables = list(TableS3a_published_lipidome_comparison = table),
    provenance = provenance, panel_inputs = data.frame(panel = panels, input = names(paths), path = unname(paths)),
    section = "01_gonadal_sex_and_hepatic_lipid_homeostasis", title = "Published mouse liver lipidome comparisons",
    description = paste("Compares the FCG Testes minus Ovaries lipid effects with vector-digitized means from",
      "[Soares Figure 5](https://doi.org/10.1002/nbm.3761) and refitted liver lipid effects from",
      "[Surma Supplementary Data 1](https://doi.org/10.1038/s41598-021-98702-5)."))
}
