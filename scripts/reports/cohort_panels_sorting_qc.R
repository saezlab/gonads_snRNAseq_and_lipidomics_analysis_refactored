# Figure S21C from the executed TFN29 fit and paired metabolite measurements.
sorted_qc_facs_reference <- function(path) {
  input <- cohort_csv(path)
  msp_require(input, "external_gene_name", "ens_name")
  columns <- grep("^m[1-5]_[1-8]_cpm$", names(input), value = TRUE)
  mouse <- sub("_.*$", "", columns)
  gate <- as.integer(sub("^m[1-5]_([1-8])_cpm$", "\\1", columns))
  data <- as.matrix(input[columns])
  stopifnot(length(columns) == 40L, all(table(mouse, gate) == 1L), all(is.finite(data) & data >= 0))
  effects <- vapply(unique(mouse), function(id) {
    pc <- rowMeans(data[, mouse == id & gate <= 4L, drop = FALSE])
    pp <- rowMeans(data[, mouse == id & gate >= 5L, drop = FALSE])
    log2((pc + 1) / (pp + 1))
  }, numeric(nrow(data)))
  reference <- data.frame(gene_id = input$ens_name, ref_lfc = rowMeans(effects), ref_cpm = rowMeans(data))
  stopifnot(reference$ref_lfc[match("Glul", input$external_gene_name)] > 1,
    reference$ref_lfc[match("Cyp2f2", input$external_gene_name)] < -1)
  reference
}

sorted_qc_rna_sources <- function(paths) {
  rna <- cohort_csv(paths[["sorted-rna"]])
  fields <- c("logFC", "t", "P.Value", "adj.P.Val")
  msp_require(rna, c("gene_name", fields, "ref_lfc", "ref_cpm", "zonation_marker"), "gene_id")
  stopifnot(all(is.finite(as.matrix(rna[fields]))), all(rna$adj.P.Val >= 0 & rna$adj.P.Val <= 1),
    identical(is.na(rna$ref_lfc), is.na(rna$ref_cpm)))
  markers <- cohort_csv(paths[["zone-markers"]])
  msp_require(markers, "Zonation status", "Gene name")
  expected <- markers[["Zonation status"]][match(rna$gene_name, markers[["Gene name"]])]
  stopifnot(identical(rna$zonation_marker, expected))
  if (!is.null(paths[["facs-cpm"]])) {
    reference <- sorted_qc_facs_reference(paths[["facs-cpm"]])
    match <- match(rna$gene_id, reference$gene_id)
    stopifnot(isTRUE(all.equal(rna$ref_lfc, reference$ref_lfc[match], tolerance = 1e-10)),
      isTRUE(all.equal(rna$ref_cpm, reference$ref_cpm[match], tolerance = 1e-10)))
    message("Recomputed Ben-Moshe effects match the FACS columns of the TFN29 export.")
  }
  rna
}

sorted_qc_check_metabolite_fits <- function(fits, path) {
  key <- c("normalisation", "compartment", "metabolite")
  current <- fits |>
    dplyr::transmute(normalisation, compartment = zone, metabolite = feature, class, qc_cv = round(qc_cv, 3L),
      logFC_male_vs_female = logFC, t, P.Value, adj.P.Val)
  reference <- cohort_csv(path)
  msp_require(reference, names(current), key)
  stopifnot(nrow(current) == nrow(reference))
  reference <- dplyr::left_join(current[key], reference, by = key, relationship = "one-to-one")[names(current)]
  stopifnot(isTRUE(all.equal(current, reference, tolerance = 1e-10)))
  message("Verified all ", nrow(current), " within-zone metabolite fits against the handoff.")
}

sorted_qc_panel <- function(metabolites, paths) {
  rna <- sorted_qc_rna_sources(paths)
  if (!is.null(paths[["metabolite-reference"]])) {
    sorted_qc_check_metabolite_fits(metabolites$metabolite_sex_fits, paths[["metabolite-reference"]])
  }
  zones <- c("Pericentral", "Periportal")
  markers <- rna[rna$zonation_marker %in% zones & rna$gene_name != "Cdh1", ]
  markers$zone <- factor(markers$zonation_marker, levels = zones)
  markers$significant <- markers$adj.P.Val < .05
  markers$expected_direction <- sign(markers$logFC) == ifelse(markers$zone == "Pericentral", 1, -1)
  marker_summary <- markers |>
    dplyr::group_by(zone) |>
    dplyr::summarise(n_markers = dplyr::n(), n_expected = sum(expected_direction),
      n_expected_bh = sum(expected_direction & significant), n_opposite_bh = sum(!expected_direction & significant),
      .groups = "drop")
  labels <- c("Glul", "Cyp2e1", "Oat", "Axin2", "Cyp2f2", "Hal", "Sds", "Pck1")
  markers$label <- ifelse(markers$gene_name %in% labels, markers$gene_name, "")
  jiggle <- ggplot2::position_jitter(width = .15, height = 0, seed = 1)
  zone_colours <- c(Pericentral = "#2a9d8f", Periportal = "#9b5de5")
  theme <- msp_theme(7.5) + ggplot2::theme(plot.title = ggplot2::element_text(size = 8.5, hjust = .5))
  marker_plot <- ggplot2::ggplot(markers, ggplot2::aes(zone, logFC, colour = zone)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey62", linewidth = .25) +
    ggplot2::geom_point(ggplot2::aes(shape = significant), position = jiggle, size = 1.25, stroke = .38) +
    ggrepel::geom_text_repel(ggplot2::aes(label = label), position = jiggle, seed = 1,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font, fontface = "italic", colour = "black",
      min.segment.length = 0, segment.size = .2, box.padding = .15, max.overlaps = Inf) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
    ggplot2::scale_colour_manual(values = zone_colours, guide = "none") +
    ggplot2::scale_x_discrete(labels = c("Pericentral\nmarkers", "Periportal\nmarkers")) +
    ggplot2::labs(x = NULL, y = "log2 PC / PP", title = sprintf("Marker genes (%d)", nrow(markers))) +
    theme + ggplot2::theme(axis.ticks.x = ggplot2::element_blank())

  facs <- rna[!is.na(rna$ref_lfc), ]
  stopifnot(all(is.finite(facs$ref_lfc) & is.finite(facs$ref_cpm) & facs$ref_cpm >= 0))
  facs$zonated <- abs(facs$ref_lfc) >= 1 & facs$ref_cpm >= 10
  facs$group <- ifelse(!facs$zonated, "other", ifelse(facs$ref_lfc > 0, "Pericentral", "Periportal"))
  facs <- facs[order(facs$zonated), ]
  zonated <- facs[facs$zonated, ]
  benchmark <- data.frame(matched_genes = nrow(facs), zonated_genes = nrow(zonated),
    same_direction_pct = 100 * mean(sign(zonated$logFC) == sign(zonated$ref_lfc)),
    rho = stats::cor(zonated$logFC, zonated$ref_lfc, method = "spearman"),
    slope = unname(stats::coef(stats::lm(logFC ~ 0 + ref_lfc, data = zonated))))
  annotation <- sprintf("%d zonated genes\n%.1f%% same direction\n\u03c1 = %.2f, slope = %.2f",
    benchmark$zonated_genes, benchmark$same_direction_pct, benchmark$rho, benchmark$slope)
  facs_plot <- ggplot2::ggplot(facs, ggplot2::aes(ref_lfc, logFC, colour = group)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = .2) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = .2) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55", linewidth = .25) +
    ggplot2::geom_point(size = .38, stroke = 0) +
    ggplot2::geom_abline(slope = benchmark$slope, intercept = 0, linewidth = .36) +
    ggplot2::annotate("text", x = -Inf, y = Inf, label = annotation, hjust = -.08, vjust = 1.18, lineheight = 1,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::scale_colour_manual(values = c(other = "grey81", zone_colours), guide = "none") +
    ggplot2::labs(x = "FACS log2 PC / PP", y = "Sorted log2 PC / PP",
      title = "FACS benchmark (Ben-Moshe et al.)") + theme

  shown <- c("Glutamine", "Cholic acid", "Taurocholic acid")
  pairs <- metabolites$metabolite_pairs[metabolites$metabolite_pairs$feature %in% shown, ] |>
    tidyr::pivot_longer(-feature, names_to = "mouse", values_to = "logFC") |>
    dplyr::mutate(feature = factor(feature, levels = shown),
      sex = ifelse(as.integer(sub("^M", "", mouse)) <= 5L, "Male", "Female"))
  effects <- metabolites$metabolite_check[match(shown, metabolites$metabolite_check$feature), ]
  effects$feature <- factor(effects$feature, levels = shown)
  effects$label_y <- max(pairs$logFC) + .10 * diff(range(pairs$logFC))
  effects$label <- paste0(effects$n_PC_higher, "/", length(unique(pairs$mouse)))
  palette <- get_color_palette("gonadal")
  # The sexes are named in their colours in the empty space over glutamine; a legend below cost the panel 8 mm.
  sexes <- data.frame(sex = c("Female", "Male"), y = c(4.6, 3.95))
  stopifnot("A glutamine point reaches the sex names of S21C" = max(pairs$logFC[pairs$feature == "Glutamine"]) < 3)
  metabolite_plot <- ggplot2::ggplot(pairs, ggplot2::aes(feature, logFC)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey62", linewidth = .25) +
    ggplot2::geom_crossbar(data = effects,
      ggplot2::aes(y = median_log2_PC_vs_PP, ymin = median_log2_PC_vs_PP, ymax = median_log2_PC_vs_PP),
      width = .53, linewidth = .27) +
    ggplot2::geom_point(ggplot2::aes(colour = sex),
      position = ggplot2::position_jitter(width = .13, height = 0, seed = 1), size = 1.2) +
    ggplot2::geom_text(data = effects, ggplot2::aes(y = label_y, label = label), size = 7 / ggplot2::.pt,
      family = manuscript_panel_font) +
    ggplot2::geom_text(data = sexes, ggplot2::aes(x = 1, y = y, label = sex, colour = sex), size = 7 / ggplot2::.pt,
      family = manuscript_panel_font) +
    ggplot2::scale_x_discrete(labels = c("Glutamine", "Cholic\nacid", "Taurocholic\nacid")) +
    ggplot2::scale_colour_manual(values = c(Female = palette[["Ovaries"]], Male = palette[["Testes"]]), name = NULL) +
    ggplot2::labs(x = NULL, y = "log2 PC / PP", title = "Zonal metabolites") +
    theme + ggplot2::theme(legend.position = "none", axis.ticks.x = ggplot2::element_blank())

  message("S21C: ", nrow(markers), " zonation markers and ", benchmark$zonated_genes,
    " clearly zonated FACS matches.")
  plot <- patchwork::wrap_plots(marker_plot, facs_plot, metabolite_plot, nrow = 1, widths = c(1, 1.32, 1.17)) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin()))  # each plot has its own margin
  msp_panel(plot, c(list(rna_fits = rna, markers = markers, marker_summary = marker_summary,
    facs_points = facs, facs_summary = benchmark, plotted_metabolites = pairs), metabolites), 174, 56)
}
