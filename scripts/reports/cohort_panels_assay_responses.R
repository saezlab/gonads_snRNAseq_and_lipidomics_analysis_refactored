# Figure S10A uses one replicate block per six consecutive April library IDs
# and the explicit blocks in the CSB336 count header.
assay_april_blocked_counts <- function(input, sdrf_path = NULL) {
  samples <- colnames(input$counts)
  levels <- c("neg2", "cyp2b9", "cyp2c38", "cyp2d9", "sult3a1", "mtmr11")
  stopifnot(all(grepl("^AS-[0-9]+-LR-80048$", samples)))
  lane_ids <- as.integer(sub("^AS-([0-9]+)-.*$", "\\1", samples))
  stopifnot(identical(sort(lane_ids), seq.int(min(lane_ids), length.out = 24L, by = 2L)))
  well <- as.integer((lane_ids - min(lane_ids)) / 2) + 1L
  stopifnot(identical(input$condition[order(well)], rep(levels, 4L)))
  block <- (well - 1L) %/% 6L + 1L
  checked <- rep(FALSE, length(samples))
  if (!is.null(sdrf_path)) {
    reference <- utils::read.delim(sdrf_path, check.names = FALSE)
    msp_require(reference, c("Comment[SUBMITTED_FILE_NAME]", "Characteristics[replicate]",
      "Factor Value[RNA interference]"))
    condition <- tolower(sub(" siRNA$", "", reference[["Factor Value[RNA interference]"]]))
    condition[condition == "negative control"] <- "neg2"
    published <- unique(data.frame(sample = sub("_R[12]\\.fastq\\.gz$", "",
      reference[["Comment[SUBMITTED_FILE_NAME]"]]), condition = condition,
      block = as.integer(reference[["Characteristics[replicate]"]])))
    index <- match(published$sample, samples)
    stopifnot(nrow(published) == 16L, !anyNA(index), !anyDuplicated(index),
      identical(published$condition, input$condition[index]), identical(published$block, block[index]))
    checked[index] <- TRUE
  }
  list(counts = input$counts, gene = rownames(input$counts), metadata = data.frame(
    sample = samples, condition = input$condition, well = well, block = factor(block),
    public_sdrf_verified = checked,
    block_source = "consecutive sequencing sample IDs and condition header"))
}

assay_shared_response <- function(april, csb336, sdrf_path = NULL) {
  april_targets <- c(cyp2b9 = "Cyp2b9", cyp2c38 = "Cyp2c38", cyp2d9 = "Cyp2d9", sult3a1 = "Sult3a1", mtmr11 = "Mtmr11")
  csb_targets <- c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a")
  april_fit <- assay_csb_fit(assay_april_blocked_counts(april, sdrf_path), "neg2",
    c(unname(april_targets), "Cyp2c29", "Cyp2c37"))
  csb_fit <- assay_csb_fit(csb336, "Neg2", csb_targets)
  april_fit$table$contrast <- unname(april_targets[april_fit$table$contrast])
  order <- c(unname(april_targets), "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a")
  rounds <- c("2025-04-23", "CSB336")
  classifications <- dplyr::bind_rows(transform(april_fit$table, assay = rounds[1L]),
      transform(csb_fit$table, assay = rounds[2L])) |>
    dplyr::mutate(assay = factor(assay, levels = rounds), contrast = factor(contrast, levels = order),
      significant = adj.P.Val < .05, direction = sign(logFC)) |>
    dplyr::group_by(assay, gene_id) |>
    dplyr::mutate(n_significant = sum(significant),
      shared = all(significant) & dplyr::n() == 5L & dplyr::n_distinct(direction) == 1L) |>
    dplyr::ungroup() |>
    dplyr::mutate(category = dplyr::case_when(
      significant & shared ~ "Shared by all five",
      significant & n_significant == 1L ~ "Specific to one",
      significant ~ "Other response"))
  stopifnot(!anyNA(classifications$contrast), !anyDuplicated(classifications[c("assay", "contrast", "gene_id")]))
  counts <- classifications |>
    dplyr::filter(significant) |>
    dplyr::count(assay, contrast, category)
  colors <- c("Shared by all five" = "#7F3C8D", "Other response" = "grey75", "Specific to one" = "#11A579")
  counts$category <- factor(counts$category, levels = rev(names(colors)))

  genes <- c("Cyp2a4", "Cyp2a5", "Cyp2a22", "Cyp2b10", "Cyp1a1", "Cyp1a2", "Cyp3a11", "Nqo1", "Gsta1",
    "Ifit1", "Ifit3", "Isg15", "Irf7", "Oasl1", "Rsad2")
  heatmap <- classifications |>
    dplyr::filter(gene_name %in% genes) |>
    dplyr::mutate(gene_name = factor(gene_name, levels = rev(genes)), display_log2FC = pmax(pmin(logFC, 3), -3))
  stopifnot(all(table(heatmap$gene_name) == length(order)))
  family <- classifications |>
    dplyr::filter(assay == "2025-04-23", contrast == "Cyp2c38", grepl("^Cyp2c[0-9]", gene_name)) |>
    dplyr::arrange(logFC) |>
    dplyr::mutate(gene_name = factor(gene_name, levels = rev(gene_name)),
      target = ifelse(gene_name == "Cyp2c38", "Target", "Paralog"))

  # One point per replicate set: the Cyp2c38 well minus the Neg2 well of the same set (log2 CPM of the fit). The four
  # sets are transfections of one hepatocyte preparation, not animals. The bar is the fitted, precision-weighted
  # difference, so the mean of the points must sit on it to within a small tolerance.
  sets <- april_fit$metadata
  well <- function(condition) match(levels(sets$block), ifelse(sets$condition == condition, as.character(sets$block), NA))
  rows <- match(family$gene_id, rownames(april_fit$log2cpm))
  difference <- april_fit$log2cpm[rows, well("cyp2c38"), drop = FALSE] - april_fit$log2cpm[rows, well("neg2"), drop = FALSE]
  stopifnot(!anyNA(difference), ncol(difference) == 4L)
  family_points <- data.frame(gene_name = rep(family$gene_name, 4L), replicate_set = rep(levels(sets$block), each = nrow(family)),
    log2FC = as.vector(difference), bar_log2FC = rep(family$logFC, 4L))
  message("S10A, largest distance of a mean of points from its bar: ", signif(max(abs(rowMeans(difference) - family$logFC)), 3))

  labels <- function(x) paste0("si", sub("Pld1 + Pld2", "Pld1/2", x, fixed = TRUE))
  theme <- msp_theme(7.5) + ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
    strip.background = ggplot2::element_blank(), legend.position = "bottom",
    plot.title = ggplot2::element_text(size = 8))
  count_plot <- ggplot2::ggplot(counts, ggplot2::aes(contrast, n / 1000, fill = category)) +
    ggplot2::geom_col(width = .75, colour = "grey30", linewidth = .2) +
    ggplot2::facet_grid(~assay, scales = "free_x", space = "free_x") +
    ggplot2::scale_x_discrete(labels = labels) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .05))) +
    ggplot2::scale_fill_manual(values = colors, breaks = names(colors), name = NULL,
      guide = ggplot2::guide_legend(ncol = 1)) +
    ggplot2::labs(title = "Differentially expressed genes", x = NULL, y = "Genes at BH FDR < 0.05 (thousands)") + theme
  heatmap_plot <- ggplot2::ggplot(heatmap, ggplot2::aes(contrast, gene_name, fill = display_log2FC)) +
    ggplot2::geom_tile(colour = "white", linewidth = .25) +
    ggplot2::geom_point(data = dplyr::filter(heatmap, significant), size = .6, colour = "black") +
    ggplot2::facet_grid(~assay, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-3, 3),
      breaks = c(-3, 0, 3), name = "log2FC", guide = ggplot2::guide_colourbar(display = "rectangles")) +
    ggplot2::scale_x_discrete(labels = labels, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(title = "Xenobiotic and interferon response", x = NULL, y = NULL,
      caption = "Dots indicate BH FDR < 0.05. siPld1/2 is the dual knockdown.") + theme +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"), axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(), plot.caption = ggplot2::element_text(size = 6.5, hjust = 0))
  family_plot <- ggplot2::ggplot(family, ggplot2::aes(logFC, gene_name)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25) +
    ggplot2::geom_col(ggplot2::aes(fill = target), width = .67, colour = "grey30", linewidth = .2) +
    ggplot2::geom_point(data = family_points, ggplot2::aes(x = log2FC), shape = 16, size = .8,
      position = ggplot2::position_jitter(width = 0, height = .16, seed = 1L)) +
    # The FDR stands in its own column, clear of the points.
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2g", adj.P.Val)), x = max(family_points$log2FC) + .6, hjust = 0,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::scale_x_continuous(breaks = c(-4, -2, 0, 2), expand = ggplot2::expansion(mult = c(.04, .62))) +
    ggplot2::scale_fill_manual(values = c(Target = "#D54D48", Paralog = "grey65"), name = NULL) +
    ggplot2::labs(title = "siCyp2c38", subtitle = "Right, BH FDR", x = "log2FC versus siCtrl", y = NULL) +
    theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = .5),
      axis.text.y = ggplot2::element_text(face = "italic"), plot.subtitle = ggplot2::element_text(size = 6.5))
  plot <- patchwork::wrap_plots(count_plot, heatmap_plot, family_plot, widths = c(1, 1.13, .85), nrow = 1)
  rosters <- dplyr::bind_rows(transform(april_fit$metadata, assay = rounds[1L]),
    transform(csb_fit$metadata, assay = rounds[2L], block_source = "CSB336 count header"))
  april <- assay_april_shared_component(dplyr::filter(classifications, assay == rounds[1L]))
  msp_panel(plot, list(counts = counts, markers = heatmap, cyp2c_family = family, cyp2c_points = family_points, classifications = classifications,
    rosters = rosters, april_knockdown_summary = april$summary, april_pairwise_correlation = april$pairwise,
    april_lipid_enzymes = april$enzymes), width = 175, height = 90)
}

# Response letter, Reviewer 2 point 5: how much of each April knockdown's
# transcript response is shared. The shared component of a gene is its mean
# log2FC over the five targeting siRNAs; a target-specific change is a gene
# significant in that knockdown (BH FDR < 0.05) whose log2FC departs from the
# shared component by more than 1.
assay_april_shared_component <- function(april) {
  wide <- tidyr::pivot_wider(april, id_cols = c(gene_id, gene_name), names_from = contrast,
    values_from = c(logFC, significant))
  kd <- as.character(unique(april$contrast))
  lfc <- as.matrix(wide[paste0("logFC_", kd)]); colnames(lfc) <- kd
  sig <- as.matrix(wide[paste0("significant_", kd)]); colnames(sig) <- kd
  stopifnot(!anyNA(lfc), !anyNA(sig))
  shared <- rowMeans(lfc)
  residual <- lfc - shared
  ifn <- c("Ifit1", "Ifit3", "Isg15", "Irf7", "Oasl1", "Rsad2")
  ifn_rows <- wide$gene_name %in% ifn
  stopifnot(sum(ifn_rows) == length(ifn))
  summary <- data.frame(knockdown = kd, genes_tested = nrow(lfc), genes_fdr_05 = colSums(sig),
    r_with_shared_component = vapply(kd, function(k) stats::cor(lfc[, k], shared), 0),
    interferon_median_log2FC = vapply(kd, function(k) stats::median(lfc[ifn_rows, k]), 0),
    interferon_genes = paste(ifn, collapse = ";"),
    target_specific_genes = colSums(sig & abs(residual) > 1),
    target_log2FC = vapply(kd, function(k) lfc[match(k, wide$gene_name), k], 0), row.names = NULL)
  pairs <- utils::combn(kd, 2)
  pairwise <- data.frame(a = pairs[1, ], b = pairs[2, ],
    r = apply(pairs, 2, function(x) stats::cor(lfc[, x[1]], lfc[, x[2]])))
  pairwise <- rbind(pairwise, data.frame(a = "mean of pairs", b = "", r = mean(pairwise$r)))
  enzymes <- c("Cers6", "Sgms1", "Ugcg", "Elovl1", "Sptlc2", "B4galt5", "Cyp2a4", "Cyp2a5", "Cyp2c29", "Cyp2c37")
  enz <- dplyr::filter(april, gene_name %in% enzymes) |>
    dplyr::select(gene_name, knockdown = contrast, logFC, adj.P.Val, significant) |>
    dplyr::arrange(gene_name, knockdown)
  list(summary = summary, pairwise = pairwise, enzymes = as.data.frame(enz))
}
