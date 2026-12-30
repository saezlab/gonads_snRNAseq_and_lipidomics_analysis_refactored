# Primary-hepatocyte siRNA and lipid treatment bulk RNA-seq panels.
assay_april_counts <- function(path) {
  raw <- utils::read.csv(path, header = FALSE, colClasses = "character", check.names = FALSE)
  counts <- as.matrix(raw[-c(1L, 2L), -1L])
  storage.mode(counts) <- "double"
  rownames(counts) <- raw[-c(1L, 2L), 1L]
  colnames(counts) <- as.character(unlist(raw[2L, -1L], use.names = FALSE))
  condition <- trimws(tolower(as.character(unlist(raw[1L, -1L], use.names = FALSE))))
  stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
    setequal(condition, c("neg2", "cyp2b9", "cyp2c38", "cyp2d9", "sult3a1", "mtmr11")),
    all(table(condition) == 4L), all(is.finite(counts) & counts >= 0 & counts == floor(counts)),
    all(colSums(counts) > 0))
  message("April RNA counts: ", nrow(counts), " genes × ", ncol(counts), " samples (",
    paste(utils::head(colnames(counts), 3L), collapse = ", "), ")")
  list(counts = counts, condition = condition)
}

# Figure 6E's page width, in points. It was 85 pt until 28 December 2026, when the lobule cartoon was dropped
# from Figure 6D and the 24 pt it freed in that row went to this panel, which James asked to be bigger. The
# width is carried here rather than changed in assay_scaled_box()'s default because Figure 4D and the Cyp2d9
# efficiency panel are drawn by the same function and keep the 30 mm the three of them shared.
# 87 pt since 30 December 2026 (James: "make E 20% smaller overall"); the 22 pt it frees went to 6F.
ASSAY_FIG6E_WIDTH_PT <- 87
# Figure 6E's page height, in points, carried here for the same reason the width is. It was 119 pt (42 mm) until
# 28 December 2026, when James asked for the panel to be "a bit taller". Figure 6's middle row ends on F's ink at
# 416.21 pt and E's page ran to 375.99, so E can grow 40.2 pt before it reaches that edge; at 155 pt it ends at
# 411.99, which leaves the row's bottom edge and the G/H/I row below it exactly where they were. The panel grows
# DOWNWARD, so its letter stays on the row's common baseline.
# 202 pt from 29 December 2026, when Figure 6's three rows were set to one height. 183 pt since 30 December 2026
# (James: "make 6E shorter and with x axis aligned with that of F"): the panel keeps the row's top and its x axis,
# 18.01 pt above its foot, stands level with the x axis of 6F. 146 pt since later that day, 20% smaller each way:
# the type keeps its size, the plot area shrinks, and the x axis stays level with that of 6F.
ASSAY_FIG6E_HEIGHT_PT <- 146

assay_april_efficiency <- function(input, genes, width_mm = NULL, height_mm = NULL) {
  stopifnot(all(genes %in% rownames(input$counts)))
  points <- dplyr::bind_rows(lapply(genes, function(gene) {
    selected <- input$condition %in% c("neg2", tolower(gene))
    counts <- as.numeric(input$counts[gene, selected])
    stopifnot(max(counts) > 0)
    data.frame(sample = colnames(input$counts)[selected], facet = factor(gene, levels = genes),
      group = factor(ifelse(input$condition[selected] == "neg2", "Ctrl", "KD"), levels = c("Ctrl", "KD")),
      counts = counts, scaled = counts / max(counts))
  }))
  tests <- points |>
    dplyr::group_by(facet) |>
    dplyr::summarise(p_value = stats::wilcox.test(scaled ~ group, exact = FALSE)$p.value, .groups = "drop") |>
    dplyr::mutate(label = sprintf("p = %.2f", p_value))
  colours <- c(Cyp2d9 = "#526FB1", Cyp2c38 = "#D54D48", Mtmr11 = unname(get_color_palette("zonation_gonad")[["TPP"]]))
  single <- length(genes) == 1L
  assay_scaled_box(points, tests, colours[genes], if (single) "expression\n(max-normalised)" else "Gene expression\n(max-normalised)",
    if (!is.null(width_mm)) width_mm else if (single) 30 else 44,
    if (!is.null(height_mm)) height_mm else 42, italic = TRUE, fold_gene = single)
}

# Figure 6E: the Mtmr11 transcript, its two groups named by their siRNA.
assay_mtmr11_efficiency <- function(input) {
  panel <- assay_april_efficiency(input, "Mtmr11", width_mm = msp_page_mm(ASSAY_FIG6E_WIDTH_PT),
    height_mm = msp_page_mm(ASSAY_FIG6E_HEIGHT_PT))
  panel$plot <- panel$plot + ggplot2::scale_x_discrete(labels = c(Ctrl = "siCtrl", KD = "siMtmr11"),
    expand = ggplot2::expansion(add = .45))  # keeps the two group names apart on the narrow page
  panel
}

assay_april_markers <- function(input, zone_markers = NULL) {
  if (is.null(zone_markers)) {
    candidates <- c("Alb", "Apoa1", "Ttr", "Cps1", "Ass1", "Asl", "Arg1", "Hnf4a", "Pck1",
      "G6pc", "Glul", "Cyp2e1", "Cyp2f2", "Cyp7a1", "Cyp1a2", "Cyp27a1", "Hal", "Sds", "Gls2",
      "Pigr", "Lect2", "Igf1")
    conditions <- c(neg2 = "Ctrl", cyp2d9 = "Cyp2d9 KD", cyp2c38 = "Cyp2c38 KD")
    legend <- expression(log[10] * "(mean count + 1)")
  } else {
    msp_require(zone_markers, c("Gene name", "Zonation status"))
    zone <- zone_markers[["Zonation status"]]
    marker <- zone_markers[["Gene name"]]
    candidates <- unique(c(marker[zone == "Pericentral"], marker[zone == "Periportal"]))
    conditions <- c(neg2 = "Ctrl", mtmr11 = "Mtmr11 KD")
    legend <- expression(log[10] * "(mean CPM + 1)")
  }
  genes <- intersect(candidates, rownames(input$counts))
  selected <- input$condition %in% names(conditions)
  counts <- input$counts[genes, selected, drop = FALSE]
  stopifnot(length(genes) > 0L, ncol(counts) == 4L * length(conditions))
  values <- if (is.null(zone_markers)) counts else sweep(counts, 2L, colSums(input$counts[, selected]), "/") * 1e6
  points <- data.frame(sample = rep(colnames(counts), each = length(genes)),
    gene = factor(rep(genes, ncol(counts)), levels = rev(genes)),
    condition = rep(input$condition[selected], each = length(genes)),
    counts = as.vector(counts), expression = as.vector(values))
  points$group <- factor(conditions[points$condition], levels = unname(conditions))
  summary <- points |>
    dplyr::group_by(gene, group) |>
    dplyr::summarise(mean_expression = mean(expression), log_expression = log10(mean_expression + 1), .groups = "drop")
  if (!is.null(zone_markers)) {
    zones <- factor(ifelse(summary$gene %in% marker[zone == "Pericentral"],
      "Pericentral", "Periportal"), levels = c("Pericentral", "Periportal"))
    summary$zone <- zones
    points$zone <- zones[match(points$gene, summary$gene)]
    stopifnot(!anyNA(summary$zone))
  }
  plot <- ggplot2::ggplot(summary, ggplot2::aes(group, gene, fill = log_expression)) +
    ggplot2::geom_point(shape = 21, size = 2.4, stroke = .25, colour = "black") +
    ggplot2::scale_fill_gradient(low = "white", high = "black", name = legend,
      guide = ggplot2::guide_colourbar(display = "rectangles")) +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 40, hjust = 1), axis.text.y = ggplot2::element_text(face = "italic"),
      legend.key.width = grid::unit(2.5, "mm"), legend.title = ggplot2::element_text(size = 7))
  if (!is.null(zone_markers)) {
    plot <- plot + ggplot2::facet_grid(rows = ggplot2::vars(zone), scales = "free_y", space = "free_y") +
      ggplot2::theme(strip.background = ggplot2::element_blank())
  }
  msp_panel(plot, list(points = points, dot_values = summary), 76, max(90, 23 + 2.8 * length(genes)))
}

# Figure 3E: how deep each enzyme knockdown actually went, in the format
# of Figure 6E (rotated; see below). CSB334 has one well per siRNA in each of four replicate sets; the points are
# library-size CPM scaled by each gene's maximum well, and the test is the same two-sided
# Wilcoxon. 
# Colour: red is the female-biased enzyme and blue the male-biased one, which is what red
# and blue mean throughout this paper. In FCG hepatocytes Cers6 has gonadal t -9.61 and
# Elovl1 +5.48, both null on chromosomal sex (Table S3), so the colour is each enzyme's own
# sex bias rather than a label for two genes, which is the condition on which the two colours
# may be used here.
assay_csb334_dosage <- function(input, genes = c(Cers6 = "Cers6", Elovl1 = "Elovl1")) {
  counts <- input$counts
  condition <- input$metadata$condition
  cpm <- t(t(counts) / colSums(counts)) * 1e6
  points <- dplyr::bind_rows(lapply(names(genes), function(gene) {
    row <- which(input$gene == gene)
    stopifnot(length(row) == 1L)
    selected <- condition %in% c("Neg2", genes[[gene]])
    stopifnot(sum(selected) == 8L)
    values <- as.numeric(cpm[row, selected])
    data.frame(sample = colnames(counts)[selected], facet = factor(gene, levels = names(genes)),
      arm = condition[selected],
      group = factor(ifelse(condition[selected] == "Neg2", "Ctrl", "KD"), levels = c("Ctrl", "KD")),
      cpm = values, scaled = values / max(values))
  }))
  tests <- points |>
    dplyr::group_by(facet) |>
    dplyr::summarise(p_value = stats::wilcox.test(scaled ~ group, exact = FALSE)$p.value, .groups = "drop") |>
    dplyr::mutate(label = sprintf("p = %.2f", p_value))
  colours <- c(Cers6 = unname(GONADAL_COLORS[["Ovaries"]]), Elovl1 = unname(GONADAL_COLORS[["Testes"]]))
  ## Rotated to be longer than it is wide, with the groups down the left and the gene
  ## expression along the bottom, so this panel reads sideways: Ctrl and KD are rows, expression runs along
  ## the bottom, and the two genes are stacked rather than side by side. Drawn here rather
  ## than through assay_scaled_box() because that helper draws every other dosage panel in the
  ## paper (3D, prespecified_knockdown_efficiency, S10C, S10A, S11A, 5E) and none of those turns.
  colours <- colours[names(genes)]
  p_label <- ifelse(tests$p_value < .001, msp_p_plotmath(tests$p_value),
    sprintf('italic(p) == "%s"', sub("^p = ", "", tests$label)))
  strips <- stats::setNames(sprintf("<span style='color:%s'>***%s***</span>", colours, names(colours)),
    names(colours))
  points$row <- factor(points$group, levels = rev(levels(points$group)))  # Ctrl on top
  bracket_x <- 1.12
  bracket <- data.frame(facet = rep(tests$facet, each = 4L),
    x = rep(bracket_x + c(-0.05, 0, 0, -0.05), nrow(tests)), y = rep(c(1, 1, 2, 2), nrow(tests)))
  labels <- data.frame(facet = tests$facet, x = bracket_x + 0.06, y = 1.5, label = p_label)
  plot <- ggplot2::ggplot(points, ggplot2::aes(scaled, row, fill = facet)) +
    ggplot2::geom_boxplot(width = .62, outlier.shape = NA, linewidth = .2, median.linewidth = .2,
      orientation = "y") +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = .08, seed = 1L),
      shape = 16, size = 1) +
    ggplot2::geom_path(data = bracket, ggplot2::aes(x, y, group = facet), inherit.aes = FALSE,
      linewidth = .2) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x, y, label = label), inherit.aes = FALSE,
      parse = TRUE, hjust = 0, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_x_continuous(breaks = c(0, .5, 1), labels = msp_sparse_labels(c(0, 1))) +
    ggplot2::coord_cartesian(xlim = c(0, 1.78), clip = "off") +
    ggplot2::facet_wrap(ggplot2::vars(facet), ncol = 1,
      labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::labs(x = "Gene expression\n(max-normalised)", y = NULL) +
    msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggtext::element_markdown(size = 8, margin = ggplot2::margin(0, 0, 1, 0, "mm")),
      panel.spacing.y = grid::unit(2, "mm"))
  msp_panel(plot, list(points = points, tests = tests), 47, 62)
}

assay_csb_counts <- function(path, batch, conditions, metadata_path = NULL) {
  header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  input <- utils::read.delim(path, skip = 1L, check.names = FALSE, stringsAsFactors = FALSE)
  msp_require(input, "gene_name", "gene_id")
  stopifnot(identical(names(input)[1:2], c("gene_id", "gene_name")))
  counts <- as.matrix(input[, -(1:2), drop = FALSE])
  rownames(counts) <- input$gene_id
  condition <- trimws(header[-(1:2)])
  block <- rep(seq_len(4L), each = length(conditions))
  stopifnot(identical(condition, rep(conditions, 4L)), length(condition) == ncol(counts),
    identical(colnames(counts), sprintf("%s_%02d", batch, seq_along(condition))),
    is.numeric(counts), all(is.finite(counts) & counts >= 0), all(colSums(counts) > 0))
  if (!is.null(metadata_path)) {
    metadata <- cohort_csv(metadata_path)
    msp_require(metadata, "sample", "sample")
    if (batch == "CSB336") stopifnot(identical(metadata$sample, colnames(counts))) else
      stopifnot(all(colnames(counts) %in% metadata$sample))
  }
  message(batch, " RNA counts: ", nrow(counts), " features × ", ncol(counts), " samples (",
    paste(utils::head(colnames(counts), 3L), collapse = ", "), ")")
  list(counts = counts, gene = input$gene_name, metadata = data.frame(sample = colnames(counts),
    condition = condition, block = factor(block), metadata_crosscheck = !is.null(metadata_path)))
}

assay_csb_fit <- function(input, control, keep_genes = character(),
    voom_options = list(adaptive.span = FALSE)) { # limma >= 3.64 defaults to TRUE
  metadata <- input$metadata
  condition <- factor(metadata$condition, levels = unique(metadata$condition))
  labels <- levels(condition)
  model_labels <- make.names(labels)
  levels(condition) <- model_labels
  block <- metadata$block
  design <- stats::model.matrix(~ 0 + condition + block)
  colnames(design) <- sub("^condition", "", colnames(design))
  stopifnot(control %in% labels, identical(metadata$sample, colnames(input$counts)),
    !anyNA(condition), !anyDuplicated(model_labels), qr(design)$rank == ncol(design))
  counts <- edgeR::DGEList(round(input$counts), group = condition)
  keep <- edgeR::filterByExpr(counts, group = condition) | input$gene %in% keep_genes
  counts <- edgeR::calcNormFactors(counts[keep, , keep.lib.sizes = FALSE], method = "TMM")
  weighted <- do.call(limma::voom, c(list(counts = counts, design = design), voom_options))
  fit <- limma::lmFit(weighted, design)
  tests <- setdiff(labels, control)
  contrasts <- limma::makeContrasts(contrasts = paste(make.names(tests), "-", make.names(control)), levels = design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, contrasts))
  table <- dplyr::bind_rows(lapply(seq_along(tests), function(i) {
    tt <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none")
    stopifnot(identical(rownames(tt), rownames(counts)))
    data.frame(contrast = tests[i], control = control, gene_id = rownames(tt), gene_name = input$gene[keep],
      tt[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")], row.names = NULL)
  }))
  list(table = table, cpm = edgeR::cpm(counts), log2cpm = weighted$E, metadata = metadata, gene = input$gene[keep], control = control)
}

assay_transcript_points <- function(fit, gene, knockdown) {
  index <- which(fit$gene == gene)
  stopifnot(length(index) == 1L, all(knockdown %in% fit$metadata$condition))
  cpm <- as.numeric(fit$cpm[index, ])
  control <- fit$metadata$condition == fit$control
  base <- mean(cpm[control])
  stopifnot(base > 0)
  selected <- control | fit$metadata$condition %in% knockdown
  data.frame(fit$metadata[selected, ], gene = gene, cpm = cpm[selected], control_mean_cpm = base,
    fraction = cpm[selected] / base)
}

assay_csb_knockdown_panel <- function(fit, efficiency) {
  colours <- c(Neg2 = "grey65", Pld1 = "#0072B2", "Pld1 + Pld2" = "#56B4E9",
    Rxra = "#009E73", Cebpb = "#E69F00", Pla2g4a = "#CC79A7")
  pairs <- if (efficiency) {
    data.frame(gene = c("Pld1", "Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a"),
      knockdown = c("Pld1", "Pld1 + Pld2", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"))
  } else {
    # Pld1 after Rxra and Cebpb was trimmed from this panel: Figure S12B
    # draws the same two contrasts of the same fit, with intervals and with the Pld1 siRNA arms beside them.
    data.frame(gene = c("Pld2", "Ptgs2"), knockdown = c("Pld1", "Pla2g4a"))
  }
  stats <- dplyr::left_join(pairs, fit$table, by = c(gene = "gene_name", knockdown = "contrast"))
  stopifnot(nrow(stats) == nrow(pairs), !anyNA(stats$adj.P.Val))
  stats$fdr_label <- paste("FDR", trimws(formatC(stats$adj.P.Val, digits = 2L, format = "g")))
  if (efficiency) {
    points <- dplyr::bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
      transform(assay_transcript_points(fit, pairs$gene[i], pairs$knockdown[i]), knockdown = pairs$knockdown[i])
    }))
    points$knockdown <- factor(points$knockdown, levels = unique(pairs$knockdown))
    stats$knockdown <- factor(stats$knockdown, levels = levels(points$knockdown))
    bars <- points |>
      dplyr::group_by(knockdown, gene, condition) |>
      dplyr::summarise(fraction = mean(fraction), .groups = "drop")
    stats <- dplyr::left_join(stats, dplyr::filter(bars, condition != "Neg2")[, c("knockdown", "gene", "fraction")],
      by = c("knockdown", "gene"))
    stats$label <- sprintf("%.0f%%\n%s", 100 * stats$fraction, stats$fdr_label)
    dodge <- ggplot2::position_dodge(width = .8)
    plot <- ggplot2::ggplot(bars, ggplot2::aes(gene, fraction, group = condition)) +
      ggplot2::geom_col(ggplot2::aes(fill = condition), position = dodge, width = .72, colour = "black", linewidth = .23) +
      ggplot2::geom_point(data = points, position = ggplot2::position_jitterdodge(jitter.width = .2, dodge.width = .8, seed = 1L),
        size = .7) +
      ggplot2::geom_text(data = stats, ggplot2::aes(gene, max(points$fraction) + .12, label = label),
        inherit.aes = FALSE, family = manuscript_panel_font, size = 6.2 / ggplot2::.pt, vjust = 0) +
      ggplot2::facet_grid(cols = ggplot2::vars(knockdown), scales = "free_x", space = "free_x") +
      ggplot2::labs(x = "Transcript measured", subtitle = "siRNA (facet) versus Neg2 control (grey)")
  } else {
    points <- dplyr::bind_rows(lapply(unique(pairs$gene), function(gene) {
      assay_transcript_points(fit, gene, pairs$knockdown[pairs$gene == gene])
    }))
    gene_order <- unique(pairs$gene)
    treatment_order <- c("Neg2", unique(pairs$knockdown))
    points$gene <- factor(points$gene, levels = gene_order)
    points$condition <- factor(points$condition, levels = treatment_order)
    stats$gene <- factor(stats$gene, levels = gene_order)
    stats$condition <- factor(stats$knockdown, levels = treatment_order)
    # The bars carry the two numbers alone; the subtitle below names them. Repeating "FDR" on every
    # label makes it ~15 mm wide where these bars stand ~11 mm apart, and at the width this panel
    # has in order to share a row with S10D it then collides with its neighbour. Dropping the word
    # costs nothing - the subtitle already says what the second number is - and keeps each statistic
    # whole, which breaking "FDR 0.00022" across lines would not. The tests table below still
    # carries the full fdr_label. sprintf("%+.2f") writes a hyphen-minus; the paper sets a
    # typographic minus (U+2212), as msp_minus() does on the axes.
    stats$label <- sprintf("%s\n%s", sub("^-", "\u2212", sprintf("%+.2f", stats$logFC)),
      trimws(formatC(stats$adj.P.Val, digits = 2L, format = "g")))
    bars <- points |>
      dplyr::group_by(gene, condition) |>
      dplyr::summarise(fraction = mean(fraction), .groups = "drop")
    plot <- ggplot2::ggplot(bars, ggplot2::aes(condition, fraction)) +
      ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey65", linewidth = .25) +
      ggplot2::geom_col(ggplot2::aes(fill = condition), colour = "black", linewidth = .23, width = .72) +
      ggplot2::geom_point(data = points, position = ggplot2::position_jitter(width = .12, seed = 1L), size = .7) +
      ggplot2::geom_text(data = stats, ggplot2::aes(y = max(points$fraction) + .12, label = label),
        family = manuscript_panel_font, size = 6.2 / ggplot2::.pt, vjust = 0) +
      ggplot2::facet_grid(cols = ggplot2::vars(gene), scales = "free_x", space = "free_x") +
      ggplot2::labs(x = "siRNA", subtitle = "Labels show log2FC and BH FDR\nversus Neg2")
  }
  plot <- plot + ggplot2::labs(y = "Fraction of Neg2 mean (CPM)") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .22))) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") + msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "italic"),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1), plot.subtitle = ggplot2::element_text(size = 7))
  # prespecified_knockdown_efficiency keeps the 150 mm it has always had; S10C stands beside S10D in one row so that Figure S10
  # reaches the reader on a single page. It was 90 mm wide with seven bars and is 58 mm with the four
  # it has kept, which leaves the bars the width they were. Redrawn at that width, never scaled.
  msp_panel(plot, list(points = points, means = bars, tests = stats), if (efficiency) 150 else 58, 62)
}

assay_lipid_treatment_panel <- function(fit) {
  treatment_names <- c("C16-Cer" = "C16:0 Cer", "C18-Cer" = "C18:0 Cer", "C22-Cer" = "C22:0 Cer",
    "C24-Cer" = "C24:1 Cer", SM = "SM", LPS = "LPS")
  table <- dplyr::mutate(fit$table, treatment = factor(treatment_names[contrast], levels = treatment_names))
  summary <- table |>
    dplyr::group_by(treatment) |>
    dplyr::summarise(Up = sum(adj.P.Val < .05 & logFC > 0), Down = sum(adj.P.Val < .05 & logFC < 0),
      total = Up + Down, .groups = "drop")
  bar <- tidyr::pivot_longer(summary, c(Up, Down), names_to = "direction", values_to = "n")
  colours <- c(Up = "#B2182B", Down = "#2166AC")
  left <- ggplot2::ggplot(bar, ggplot2::aes(treatment, n, fill = direction)) +
    ggplot2::geom_col(colour = "black", linewidth = .2) +
    ggplot2::geom_text(data = summary, ggplot2::aes(treatment, total, label = total), inherit.aes = FALSE,
      vjust = -.5, family = manuscript_panel_font, size = 6.8 / ggplot2::.pt) +
    ggplot2::scale_fill_manual(values = colours, name = NULL) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .10))) +
    ggplot2::labs(x = "Treatment vs vehicle", y = "DE genes (BH FDR < 0.05)") + msp_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "top")
  c22 <- table |>
    dplyr::filter(contrast == "C22-Cer") |>
    dplyr::arrange(P.Value) |>
    dplyr::mutate(direction = ifelse(adj.P.Val >= .05, "Other", ifelse(logFC > 0, "Up", "Down")),
      neg_log10_p = -log10(pmax(P.Value, .Machine$double.xmin)))
  labels <- dplyr::bind_rows(
    dplyr::slice_min(dplyr::filter(c22, direction == "Up"), P.Value, n = 6L),
    dplyr::slice_min(dplyr::filter(c22, direction == "Down"), P.Value, n = 6L),
    dplyr::slice_max(dplyr::filter(c22, adj.P.Val < .05), abs(logFC), n = 3L)) |>
    dplyr::distinct(gene_id, .keep_all = TRUE)
  middle <- ggplot2::ggplot(c22, ggplot2::aes(logFC, neg_log10_p)) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = .5, alpha = .7) +
    msp_labels(labels, ggplot2::aes(label = gene_name), size = 6.6, italic = TRUE) +
    ggplot2::scale_colour_manual(values = c(colours, Other = "grey77"), guide = "none") +
    # Plain text with a true minus, as msp_volcano() and Figure 7E set it: a plotmath subscript prints at
    # 0.7 em (the "2" and "10" of an 8 pt title at 5.6 pt, under the 7 pt floor) and Illustrator opens the
    # whole expression as loose pieces. The first submission wrote this axis "-log10(p)" in figure_s1.R.
    ggplot2::labs(x = "log2FC, C22:0 ceramide vs vehicle", y = "\u2212log10(p)") +
    msp_theme()
  top <- utils::head(c22, 30L)
  gene_labels <- stats::setNames(top$gene_name, top$gene_id)
  heat <- table |>
    dplyr::filter(gene_id %in% top$gene_id) |>
    dplyr::mutate(gene_id = factor(gene_id, levels = rev(top$gene_id)), display_logFC = pmax(-2, pmin(2, logFC)))
  stopifnot(nrow(top) == 30L, nrow(heat) == 30L * length(treatment_names))
  right <- ggplot2::ggplot(heat, ggplot2::aes(treatment, gene_id, fill = display_logFC)) +
    ggplot2::geom_tile(colour = "white", linewidth = .25) +
    ggplot2::geom_point(data = dplyr::filter(heat, adj.P.Val < .05), shape = 16, size = .55) +
    ggplot2::scale_fill_gradient2(low = colours[["Down"]], mid = "white", high = colours[["Up"]],
      limits = c(-2, 2), breaks = c(-2, 0, 2), name = "log2FC",   # plain text, for the reason above
      guide = ggplot2::guide_colourbar(display = "rectangles")) +
    ggplot2::scale_y_discrete(labels = function(x) unname(gene_labels[x]), expand = c(0, 0)) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, caption = "Top 30 C22:0 ceramide genes\nDots mark BH FDR < 0.05") + msp_theme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(face = "italic", size = 6.2),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.key.width = grid::unit(2.5, "mm"),
      plot.caption = ggplot2::element_text(size = 6.4, hjust = 0))
  panel <- msp_panel(patchwork::wrap_plots(left, middle, right, widths = c(.88, 1.2, 1)),
    list(summary = summary, volcano = c22, volcano_labels = labels, heatmap = heat, roster = fit$metadata), 165, 99)
  list(panel = panel, table = fit$table)
}

# The Cyp2c family in the lipid-treated hepatocytes (Figure S11E, 28 December 2026).
#
# James, of the Cyp2c38 paragraph: "was Cyp2c38 one of the genes affected by C22 treatment? there
# should be a Supp panel addressing this, especially because of the loaded opening sentence of this
# paragraph". It was not, and until commit ebfd6245 it could not be: filterByExpr dropped it, so it
# had no row to read. It is held in the fit now, as every other assay_csb_fit() call holds the genes
# its arm is about, and the answer is a flat null - logFC +0.003, p 0.997, BH q 0.999 on the C22:0
# ceramide contrast. This panel is that answer, drawn, and it is the flattest estimate of the whole
# family. Five paralogues DO move on the same contrast, all downwards and all by less than half a
# doubling: Cyp2c68 (-0.45, q 9.5e-06), Cyp2c70 (-0.36, q 0.0063), Cyp2c23 (-0.59, q 0.016),
# Cyp2c40 (-0.70, q 0.022) and Cyp2c69 (-0.42, q 0.030). The queue entry of 28 December recorded the
# paralogues as all unchanged; that was measured before Cyp2c38 was held in the fit, and holding it
# shifts the TMM factors. The panel draws what the current fit says, and marks the five with a
# filled disc rather than leaving the reader to read it off the q values.
#
# SCOPE, James, 28 December 2026 ("as you recommend"): the Cyp2c family only - Cyp2c38 and the nine
# paralogues the filter keeps on their own. Not the wider partner list.
#
# NO LOW-EXPRESSION FLAG anywhere in it (James, 28 December 2026: "please dont flag lowly expressed
# genes"). The panel carries no filterByExpr threshold line, no "detection floor" annotation and no
# underpowered hedge. The genes are drawn in their own numerical order, not ranked by abundance, so
# the panel says what each gene did and nothing about how much of it there was. The per-well
# measurements are in the panel's source data for anyone who wants them.
ASSAY_CYP2C_FAMILY <- c("Cyp2c23", "Cyp2c29", "Cyp2c37", "Cyp2c38", "Cyp2c40", "Cyp2c50",
  "Cyp2c67", "Cyp2c68", "Cyp2c69", "Cyp2c70")
ASSAY_CYP2C_ARMS <- c(VO = "Vehicle", "C16-Cer" = "C16:0", "C18-Cer" = "C18:0", "C22-Cer" = "C22:0",
  "C24-Cer" = "C24:1", SM = "SM", LPS = "LPS")

assay_cyp2c_family_panel <- function(fit, contrast = "C22-Cer") {
  present <- ASSAY_CYP2C_FAMILY %in% fit$gene
  stopifnot("A Cyp2c paralogue of Figure S11E is not in the lipid-treatment fit" = all(present),
    "Figure S11E expects one row per Cyp2c gene in the fit" =
      all(table(fit$gene)[ASSAY_CYP2C_FAMILY] == 1L),
    "Figure S11E expects the seven CSB335 arms" =
      setequal(fit$metadata$condition, names(ASSAY_CYP2C_ARMS)))
  index <- match(ASSAY_CYP2C_FAMILY, fit$gene)
  levels_gene <- ASSAY_CYP2C_FAMILY

  # Top: every well's own measurement, one point per well over all seven arms, so the panel shows
  # the measurement before it shows the fit.
  wells <- data.frame(
    gene = factor(rep(ASSAY_CYP2C_FAMILY, each = ncol(fit$log2cpm)), levels = levels_gene),
    sample = rep(fit$metadata$sample, times = length(index)),
    arm = factor(ASSAY_CYP2C_ARMS[rep(fit$metadata$condition, times = length(index))],
      levels = ASSAY_CYP2C_ARMS),
    log2cpm = as.numeric(t(fit$log2cpm[index, , drop = FALSE])))
  stopifnot(nrow(wells) == length(index) * ncol(fit$log2cpm), !anyNA(wells$arm), !anyNA(wells$log2cpm))

  # Bottom: the applied ceramide against vehicle, with the 95% interval of each estimate. limma
  # gives the standard error as logFC / t, so the interval is the fit's own and nothing is refitted.
  effects <- fit$table[fit$table$contrast == contrast, ]
  effects <- effects[match(ASSAY_CYP2C_FAMILY, effects$gene_name), ]
  stopifnot("Figure S11E found no row for a Cyp2c gene on its contrast" = !anyNA(effects$logFC))
  effects$gene <- factor(ASSAY_CYP2C_FAMILY, levels = levels_gene)
  effects$se <- abs(effects$logFC / effects$t)
  effects$low <- effects$logFC - 1.96 * effects$se
  effects$high <- effects$logFC + 1.96 * effects$se
  effects$moved <- effects$adj.P.Val < .05
  # ONE label, on the gene the panel exists for. Ten q values printed over ten intervals collide at
  # this width and are in-panel text the figure does not need: the filled disc already says which
  # genes reached BH 0.05, the legend says how many, and every q is in the panel's source data and
  # in Table S21. James, 25 December 2026, asked for less in-panel text and less crowding.
  effects$label <- ifelse(effects$gene_name == "Cyp2c38",
    sprintf("log2FC %+.2f, q = %.3f", effects$logFC, effects$adj.P.Val), NA_character_)

  cyp38 <- effects[effects$gene_name == "Cyp2c38", ]
  stopifnot(
    # THE PANEL'S CLAIM, asserted so that a refit which moves it fails loudly here rather than
    # drawing a different conclusion under the same legend. Cyp2c38 itself does not move; five of
    # its paralogues do, downwards and by less than half a doubling, and the panel draws both.
    # (The queue entry of 28 December 2026 recorded the paralogues as all unchanged, with Cyp2c29
    # at q = 0.19 the closest; that was measured on the fit BEFORE Cyp2c38 was held in it. Holding
    # it shifts the TMM factors, and on the current fit Cyp2c23, Cyp2c40, Cyp2c68, Cyp2c69 and
    # Cyp2c70 reach q < 0.05.)
    "Cyp2c38 is no longer flat on the applied-ceramide contrast" =
      abs(cyp38$logFC) < .5 && cyp38$adj.P.Val > .9,
    "A Cyp2c paralogue now moves by more than half a doubling on the applied-ceramide contrast" =
      all(abs(effects$logFC[effects$moved]) < 1.5),
    "Cyp2c38 is no longer the flattest Cyp2c gene on the applied-ceramide contrast" =
      which.min(abs(effects$logFC)) == match("Cyp2c38", effects$gene_name),
    "A Figure S11E interval runs off its axis" = all(effects$low > -2.6 & effects$high < 2.3),
    "A Figure S11E well lies off its axis" = all(wells$log2cpm > -9 & wells$log2cpm < 14))

  italic_gene <- function(x) x   # the face is set on the axis text, not with markup
  top <- ggplot2::ggplot(wells, ggplot2::aes(gene, log2cpm)) +
    ggplot2::geom_point(shape = 16, size = .45, colour = "grey45",
      position = ggplot2::position_jitter(width = .22, height = 0, seed = 706L)) +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = .62, linewidth = .2,
      colour = "black", fatten = 0) +
    ggplot2::scale_y_continuous(breaks = c(-5, 0, 5, 10)) +
    ggplot2::labs(x = NULL, y = "**Expression**<br>(log2 CPM)") +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(), plot.margin = ggplot2::margin(2, 2, .5, 2, "mm"))
  bottom <- ggplot2::ggplot(effects, ggplot2::aes(gene, logFC)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "22", colour = "grey45") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high), linewidth = .35) +
    # A filled disc for q < 0.05 and an open one otherwise, so the reader can see at a glance which
    # of the family moved. One ink, no colour: red and blue are the sexes' and nothing else's.
    ggplot2::geom_point(ggplot2::aes(shape = moved), size = 1.2, stroke = .35, fill = "white") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 16), guide = "none") +
    ggplot2::geom_text(data = effects[!is.na(effects$label), ],
      ggplot2::aes(y = high, label = label), vjust = -.8, hjust = .35,
      family = manuscript_panel_font, size = 6.8 / ggplot2::.pt) +
    ggplot2::scale_y_continuous(limits = c(-2.6, 2.9), breaks = c(-2, 0, 2)) +
    ggplot2::scale_x_discrete(labels = italic_gene) +
    ggplot2::labs(x = NULL, y = paste0("**", ASSAY_CYP2C_ARMS[[contrast]],
      " ceramide**<br>vs vehicle (log2FC)")) +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(face = "italic", angle = 45, hjust = 1),
      plot.margin = ggplot2::margin(.5, 2, 2, 2, "mm"))
  msp_panel(patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(1, 1.15)),
    list(wells = wells, effects = effects[c("gene_name", "gene_id", "contrast", "control", "logFC",
      "se", "low", "high", "AveExpr", "t", "P.Value", "adj.P.Val", "moved")], roster = fit$metadata),
    # GEOMETRY. Figure S11's text block is 612 - 2 x 6 mm = 577.98 pt and its first two rows are
    # full: S11A alone at 467 pt, then S11B, S11C and S11D at 566.02 pt with the 17.01 pt column
    # gaps. This panel therefore takes a row of its own, which costs the page its own height plus
    # the 12.76 pt row gap. 120 x 85 mm (340 x 241 pt) leaves each of the two blocks about 95 pt of
    # drawn height, which is what the two-line rotated y-axis titles need: at the 56 mm first drawn
    # they were longer than their blocks and printed over each other. The page reaches 815.3 pt,
    # inside the 930 pt the build budget allows and the 946.45 pt that fits one page of the Doc.
    120, 85)
}
