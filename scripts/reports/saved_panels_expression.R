# December cell-type PCA, pseudobulk, proteomics comparison and Xenium layouts.
msp_cell_types <- c(Hepatocytes = "Hep", `Endothelial cells` = "End", `Immune cells` = "Imm",
  `Stellate cells` = "Ste", Cholangiocytes = "Cho")
msp_zonal_colours <- stats::setNames(unname(ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")]),
  c("Ovaries PC", "Ovaries PP", "Testes PC", "Testes PP"))

msp_rna_pca <- function(io, paths, pooled) {
  files <- c(paths$overview, paths$rna_meta, file.path("data/RNA", paste0("scaled_RNA_", 1:3, ".csv")))
  data <- io$read(files, function(p) {
    list(matrix = load_rna_data(data_dir = dirname(p[3L]), verbose = FALSE),
      roster = load_metadata(overview_file = p[1L], rna_metadata_file = p[2L], verbose = FALSE))
  }, "scaled FCG pseudobulks with mouse metadata")
  io$read(files, function(p) {
    roster <- data$roster
    matrix <- data$matrix
    stopifnot(!anyDuplicated(roster$sample), setequal(roster$sample, colnames(matrix)))
    if (pooled) {
      fit <- msp_pca(matrix)
      fit$points <- dplyr::left_join(fit$points, roster, by = "sample")
      return(fit)
    }
    do.call(rbind, lapply(names(msp_cell_types), function(cell_type) {
      meta <- roster[roster$cell_type == cell_type, ]
      fit <- msp_pca(matrix[, colnames(matrix) %in% meta$sample, drop = FALSE])
      dplyr::left_join(fit$points, meta, by = "sample")
    }))
  }, if (pooled) "pooled FCG pseudobulk PCA" else "per-cell-type FCG pseudobulk PCA")
}

# Figure S4F and old Figure 2C as they were assembled in FCGL_Fig2.ai: the per-cell-type ridges of the PC1 score at the top,
# the hepatocyte volcano of the same contrast framed below, and a bracket from the hepatocyte row to that frame.
# Until 23 December 2026 the two were simply stacked by patchwork and the assembly was hand-made in Illustrator.
# Everything below is points from the top left corner of the page, as Illustrator counts them, measured off the
# artwork. The ridge block sits further left on the old 2C page, where "Density per cell type" takes the right margin.
MSP_PCA_PAGE <- c(width = 156, height = 337)
MSP_PCA_PC1 <- 134.5          # the drawn half-width of the PC1 axis; samples outside it are cut, not dropped
MSP_PCA_RIDGE <- c(top = .50, bottom = 132.50, width = 95.91, left_2B = 43.75, left_2C = 35.84)
MSP_PCA_ROWS <- c(23.36, 50.64, 77.93, 105.21, 132.50)   # the five ridge baselines
MSP_PCA_LIFT <- 4.2           # how far above its baseline a row name and its tick sit
MSP_PCA_FRAME <- c(left = .50, top = 170.97, right = 155.50, bottom = 335.62)
MSP_PCA_VOLCANO <- c(left = 20.36, top = 186.49, right = 150.07, bottom = 308.62)

# The two group names over the ridges and under the volcano, the row names and their ticks, the frame and the
# bracket. The legend of both plots is off, so these are the only keys the panel carries.
# Two weights since 30 December 2026 (James: "B-C has inconsistent line thickness"): MSP_PCA_CONNECTOR for what leads
# somewhere - the bracket, its line to the frame and the gene leaders, as the arrows from old 2A - and MSP_PCA_RULE for
# axes, ticks, ridge baselines, the gate and the frame. The bracket was .5 pt, the baselines and the frame .3.
MSP_PCA_CONNECTOR <- .4
MSP_PCA_RULE <- .2
# Where Figure S4F stands on the assembled page of Figure S4 and its scale there, in points from the top left corner. The
# bracket and its line go on the page's line grid at that place, so they have one rendered thickness; a change of the row
# A, F moves the panel and tests/test_figure_s4_page.py then fails until these three numbers follow.
MSP_S4F_PLACE <- c(left = 442.797, top = 22.766, scale = .97561)
msp_s4f_grid <- function(v, axis) {
  from <- MSP_S4F_PLACE[[axis]]; k <- MSP_S4F_PLACE[["scale"]]
  ((round((from + v * k - .24) / .72) * .72 + .24) - from) / k
}
msp_pca_furniture <- function(chromosome, colour) {
  left <- MSP_PCA_RIDGE[[if (chromosome) "left_2B" else "left_2C"]]
  legend_x <- if (chromosome) c(67.02, 116.39) else c(38.61, 97.47)
  bracket <- if (chromosome) c(x = 145.01, top = 8.91, bottom = 23.40, stem = 14.42, out = 151.37) else
    c(x = 137.56, top = 4.11, bottom = 23.23, stem = 13.67, out = 151.43)
  connector <- MSP_PCA_CONNECTOR
  if (chromosome) {
    bracket[c("x", "out")] <- msp_s4f_grid(bracket[c("x", "out")], "left")
    bracket[c("top", "bottom", "stem")] <- msp_s4f_grid(bracket[c("top", "bottom", "stem")], "top")
    connector <- connector / MSP_S4F_PLACE[["scale"]]
  }
  rows <- lapply(seq_along(MSP_PCA_ROWS), function(i) {
    name <- unname(msp_cell_types)[i]
    grid::grobTree(
      msp_page_text(name, left - 4.67, MSP_PCA_ROWS[i] - MSP_PCA_LIFT + .358 * 8, 8,
        colour = unname(CELLTYPE_COLORS[names(msp_cell_types)[i]]), hjust = 1),
      msp_page_line(c(left - 2.49, left), rep(MSP_PCA_ROWS[i] - MSP_PCA_LIFT, 2L), MSP_PCA_RULE))
  })
  c(rows, list(
    msp_page_text(names(colour)[1L], legend_x[1L], 7.57, 9, colour = unname(colour[1L])),
    msp_page_text(names(colour)[2L], legend_x[2L], 7.57, 9, colour = unname(colour[2L])),
    msp_page_text(names(colour)[1L], MSP_PCA_VOLCANO[["left"]], 325.25, 7.5, colour = unname(colour[1L])),
    msp_page_text(names(colour)[2L], MSP_PCA_VOLCANO[["right"]], 325.25, 7.5, colour = unname(colour[2L]), hjust = 1),
    msp_page_line(MSP_PCA_FRAME[c("left", "right", "right", "left", "left")],
      MSP_PCA_FRAME[c("top", "top", "bottom", "bottom", "top")], MSP_PCA_RULE),
    msp_page_bracket(bracket[["x"]], bracket[c("top", "bottom")], arm = -2.81, line = connector),
    msp_page_line(c(bracket[["x"]], rep(bracket[["out"]], 2L)),
      c(rep(bracket[["stem"]], 2L), MSP_PCA_FRAME[["top"]]), connector)),
    if (chromosome) NULL else list(msp_page_text("Density per cell type", 139.15, 75.21, 9, hjust = .5, rot = -90)))
}

# The gene names of the two volcanoes, at fixed positions: label_x and label_y are the anchor in SD units and
# -log10(p), hjust says which end of the name sits there, lead_x and lead_y start the leader somewhere other
# than beside the name, and lead = FALSE leaves the leader out where the name already touches its point.
msp_pca_labels <- function(chromosome) {
  if (chromosome) data.frame(
    ID = c("Xist", "Tsix", "Kdm6a", "Kdm5d", "Uty", "Ddx3y"),
    label_x = c(-2.841, -3.061, -2.201, 1.522, 2.411, 2.155),
    label_y = c(23.733, 18.375, 15.076, 25.605, 25.590, 22.747),
    hjust = c(0, 0, 0, 1, 0, 0), lead = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE),
    lead_x = c(NA, NA, NA, NA, NA, 2.215), lead_y = c(NA, NA, NA, NA, NA, 23.636))
  else data.frame(
    ID = c("Cyp2b13", "Cyp2b9", "Stambpl1", "Mup20", "Slco1a1", "Cyp2d9"),
    label_x = c(-4.265, -2.164, -2.540, 2.151, 2.466, 2.606),
    label_y = c(26.687, 26.169, 22.481, 26.329, 23.790, 23.123),
    hjust = c(0, 0, 0, 1, 1, 0), lead = rep(TRUE, 6L),
    lead_x = c(-3.248, NA, -1.047, NA, NA, 3.313), lead_y = c(26.114, NA, 23.108, NA, NA, 23.724))
}

# Where the two plots go on the page, so that their panels land on the rectangles above. The offsets are the room
# each plot keeps outside its panel for ticks, tick labels and axis titles; they do not change with the page.
msp_pca_regions <- function(chromosome) {
  left <- MSP_PCA_RIDGE[[if (chromosome) "left_2B" else "left_2C"]]
  ridge <- c(0, 0, 0, 23.32)         # left, top, right, bottom room outside the panel
  volcano <- c(14.09, 0, 0, 18.19)
  region <- function(panel, room) c(panel[1L] - room[1L], panel[2L] - room[2L],
    panel[3L] - panel[1L] + room[1L] + room[3L], panel[4L] - panel[2L] + room[2L] + room[4L])
  list(region(c(left, MSP_PCA_RIDGE[["top"]], left + MSP_PCA_RIDGE[["width"]], MSP_PCA_RIDGE[["bottom"]]), ridge),
    region(unname(MSP_PCA_VOLCANO[c("left", "top", "right", "bottom")]), volcano))
}

# Figure 2B: the PC1 ridges alone, on a page of their own. Figure S4F and old Figure 2C carried the ridges above a
# volcano; Figure 2B is the ridge half only, 16 pt wider than the artwork's and with its own words. Data,
# density and colours are the ones msp_expression_pca() draws for old 2C; the page and the labels are new.
MSP_2B_PAGE <- c(width = 137, height = 154)
MSP_2B_LEFT <- 32; MSP_2B_RIGHT <- 134        # the ends of the x axis on that page
MSP_2B_PITCH <- 22.6                          # row to row
MSP_2B_ROWS <- 122 - MSP_2B_PITCH * (4:0)     # the five row baselines
# James, 1 January 2027: the x axis title is one PLAIN line, "PC1 score". That is a deliberate exception to
# msp_theme's habit of a bold keyword in an axis title; the assay is named in Figure 2A and in the legend.
MSP_2B_TITLE_BASELINE <- 142.0

msp_figure_2b_pca <- function(io, paths) {
  d <- msp_rna_pca(io, paths, pooled = FALSE)
  d$group <- d$gonadal_type
  stopifnot(setequal(d$group, c("Ovaries", "Testes")), !anyDuplicated(d$sample))
  d$cell <- factor(msp_cell_types[d$cell_type], levels = rev(msp_cell_types))
  d$in_display_range <- abs(d$PC1) <= MSP_PCA_PC1
  # How far apart the two gonadal sexes stand per cell type, over mice: the panel shows densities, so the
  # separation is written out beside it rather than read off the picture.
  stats <- do.call(rbind, lapply(names(msp_cell_types), function(ct) {
    x <- d$PC1[d$cell_type == ct & d$group == "Testes"]; y <- d$PC1[d$cell_type == ct & d$group == "Ovaries"]
    w <- stats::wilcox.test(x, y, exact = TRUE); auc <- unname(w$statistic) / length(x) / length(y)
    sp <- sqrt(((length(x) - 1) * stats::var(x) + (length(y) - 1) * stats::var(y)) / (length(x) + length(y) - 2))
    data.frame(cell_type = ct, n_ovaries = length(y), n_testes = length(x), mean_ovaries = mean(y), mean_testes = mean(x),
      cohens_d = (mean(x) - mean(y)) / sp, auc_testes_above_ovaries = auc, wilcoxon_p = w$p.value,
      outside_axis = sum(d$cell_type == ct & !d$in_display_range))
  }))
  stats$wilcoxon_q <- stats::p.adjust(stats$wilcoxon_p, "BH")
  print(stats, digits = 3, row.names = FALSE)
  pitch <- MSP_2B_PITCH
  ridges <- ggplot2::ggplot(d, ggplot2::aes(PC1, cell, fill = group)) +
    ggridges::geom_density_ridges(scale = .808, alpha = .7, colour = NA) +
    ggplot2::scale_fill_manual(values = GONADAL_COLORS, guide = "none") + ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::scale_x_continuous(breaks = c(-100, 0, 100), labels = msp_minus, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0, .838))) +
    ggplot2::coord_cartesian(xlim = c(-1, 1) * MSP_PCA_PC1) +
    msp_theme(8) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(),
      axis.text = ggplot2::element_text(size = 7), axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      axis.ticks.length = grid::unit(2.27, "bigpts"), panel.background = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(linewidth = msp_pt_to_linewidth(MSP_PCA_RULE)))
  # the room the plot keeps under its panel for ticks and tick labels
  grDevices::cairo_pdf(tempfile(fileext = ".pdf", tmpdir = tempdir()), family = manuscript_panel_font)
  g <- ggplot2::ggplotGrob(ridges); at <- g$layout[g$layout$name == "panel", ]
  h <- grid::convertHeight(g$heights, "bigpts", valueOnly = TRUE); w <- grid::convertWidth(g$widths, "bigpts", valueOnly = TRUE)
  grDevices::dev.off()
  below <- sum(h[-seq_len(at$b)]); beside <- sum(w[seq_len(at$l - 1L)])
  names_pt <- vapply(GONADAL_LABELS[c("Ovaries", "Testes")], function(label)
    attr(msp_sex_text(label, grid::unit(0, "npc"), grid::unit(0, "npc"), 7), "width_pt"), 0)
  mid <- (MSP_2B_LEFT + MSP_2B_RIGHT) / 2; start <- mid - (sum(names_pt) + 7) / 2 + c(0, names_pt[[1L]] + 7)
  furniture <- c(lapply(seq_along(MSP_2B_ROWS), function(i) grid::grobTree(
      msp_page_text(unname(msp_cell_types)[i], MSP_2B_LEFT - 4.67, MSP_2B_ROWS[i] - MSP_PCA_LIFT + .358 * 7, 7,
        colour = unname(CELLTYPE_COLORS[names(msp_cell_types)[i]]), hjust = 1),
      msp_page_line(c(MSP_2B_LEFT - 2.27, MSP_2B_LEFT), rep(MSP_2B_ROWS[i] - MSP_PCA_LIFT, 2L), MSP_PCA_RULE))),
    lapply(1:2, function(i) msp_sex_text(GONADAL_LABELS[[c("Ovaries", "Testes")[i]]], msp_x(start[i]), msp_y(7.7), 7,
      GONADAL_COLORS[[c("Ovaries", "Testes")[i]]], hjust = 0)),
    list(msp_page_text("Density per cell type", 7, (MSP_2B_ROWS[1L] + MSP_2B_ROWS[5L]) / 2 - 10, 8, hjust = .5, rot = 90),
      msp_page_text("PC1 score", mid, MSP_2B_TITLE_BASELINE, 8, hjust = .5)))
  top <- MSP_2B_ROWS[1L] - .838 * pitch
  p <- msp_page(MSP_2B_PAGE[["width"]], MSP_2B_PAGE[["height"]], furniture, ridges,
    c(MSP_2B_LEFT - beside, top, MSP_2B_RIGHT - MSP_2B_LEFT + beside, MSP_2B_ROWS[5L] - top + below))
  msp_panel(p, list(PC1 = d, separation = stats), msp_page_mm(MSP_2B_PAGE[["width"]]), msp_page_mm(MSP_2B_PAGE[["height"]]), "transparent")
}

msp_expression_pca <- function(panel, io, paths) {
  if (panel == "2B") return(msp_figure_2b_pca(io, paths))
  if (panel == "cell_type_pseudobulk_pca") {
    fit <- msp_rna_pca(io, paths, pooled = TRUE)
    points <- fit$points
    centres <- stats::aggregate(cbind(PC1, PC2) ~ cell_type, data = points, FUN = mean)
    centres$label <- unname(msp_cell_types[centres$cell_type])
    p <- ggplot2::ggplot(points, ggplot2::aes(PC1, PC2, colour = cell_type)) +
      ggplot2::geom_point(size = 1, alpha = .66) + msp_labels(centres, ggplot2::aes(PC1, PC2, label = label, colour = cell_type)) +
      ggplot2::scale_colour_manual(values = CELLTYPE_COLORS, guide = "none") +
      ggplot2::labs(x = sprintf("PC1 (%.0f%%)", fit$variance$percent[1L]),
        y = sprintf("PC2 (%.0f%%)", fit$variance$percent[2L])) + msp_theme()
    return(msp_panel(p, list(points = points, variance = fit$variance), 88, 62))
  }
  chromosome <- panel == "S4F"
  colour <- if (chromosome) ALLOSOME_COLORS else GONADAL_COLORS
  contrast <- if (chromosome) "XY vs XX" else "Testes vs Ovaries"
  d <- msp_rna_pca(io, paths, pooled = FALSE)
  d$group <- if (chromosome) d$allosome_type else d$gonadal_type
  stopifnot(all(d$group %in% names(colour)))
  d$cell <- factor(msp_cell_types[d$cell_type], levels = rev(msp_cell_types))
  d$in_display_range <- abs(d$PC1) <= MSP_PCA_PC1
  # Ridge height as a share of the row spacing. old 2C's ridges are the shorter ones: at .9 the top row would
  # reach the group names and, because it would then set the top of the plot, push the five rows of old 2C out of
  # line with those of S4F. .808 is the height in the artwork, and leaves the rows of the two panels level.
  ridges <- ggplot2::ggplot(d, ggplot2::aes(PC1, cell, fill = group)) +
    ggridges::geom_density_ridges(scale = if (chromosome) .9 else .808, alpha = .7, colour = NA) +
    ggplot2::scale_fill_manual(values = colour, guide = "none") + ggplot2::labs(x = "PC1 score", y = NULL) +
    ggplot2::scale_x_continuous(breaks = c(-100, 0, 100), labels = msp_sparse_labels(c(-100, 0, 100)),
      expand = c(0, 0)) +
    # The bottom row sits on the x axis and the headroom above the top one is fixed, so that the five rows of S4F
    # and old 2C stand at the same heights, 27.28 pt apart, as they do in the artwork.
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0, .838))) +
    ggplot2::coord_cartesian(xlim = c(-1, 1) * MSP_PCA_PC1) +
    msp_theme() + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(),
      axis.text = ggplot2::element_text(size = 8), axis.title = ggplot2::element_text(size = 9),
      # The row names and their ticks are furniture, lifted off the baselines as the artwork placed them.
      axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      axis.ticks.length = grid::unit(2.92, "bigpts"), panel.background = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(margin = ggplot2::margin(t = 2.05)),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 2.62)),
      panel.grid.major.y = ggplot2::element_line(linewidth = msp_pt_to_linewidth(MSP_PCA_RULE)))
  genes <- if (chromosome) c("Xist", "Tsix", "Kdm6a", "Kdm5d", "Uty", "Ddx3y") else
    c("Cyp2b13", "Cyp2b9", "Stambpl1", "Mup20", "Slco1a1", "Cyp2d9")
  # "Difference (SD)", not "log2FC": the saved column is a difference of mean
  # per-gene z-scores (see msp_rna_effects in saved_panels_common.R, 24 December 2026).
  volcano <- msp_volcano(msp_rna_effects(io, paths, contrast), "Difference (SD)", colour,
    probability = "P.Value", label_ids = genes, cap = 25, italic = TRUE, first_submission = TRUE,
    placement = msp_pca_labels(chromosome))
  # The names are set at fixed places. One without a leader has to stay at its point, or it names nothing.
  named <- merge(volcano$data, msp_pca_labels(chromosome), by = "ID")
  stopifnot("A gene name without a leader has moved away from its point" = all(named$lead |
    (abs(named$plot_effect - named$label_x) < 1 & abs(named$plot_logp - named$label_y) < 1.6)))
  volcano$plot <- volcano$plot + ggplot2::theme(plot.margin = ggplot2::margin(),
    axis.text = ggplot2::element_text(size = 7.5), axis.title = ggplot2::element_text(size = 8.44),
    axis.ticks.length = grid::unit(1.13, "bigpts"), panel.background = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(margin = ggplot2::margin(t = .88)),
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 1.425)),
    axis.text.y = ggplot2::element_text(margin = ggplot2::margin(r = .85)),
    # Only nought and 25 carry a y label, so the title stands in beside them, as the artwork set it.
    axis.title.y = ggplot2::element_text(size = 8.44, angle = 90, margin = ggplot2::margin(r = -4.05)))
  p <- msp_page(MSP_PCA_PAGE[["width"]], MSP_PCA_PAGE[["height"]], msp_pca_furniture(chromosome, colour),
    list(ridges, volcano$plot), msp_pca_regions(chromosome))
  msp_panel(p, list(PC1 = d, volcano = volcano$data),
    msp_page_mm(MSP_PCA_PAGE[["width"]]), msp_page_mm(MSP_PCA_PAGE[["height"]]), "transparent")
}

# old Figure 2D keeps the first-submission form held in FCGL_Fig2.ai: two-line axis titles with the cohort
# in bold, ticks every ten and every five with only the ends and nought labelled, and the correlation on a leader
# down to the fitted line. Its page is the footprint of that artwork. S4E, drawn by the same function, is unchanged.
MSP_AGREEMENT_PAGE <- c(width = 197, height = 178)
# The y title of old 2D runs along the panel's height, and the page is 178 pt tall. Measured on
# 28 December 2026 from the rendered panel: the title is centred 73.3 pt below the page top and the
# x tick labels start 145.2 pt below it, so no line of it may be longer than 2 * min(73.3 - 1.5,
# 145.2 - 73.3) = 143.4 pt.
MSP_2D_Y_TITLE_PT <- 143.4

msp_expression_agreement <- function(panel, io, paths) {
  gdx <- panel == "old_2D"
  label_genes <- c("Cyp2b9", "Cyp2b13", "Stambpl1", "Cyp2d9", "Slco1a1", "Mup20")
  if (gdx) {
    f <- io$csv(file.path(paths$rna, "tval_full_df.csv"))
    g <- io$csv(file.path(paths$rna, "gdxrh/gdhxr_groups_tval_df.csv"))
    msp_require(f, "Testes vs Ovaries_tval_Hepatocytes", "ID")
    msp_require(g, "testes_gonadosectomy", "ID")
    d <- merge(data.frame(ID = f$ID, RNA = f[["Testes vs Ovaries_tval_Hepatocytes"]]),
      data.frame(ID = g$ID, reference = g$testes_gonadosectomy), by = "ID")
    # 28 December 2026: the panel has to read as a positive relationship. The saved contrast is
    # signed GDX - sham, which is the only reason the correlation came out negative; negating it
    # gives sham - GDX, the direction the figure legend names. Nothing but the sign moves:
    # r is the same number with the opposite sign (-0.54 -> 0.54) and its p value is untouched,
    # so the test has not changed. Every hand-placed y below is mirrored with the data, so each
    # gene name stays on its own point and the panel is the vertical mirror of the one it replaces.
    d$reference <- -d$reference
  } else {
    d <- io$csv(file.path(paths$rna, "proteomics_rna_concordance.csv"))
    msp_require(d, c("RNA", "proteo"), "ID")
    d$reference <- d$proteo
  }
  d <- d[stats::complete.cases(d[c("RNA", "reference")]), ]
  cor <- stats::cor.test(d$RNA, d$reference)
  summary <- data.frame(n = nrow(d), r = unname(cor$estimate), p = cor$p.value)
  # Both axes are held inside the drawn range, as in the artwork of old 2D and as S4E already did on x. The
  # correlation above is of the saved t values, before either cap. 23 December 2026: old 2D capped x again, so that
  # Cyp2b9, Cyp2b13, Cyp2d9 and Mup20, all beyond 25, are drawn where their labels point.
  d$plot_x <- pmax(-25, pmin(25, d$RNA))
  cap <- if (gdx) 10 else 30
  d$plot_y <- pmax(-cap, pmin(cap, d$reference))
  d$group <- ifelse(d$RNA < 0, "Ovaries", "Testes")
  d$labelled <- gdx & d$ID %in% label_genes
  p <- ggplot2::ggplot(d, ggplot2::aes(plot_x, plot_y)) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = if (gdx) 1.392 else .62, stroke = 0,
      alpha = if (gdx) 1 else .60) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "black",
      fill = if (gdx) "grey60" else "grey65", linewidth = if (gdx) msp_pt_to_linewidth(.187) else .38) +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") + msp_theme()
  if (gdx) {
    # Fixed label positions, as the artwork set them: repulsion against 20,000 points piled the names on the cloud.
    placement <- data.frame(
      ID = label_genes,
      label_x = c(-20.945, -20.945, -26.917, 25.297, 12.448, 27.196),
      # Mirrored in y with the contrast on 28 December 2026, so each name keeps its own point.
      label_y = c(-9.877, -8.563, -1.408, 1.396, 8.692, 8.715),
      hjust = c(0, 0, 0, 1, 1, 1),
      lead_x = c(NA, NA, -25.293, NA, NA, 24.120), lead_y = c(NA, NA, -1.939, NA, NA, 9.215))
    trend <- stats::coef(stats::lm(plot_y ~ plot_x, data = d))
    y_title_lines <- c("GDX", "gonadal sex bias (t-statistic)")
    stopifnot(setequal(placement$ID, d$ID[d$labelled]),
      "old Figure 2D no longer reads as a positive relationship" = summary$r > 0,
      "A line of old Figure 2D's y title is longer than the page is tall" =
        max(vapply(y_title_lines, msp_width_pt, numeric(1), 8.93)) < MSP_2D_Y_TITLE_PT,
      "The leader of r in old Figure 2D misses the fitted line" = abs(trend[[1L]] + trend[[2L]] * 13.82 - 3.37) < .3,
      "Genes of old Figure 2D lie over the r value" = !any(d$plot_x > 15 & d$plot_y < -2.9 & d$plot_y > -5))
    p <- p + msp_placed_labels(transform(d, category = group), placement, "ID", "plot_x", "plot_y",
      GONADAL_COLORS, gap = .25, size = 7.93, face = "italic", line = msp_pt_to_linewidth(.258)) +
      # The correlation sits in the empty lower right, on a leader up to the fitted line: the corner
      # it stood in before the contrast was flipped, mirrored with everything else the panel draws.
      ggplot2::annotate("segment", x = 16.53, y = -2.89, xend = 13.82, yend = 3.37, colour = "black",
        linewidth = msp_pt_to_linewidth(.258)) +
      # A typographic minus, not a hyphen, in the FORMAT and not only in today's value: r is
      # positive now, so nothing prints it, and the house rule has to survive the next sign change.
      ggplot2::annotate("text", x = 15.82, y = -3.56, hjust = 0, parse = TRUE,
        label = sprintf("italic(r)*\" = %s\"", sub("^-", "\u2212", formatC(summary$r, digits = 2L, format = "f"))),
        family = manuscript_panel_font, size = 8.93, size.unit = "pt") +
      ggplot2::scale_x_continuous(breaks = seq(-20, 20, 10), labels = msp_sparse_labels(c(-20, 0, 20))) +
      ggplot2::scale_y_continuous(breaks = seq(-10, 10, 5), labels = msp_sparse_labels(c(-10, 0, 10))) +
      # The gene names sit outside the cloud, two of them past the cap; the limits are the capped data, so that
      # the names cannot stretch the axes. Every name is drawn inwards, so none of them is cut.
      ggplot2::coord_cartesian(xlim = c(-25, 25), ylim = c(-10, 10)) +
      ggplot2::labs(x = msp_axis_title("Four Core Genotypes", "gonadal sex bias (t-statistic)", second_line = TRUE),
        # The form of the x title, as in Figure 1C (30 December 2026). GDX is defined in the figure legend, which
        # also says which way the contrast runs (sham minus GDX); the axis no longer does.
        y = msp_axis_title("GDX", "gonadal sex bias (t-statistic)", second_line = TRUE)) +
      msp_markdown_titles(lineheight = 1.2) +
      ggplot2::theme(plot.margin = ggplot2::margin(), axis.ticks.length = grid::unit(1.794, "bigpts"),
        axis.text = ggplot2::element_text(size = 7.93), axis.title = ggplot2::element_text(size = 8.93),
        panel.background = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(margin = ggplot2::margin(r = 1.2)),
        axis.title.x = ggtext::element_markdown(size = 8.93, lineheight = 1.2,
          margin = ggplot2::margin(t = 1.38)),
        # Only the ends and nought carry a y label, so the title stands in beside them, as the artwork set it.
        axis.title.y = ggtext::element_markdown(size = 8.93, angle = 90, lineheight = 1.2,
          margin = ggplot2::margin(r = -3.99)))
    d$in_display_range <- abs(d$RNA) <= 25
    page <- msp_page(MSP_AGREEMENT_PAGE[["width"]], MSP_AGREEMENT_PAGE[["height"]], list(), p,
      c(1.877, 1.474, 193.879, 174.713))
    return(msp_panel(page, list(points = d, correlation = summary),
      msp_page_mm(MSP_AGREEMENT_PAGE[["width"]]), msp_page_mm(MSP_AGREEMENT_PAGE[["height"]]), "transparent"))
  }
  p <- p + ggplot2::annotate("text", x = -Inf, y = Inf, label = sprintf("Pearson r = %.2f", summary$r),
      hjust = -.1, vjust = 1.3, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::labs(x = "FCG hepatocyte gonadal sex bias (t)", y = "Bulk-liver protein sex bias (t)")
  msp_panel(p, list(points = d, correlation = summary), 62, 58)
}

msp_pathway_heatmap <- function(io, paths) {
  terms <- c(GOCC_RIBOSOMAL_SUBUNIT = "Ribosome", GOBP_REGULATION_OF_IMMUNE_RESPONSE = "Immune response",
    GOMF_ESTROGEN_2_HYDROXYLASE_ACTIVITY = "Estrogen 2 hydroxylase",
    GOMF_TESTOSTERONE_16_ALPHA_HYDROXYLASE_ACTIVITY = "Testosterone 16α hydroxylase",
    GOMF_TESTOSTERONE_16_BETA_HYDROXYLASE_ACTIVITY = "Testosterone 16β hydroxylase")
  prefix <- "Testes vs Ovaries_tval_"
  d <- as.data.frame(io$rdata(file.path(paths$rna, "pathways/pathway_scores_df_all.RData"), "pathway_results"))
  d <- d[d$source %in% names(terms) & startsWith(d$condition, prefix), ]
  d$cell_type <- substring(d$condition, nchar(prefix) + 1L)
  stopifnot(nrow(d) == length(terms) * length(msp_cell_types), !anyDuplicated(d[c("source", "cell_type")]),
    setequal(d$cell_type, names(msp_cell_types)), all(is.finite(d$score)))
  d$cell <- factor(msp_cell_types[d$cell_type], levels = msp_cell_types)
  d$pathway <- factor(terms[d$source], levels = rev(terms))
  d$display_score <- pmax(-20, pmin(20, d$score))
  p <- ggplot2::ggplot(d, ggplot2::aes(cell, pathway, fill = display_score)) +
    ggplot2::geom_tile(colour = "grey82", linewidth = .24) +
    ggplot2::scale_y_discrete(position = "right") +
    ggplot2::scale_fill_gradient2(low = GONADAL_COLORS[["Ovaries"]], high = GONADAL_COLORS[["Testes"]],
      mid = "white", limits = c(-20, 20), breaks = c(-20, 0, 20), name = "ULM score",
      guide = ggplot2::guide_colourbar(display = "rectangles")) +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
  msp_panel(p, d, 112, 41)
}

# Page x, in points, where a value on a plot's x axis falls once the plot is placed in
# region = c(left, top, width, height) of an msp_page(). Used to hang page furniture on the axis itself
# instead of on an offset measured off the artwork: the plot is measured as it is drawn - after
# msp_type_rules(), on a device of the page's own size, so the Arial metrics are the printed ones - and
# the answer follows the data, so a wider logFC range moves the furniture with the axis. In the gtable the
# panel is the single null-width column; every other column is a fixed width, so the panel's own width is
# whatever the region has left over once those are taken off.
msp_page_x_of_data <- function(plot, region, value, page_width, page_height) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = msp_page_mm(page_width) / 25.4, height = msp_page_mm(page_height) / 25.4,
    family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  drawn <- msp_type_rules(plot)
  g <- ggplot2::ggplotGrob(drawn)
  panel <- g$layout[g$layout$name == "panel", ]
  elastic <- which(grid::unitType(g$widths) == "null")
  stopifnot(nrow(panel) == 1L, panel$l == panel$r, length(elastic) == 1L, elastic == panel$l)
  fixed <- vapply(seq_along(g$widths), function(i) if (i == elastic) 0 else
    grid::convertWidth(g$widths[i], "bigpts", valueOnly = TRUE), numeric(1L))
  inner <- region[3L] - sum(fixed)
  range <- ggplot2::ggplot_build(drawn)$layout$panel_params[[1L]]$x.range
  stopifnot(inner > 0, range[2L] > range[1L])
  region[1L] + sum(fixed[seq_len(panel$l - 1L)]) + inner * (value - range[1L]) / (range[2L] - range[1L])
}

msp_xenium <- function(panel, io, paths) {
  sex_file <- file.path(dirname(paths$xenium), "Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx")
  sex <- io$sheet(sex_file, "All_Hepatocytes_Sex")
  panel_genes <- io$csv(paths$xenium_panel)
  genes <- unique(panel_genes$Gene[panel_genes$Reason == "gdg"])
  msp_require(sex, c("logfoldchanges", "pvals_adj"), "names")
  d <- subset(sex, names %in% genes)
  names(d)[names(d) == "names"] <- "gene"
  msp_require(d, "logfoldchanges", "gene")
  stopifnot(all(is.finite(d$logfoldchanges)), all(is.finite(d$pvals_adj) & d$pvals_adj >= 0 & d$pvals_adj <= 1))
  threshold <- .5
  if (panel == "2D") {
    d$plot_effect <- pmax(-5, pmin(5, d$logfoldchanges))
    d$plot_logq <- pmin(200, -log10(pmax(d$pvals_adj, .Machine$double.xmin)))
    # 2D carries the same curved threshold lines as the S4F and old 2C volcanoes.
    # msp_volcano()'s gate, in this panel's own rotated axes: the significance axis runs across and the
    # fold change up, so the curve is read as x = gate(y) rather than y = gate(x). The function is the
    # one volcano_nice() uses and S4F and old 2C draw, with the same two constants - the 0.05 significance
    # line and an asymptote at the fold-change cut-off. In msp_volcano that asymptote is a tenth of the
    # effect axis, which here is 5, so it is 0.5: the same number this panel already used as its
    # straight cut-off, and the curve is therefore a tightening of the old rule rather than a different
    # one. Nothing passes now that did not pass before; genes just over 0.5 with a marginal q drop out.
    gate_p <- -log10(.05)
    gate <- function(f) abs(gate_p - 1 + abs(f) / (abs(f) - threshold))
    d$group <- ifelse(abs(d$logfoldchanges) > threshold & d$plot_logq > gate(d$logfoldchanges),
      ifelse(d$logfoldchanges < 0, "Ovaries", "Testes"), "Other")
    examples <- d[d$group != "Other", ]
    examples$label_effect <- numeric(nrow(examples))
    if (nrow(examples)) {
      examples <- do.call(rbind, lapply(split(examples, examples$group), function(x) {
        x <- head(x[order(-abs(x$logfoldchanges)), ], 5L)
        x <- x[order(x$logfoldchanges), ]
        limits <- if (x$group[1L] == "Ovaries") c(-4.75, -2.2) else c(1.75, 4.5)
        x$label_effect <- seq(limits[1L], limits[2L], length.out = nrow(x))
        x
      }))
    }
    d$labelled <- d$gene %in% examples$gene
    d <- d[order(d$group != "Other"), ]
    # The curve is drawn from the fold change at which it crosses x = 206, where the old right-angle
    # gate began, out to the top and bottom of the frame, so it spans the panel without being cut.
    # Solving gate(f) = 206 for f: f = k * threshold / (k - 1) with k = 206 - gate_p + 1.
    gate_start <- local({ k <- 206 - gate_p + 1; k * threshold / (k - 1) })
    fold <- seq(gate_start, 5.1, length.out = 500L)
    gate_curve <- data.frame(x = c(gate(rev(fold)), gate(fold)), y = c(-rev(fold), fold),
      side = rep(c("Ovaries", "Testes"), each = length(fold)))
    stopifnot(
      "Figure 2D's gate starts at the right-hand edge the old square gate started at" =
        abs(max(gate_curve$x) - 206) < .5,
      "Every gene Figure 2D colours is on the significant side of its own gate" =
        all(d$plot_logq[d$group != "Other"] > gate(d$logfoldchanges[d$group != "Other"])),
      "Figure 2D's curved gate admits no gene the straight cut-offs rejected" =
        all(d$pvals_adj[d$group != "Other"] < .05))
    # Bold: the genes whose Xenium images are shown in Figure 2E.
    examples$face <- ifelse(examples$gene %in% c("Cyp2b9", "C8a"), "bold.italic", "italic")
    p <- ggplot2::ggplot(d, ggplot2::aes(plot_logq, plot_effect, colour = group)) +
      # The curved gate, in the weight and colour Figure S4F and old Figure 2C draw theirs (msp_volcano's
      # first_submission branch: solid black at 70 per cent, and 0.2 pt since 28 December 2026),
      # so the three volcanoes of Figure 2 carry one line at the house rule weight.
      ggplot2::geom_line(data = gate_curve, ggplot2::aes(x, y, group = side), inherit.aes = FALSE,
        colour = "black", alpha = .7, linewidth = msp_pt_to_linewidth(.2)) +
      ggplot2::geom_point(size = 1.1) +
      ggplot2::geom_segment(data = examples, ggplot2::aes(x = 154, y = label_effect, xend = plot_logq, yend = plot_effect), linewidth = .23) +
      ggplot2::geom_text(data = examples, ggplot2::aes(x = 149, y = label_effect, label = gene, fontface = face), size = 7,
        size.unit = "pt", hjust = 1, family = manuscript_panel_font, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Other = "grey60"), guide = "none") +
      msp_y_end_symbols("female", "male", left = 7.5 * 72 / 25.4) +
      ggplot2::scale_x_continuous(position = "top", breaks = seq(0, 200, 50), labels = msp_sparse_labels(c(0, 100, 200))) +
      ggplot2::scale_y_reverse(breaks = seq(-5, 5, 2.5), labels = msp_sparse_labels(c(-5, 0, 5))) +
      ggplot2::coord_cartesian(xlim = c(-5, 210), ylim = c(5.1, -5.1), expand = FALSE, clip = "off") +
      ggplot2::labs(x = "\u2212log10(adjusted p)", y = "logFC") +
      msp_theme() + ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"), axis.title.x.top = ggplot2::element_text(hjust = 1))
    return(msp_panel(p, list(points = d, labels = examples[names(examples) != "face"]), msp_page_mm(101), 53.5))
  }
  zone <- io$sheet(paths$xenium, "Portal_vs_Central")
  msp_require(zone, c("logfoldchanges", "pvals_adj"), "names")
  d <- dplyr::inner_join(d, data.frame(gene = zone$names, zonation_logfc = zone$logfoldchanges,
    zonation_q = zone$pvals_adj), by = "gene")
  d$sex_logfc <- -d$logfoldchanges
  zone_class <- ifelse(abs(d$zonation_logfc) > threshold, ifelse(d$zonation_logfc > 0, "PP", "PC"), "")
  sex_class <- ifelse(abs(d$sex_logfc) > threshold, ifelse(d$sex_logfc > 0, "Ovaries", "Testes"), "")
  d$category <- ifelse(zone_class != "" & sex_class != "", paste(sex_class, zone_class),
    ifelse(zone_class != "" | sex_class != "", paste0(zone_class, sex_class, " only"), "Other"))
  d$labelled <- FALSE
  for (context in names(msp_zonal_colours)) {
    ix <- which(d$category == context)
    d$labelled[head(ix[order(-abs(d$zonation_logfc[ix]) - abs(d$sex_logfc[ix]))], 3L)] <- TRUE
  }
  # Fixed label positions, clear of the points and threshold lines.
  placement <- data.frame(
    gene = c("Tafa2", "Slc22a27", "Cyp2c38", "Nipal1", "Sybu", "Stambpl1", "Lama3", "Abcg2", "Slco1a1", "Ncam2", "Col5a3", "Chrm3"),
    label_x = c(-2.5, -1.28, -4.35, 1.02, .92, 3.5, -1.5, -2.02, -2.04, 2.77, 1.12, 2.92),
    label_y = c(4.97, 4.06, 1.11, 4.85, 3.95, 3.25, -.98, -1.67, -2.45, -1.05, -2.2, -2.98),
    hjust = c(1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1),
    lead_x = c(NA, NA, NA, NA, NA, 2.3, NA, NA, NA, NA, NA, NA), lead_y = c(NA, NA, NA, NA, NA, 2.9, NA, NA, NA, NA, NA, NA))
  stopifnot(setequal(placement$gene, d$gene[d$labelled]))
  # Aox3, the gene of the images in Figure 4C, passes the sex threshold only and is named in black.
  aox3 <- data.frame(gene = "Aox3", label_x = .72, label_y = -3.75, hjust = 0)
  stopifnot("Aox3 of Figure 4A has left its group" = identical(d$category[d$gene == "Aox3"], "Testes only"))
  colours <- c(Other = "#DEDEDE", `PP only` = "#D3D3D3", `PC only` = "#C3C3C3",
    `Ovaries only` = "#EABDB9", `Testes only` = "#BBCAF0", msp_zonal_colours)
  d <- d[order(match(d$category, names(colours))), ]
  p <- ggplot2::ggplot(d, ggplot2::aes(zonation_logfc, sex_logfc, colour = category)) +
    ggplot2::geom_vline(xintercept = c(-threshold, threshold), linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_hline(yintercept = c(-threshold, threshold), linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(size = 1.05) +
    msp_placed_labels(d, placement, "gene", "zonation_logfc", "sex_logfc", colours, gap = .06, size = 7, face = "italic") +
    msp_placed_labels(d, aox3, "gene", "zonation_logfc", "sex_logfc", "black", gap = .06, size = 7, face = "italic") +
    # First-submission corner labels: they name the end of the zonation axis each corner belongs to,
    # red above the sex-bias threshold (ovaries) and blue below it (testes).
    msp_zone_corner_labels() +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    # Each axis is symmetric about 0, as in 3H.
    ggplot2::scale_x_continuous(breaks = seq(-4, 4, 2), labels = msp_sparse_labels(c(-4, 0, 4))) +
    ggplot2::scale_y_continuous(breaks = seq(-8, 8, 2), labels = msp_sparse_labels(c(-8, -4, 0, 4, 8))) +
    ggplot2::coord_cartesian(xlim = c(-1, 1) * max(abs(d$zonation_logfc)), ylim = c(-1, 1) * max(abs(d$sex_logfc))) +
    ggplot2::labs(x = msp_axis_title("Zonation", "bias (logFC)"), y = msp_axis_title("Sex", "bias (logFC)")) + msp_theme()
  # The XENIUM heading names both Xenium panels, so it is drawn at the start of their row by connectors_4() in
  # scripts/reports/figure_connectors.R (29 December 2026). The plot keeps the 181 x 172 pt of its own page.
  page_width <- 181
  page_height <- 194
  region <- c(0, 22, 181, 172)
  msp_panel(msp_page(page_width, page_height, list(), p, region), d,
    msp_page_mm(page_width), msp_page_mm(page_height), "transparent")
}

msp_expression <- function(panel, io, paths) {
  if (panel %in% c("2B", "S4F", "old_2C", "cell_type_pseudobulk_pca")) return(msp_expression_pca(panel, io, paths))
  if (panel %in% c("old_2D", "S4E")) return(msp_expression_agreement(panel, io, paths))
  if (panel %in% c("2D", "xenium_sex_against_zonation")) return(msp_xenium(panel, io, paths))
  if (panel == "S3I") return(msp_pathway_heatmap(io, paths))
  if (panel == "xx_testes_vs_ovaries_hepatocyte_genes") {
    result <- msp_volcano(msp_rna_effects(io, paths, "XXT vs XXO"), "Difference, XXT vs XXO (SD)",
      stats::setNames(unname(GONADAL_COLORS), c("XXO", "XXT")), probability = "P.Value", cap = 25)
  } else {
    genes <- io$csv(paths$xenium_panel)
    effects <- msp_rna_effects(io, paths, "Testes vs Ovaries")
    effects <- effects[effects$ID %in% genes$Gene[genes$Reason != "cell type marker"], ]
    result <- msp_volcano(effects, "FCG hepatocyte\ndifference (SD)", GONADAL_COLORS, probability = "P.Value",
      label_ids = c("Slco1a1", "C8a", "Nipal1", "Cyp2b9"), rotated = TRUE, italic = TRUE)
  }
  msp_panel(result$plot, result$data, 60, 53)
}
