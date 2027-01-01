# Figures S19H to S19P from the saved tables of cf453_fcg_networks.R and cf453_gene_lipid_by_diet.R.
#
#   Rscript scripts/reports/cf453_fcg_networks_panels.R --output=DIR [--tables=DIR]
#
# S19H, S19I  zonation on the standard and on the Western diet in the format of Figure 5A, with the 111 genes of Figure 6F
# S19J        the number of those genes by sex and zone
# S19K-M      the Figure 3C network in the FCG mice, and its links in CF453 on each diet
# S19N-P      the Figure 5D network, the same
# The page of S19 stands at one scale below 100%. The lines that are measured in print (leaders, dotted thresholds, arrows)
# are divided by it, so that they print as in the main figures. The arrow and the key of a network row are on its first panel.
source("scripts/reports/render_saved_manuscript_panels.R")

CFP_TABLES <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_fcg_networks/tables"
CFP_SELECTED <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_by_diet/tables/selected_genes.csv"
CFP_LAYOUT <- "results/figure_panels/supp_figure_layout.csv"
CFP_SCALE <- local({ d <- utils::read.csv(CFP_LAYOUT); s <- unique(d$scale[d$figure == "S19"]); stopifnot(length(s) == 1L, s <= 1); s })
CFP_NAMES <- c(OPP = "Ovaries PP", OPC = "Ovaries PC", TPC = "Testes PC", TPP = "Testes PP")
CFP_HEADS <- c(FCG = "3M SD", SD = "9M SD", WD = "9M WD")   # 3 months: the FCG mice; 9 months: CF453
cfp_lw <- msp_pt_to_linewidth

## ---- S19H to S19J: zonation and gene numbers ------------------------------------------

# Named: the three genes of each context with the largest |t| of the joint interaction, the same on both diets.
cfp_at <- function(gene, label_x, label_y, hjust, lead_x = NA, lead_y = NA) data.frame(gene, label_x, label_y, hjust, lead_x, lead_y)
CFP_PLACES <- list(
  SD = rbind(cfp_at("Cyp2b13", -12.6, 2.6, 0), cfp_at("Rnf170", -13.2, -2.7, 0, -11, -1.9), cfp_at("Cyp3a41a", -14.6, 4.8, 0, -14.7, 4),
    cfp_at("Pygo1", 15.4, 2.9, 1, 12.5, 2.1), cfp_at("Hacd2", 15.4, -2.8, 1, 11, -2.2), cfp_at("Cyp2a4", 9, -4.8, 0, 9.6, -4),
    cfp_at("Zfp991", -2.2, -14.2, 1), cfp_at("Zfp992", 2.2, -12.6, 0), cfp_at("Cyp2c53-ps", -2.6, -6.2, 1),
    cfp_at("Mindy3", -2.2, 12, 1), cfp_at("Clic5", 2.2, 10.8, 0), cfp_at("Mup20", 2.2, 13, 0)),
  WD = rbind(cfp_at("Cyp2b13", -13.4, 3.4, 0, -9, 2.6), cfp_at("Rnf170", -9.4, -2.8, 1, -9.6, -2), cfp_at("Cyp3a41a", -6.6, -4.8, 1, -7.2, -4),
    cfp_at("Pygo1", 15.4, 2.9, 1, 12.6, 2.1), cfp_at("Hacd2", 8.4, -2.8, 0, 8.8, -2), cfp_at("Cyp2a4", 15.4, 4.9, 1, 10.7, 4.6),
    cfp_at("Zfp991", 2.2, -13.9, 0), cfp_at("Zfp992", 2.2, -11.6, 0), cfp_at("Cyp2c53-ps", -2.2, -12.6, 1),
    cfp_at("Mindy3", -2.2, 12.2, 1), cfp_at("Clic5", -2.2, 14.3, 1), cfp_at("Mup20", -2.2, 9.8, 1)))
CFP_HEAD_ROOM <- 3   # points above the 194 x 198 pt of Figure 5A, for the heading
CFP_HEAD_RISE <- 7 / CFP_SCALE   # the baseline of a heading above the ink of S19H

cfp_zonation <- function(tables, diet, limit = 15) {
  all <- tables$zonation_t_by_diet; all <- all[all$diet == diet, ]; all$context[is.na(all$context)] <- ""
  chosen <- tables$selected_genes; place <- CFP_PLACES[[diet]]
  strongest <- unlist(lapply(split(chosen, chosen$context), function(q) utils::head(q$gene[order(-abs(q$t_interaction))], 3L)))
  stopifnot("The genes drawn in color are not those of Figure 6F" = setequal(all$gene[all$context != ""], chosen$gene) &&
      identical(all$context[match(chosen$gene, all$gene)], chosen$context), !anyDuplicated(all$gene),
    "The named genes are no longer the three strongest of each sex and zone" = setequal(place$gene, strongest))
  cap <- function(t) pmax(-limit, pmin(limit, t))
  d <- data.frame(gene = all$gene, plot_x = cap(all$t_zonation_female), plot_y = cap(all$t_zonation_male),
    category = ifelse(all$context == "", "Other", unname(CFP_NAMES[all$context])))
  named <- d$category != "Other"; other_sex <- ifelse(startsWith(all$context, "O"), all$t_zonation_male, all$t_zonation_female)
  message(diet, ": ", sum(named & abs(other_sex) >= 1), " of ", sum(named), " genes lie outside the band of the other sex on this diet alone")
  z <- ZONATION_GONAD_COLORS; edge <- c(-1, 1) * (limit + .8); tick <- c(-1, -.5, 0, .5, 1) * limit; labels <- msp_sparse_labels(c(-limit, 0, limit))
  band <- function(...) ggplot2::annotate("rect", ..., alpha = .16)
  plot <- ggplot2::ggplot(d, ggplot2::aes(plot_x, plot_y)) +
    ggplot2::geom_point(data = d[!named, ], colour = "#CECECE", size = .7, stroke = 0) +
    band(xmin = -16, xmax = 16, ymin = -1, ymax = 1, fill = z[["OPP"]]) + band(xmin = -1, xmax = 1, ymin = -16, ymax = 16, fill = z[["TPP"]]) +
    ggplot2::geom_hline(yintercept = c(-1, 1), linetype = "dotted", linewidth = .2 / CFP_SCALE, colour = z[["OPC"]]) +
    ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dotted", linewidth = .2 / CFP_SCALE, colour = z[["TPC"]]) +
    ggplot2::geom_point(data = d[named, ], ggplot2::aes(colour = category), size = 1.05, stroke = 0) +
    msp_placed_labels(d, place, "gene", "plot_x", "plot_y", msp_zonal_colours, gap = .25, size = 7, face = "italic", line = cfp_lw(.258 / CFP_SCALE)) +
    ggplot2::scale_colour_manual(values = msp_zonal_colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = tick, labels = labels) + ggplot2::scale_y_continuous(breaks = tick, labels = labels) +
    ggplot2::coord_fixed(xlim = edge, ylim = edge, expand = FALSE) +
    ggplot2::labs(x = msp_sex_title("female", "zonation bias (t-statistic)"), y = msp_sex_title("male", "zonation bias (t-statistic)")) +
    msp_theme() + msp_markdown_titles() +
    ggplot2::theme(axis.title.y = ggtext::element_markdown(angle = 90, margin = ggplot2::margin(r = 1.3)))
  slice <- function(x, y, gonad, ...) msp_lobule_wedge(x, y + CFP_HEAD_ROOM, length = 61.8, width = 14.93, msp_wedge_colours(gonad), boundary = c(.512, .336),
    short = .883, label_at = c(PC = .227, PP = .766), label_across = .5, vein = c(5.69, 8.71), ...)
  page <- c(194, 198 + CFP_HEAD_ROOM)
  list(plot = msp_page(page[1L], page[2L], list(msp_page_text(CFP_HEADS[[diet]], 125.03, CFP_HEAD_ROOM + CFP_INK_TOP - CFP_HEAD_RISE, 9, face = "bold", hjust = .5),
    slice(16.7, 113.45, "Testes"), slice(125.03 - 61.8 / 2, 195.93, "Ovaries", towards = "right", long_side = "bottom")), plot,
    c(19, CFP_HEAD_ROOM, 175, 192)), page = page)
}
CFP_INK_TOP <- 16.375   # the top of the ink of the scatter on its 194 x 198 pt

# The bars of Figure 5B, which stand 15.4 pt lower than the scatter, as there.
cfp_counts <- function(tables, maximum = 60) {
  n <- table(factor(tables$selected_genes$context, names(CFP_NAMES))); stopifnot(max(n) <= maximum)
  zero <- 5; unit <- 59.085 / maximum; down <- 18; axis <- 137.7 + down; page <- c(78, 154 + down); line <- cfp_lw(MSP_AXIS_PT)
  bars <- data.frame(context = names(n), n = as.integer(n), end = zero + as.integer(n) * unit, y = 33.12 + down + 28.8 * 0:3)
  ticks <- data.frame(x = zero + c(0, .5, 1) * maximum * unit, label = c("0", "", maximum))
  word <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font, inherit.aes = FALSE, vjust = 0)
  plot <- msp_page(page[1L], page[2L], list(msp_page_text("Gene no.", zero + 59.085 / 2, axis + 15.4, 8, hjust = .5),
      msp_page_text("9M SD and WD", 34.5, down - 15.4 + CFP_INK_TOP - CFP_HEAD_RISE, 9, face = "bold", hjust = .5))) +
    ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = zero, xmax = end, ymin = y - 9.02, ymax = y + 9.02, fill = context), inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(values = ZONATION_GONAD_COLORS, guide = "none") +
    word(data = bars, ggplot2::aes(end - 1, y + 2.5, label = n), colour = "white", hjust = 1) +
    ggplot2::annotate("segment", x = zero, xend = c(zero, zero + maximum * unit), y = c(15.4 + down, axis), yend = axis, linewidth = line, lineend = "square") +
    ggplot2::geom_segment(data = ticks, ggplot2::aes(x, axis, xend = x, yend = axis + 1.5), inherit.aes = FALSE, linewidth = line) +
    word(data = ticks, ggplot2::aes(x, axis + 7.3, label = label))
  list(plot = plot, page = page)
}

## ---- S19K to S19P: the networks ------------------------------------------------------------

# Three panels of 178 pt, 202.8 pt apart, in the coordinates of their row (612 pt at 100%): a gene in the middle, its
# lipids in two columns. Boxes of 43 x 17 pt.
CFP_X <- c(FCG = 14.2, SD = 217, WD = 419.8); CFP_WIDE <- 178; CFP_BOX <- c(43, 17); CFP_GAINED <- "#e69f00"
# One look for each state: fill, text, outline color, outline width and dash. `own` is the color of the node in the FCG panel.
cfp_style <- function(state, own) data.frame(
  fill = ifelse(state == "kept", own, ifelse(state == "lost", "grey92", "white")),
  ink = ifelse(state == "kept", "white", ifelse(state == "sign reversed", own, "grey60")),
  edge = ifelse(state == "kept", "black", ifelse(state == "sign reversed", own, ifelse(state == "lost", "grey80", "grey60"))),
  pt = ifelse(state == "sign reversed", 1.1, .4), dash = ifelse(state == "not measured", "22", "solid"))
cfp_words <- function(d, ...) ggplot2::geom_text(data = d, ggplot2::aes(x, y, label = label, colour = ink), size = 7, size.unit = "pt",
  family = manuscript_panel_font, inherit.aes = FALSE, ...)
cfp_boxes <- function(d, width = CFP_BOX[1L], height = CFP_BOX[2L], radius = 2.7) ggplot2::geom_polygon(data = msp_round_box(d, width, height, radius),
  ggplot2::aes(x, y, group = box, fill = fill, colour = edge, linewidth = I(cfp_lw(pt)), linetype = I(dash)))

# One panel. lipids: lipid, label, left, y, own, gene (5D) ; genes: gene, y, own. links: gene, lipid, r, state.
cfp_network <- function(links, genes, lipids, cohort, from_edge) {
  x0 <- CFP_X[[cohort]]; middle <- x0 + CFP_WIDE / 2
  stopifnot("A state has no drawing rule" = all(links$state %in% c("kept", "sign reversed", "lost", "gained", "not measured")))
  own <- links[links$state != "gained", ]; gained <- links[links$state == "gained", ]
  # A node takes the best state of its links; a gene with a gained link is drawn in color too.
  best <- function(s) { for (k in c("kept", "sign reversed", "lost")) if (any(s == k)) return(k); "not measured" }
  lipids$x <- x0 + ifelse(lipids$left, CFP_BOX[1L] / 2, CFP_WIDE - CFP_BOX[1L] / 2)
  lipids <- cbind(lipids, cfp_style(vapply(lipids$lipid, function(v) best(own$state[own$lipid == v]), ""), lipids$own))
  state <- vapply(genes$gene, function(v) { s <- best(own$state[own$gene == v]); if (s == "sign reversed" || v %in% gained$gene) "kept" else s }, "")
  genes <- cbind(genes, cfp_style(state, genes$own)); genes$x <- middle; genes$label <- genes$gene
  lines <- function(e) { b <- match(e$lipid, lipids$lipid); side <- ifelse(lipids$left[b], -1, 1)
    data.frame(x = middle + side * from_edge, y = genes$y[match(e$gene, genes$gene)], xend = lipids$x[b] - side * CFP_BOX[1L] / 2, yend = lipids$y[b], r = e$r, state = e$state) }
  known <- lines(own[own$state != "not measured", ]); known <- known[order(known$state != "lost"), ]
  known$colour <- ifelse(known$state == "lost", "grey80", "black")
  marked <- lipids[lipids$lipid %in% gained$lipid, ]
  c(list(ggplot2::geom_segment(data = known, ggplot2::aes(x, y, xend = xend, yend = yend, linetype = I(ifelse(r > 0, "solid", "32")), colour = colour), linewidth = cfp_lw(.5))),
    if (nrow(gained)) list(ggplot2::geom_segment(data = lines(gained), ggplot2::aes(x, y, xend = xend, yend = yend, linetype = I(ifelse(r > 0, "solid", "32"))),
      colour = CFP_GAINED, linewidth = cfp_lw(1.2))),
    list(cfp_boxes(lipids)),
    if (nrow(gained)) list(ggplot2::geom_polygon(data = msp_round_box(marked, CFP_BOX[1L] + 1, CFP_BOX[2L] + 1, 3), ggplot2::aes(x, y, group = box), fill = NA,
      colour = CFP_GAINED, linewidth = cfp_lw(1.6))),
    list(cfp_words(lipids, lineheight = .84),
      ggplot2::geom_polygon(data = msp_ellipse(genes, 20.4, 7.3), ggplot2::aes(x, y, group = gene, fill = fill, colour = edge, linetype = I(dash)), linewidth = cfp_lw(.5)),
      cfp_words(genes, fontface = "italic"), msp_text_pt(middle, 9, CFP_HEADS[[cohort]], 9, fontface = "bold")))
}

# The key under a row and the arrow from the FCG panel to the first CF453 panel.
cfp_key <- function(y, at, label, look) {
  swatch <- data.frame(x = at[-(1:2)] + 7, y = y, look)
  list(ggplot2::geom_segment(data = data.frame(x = at[1:2], dash = c("solid", "32")), ggplot2::aes(x, y, xend = x + 16, yend = y, linetype = I(dash)), linewidth = cfp_lw(.5)),
    cfp_boxes(swatch, 13, 8, 2), cfp_words(data.frame(x = at + c(19, 19, rep(17, length(at) - 2L)), y = y, label = label, ink = "black"), hjust = 0))
}
CFP_ARROW_PT <- .4   # as printed; tests/test_panel_arrow_weight.R reads it here
cfp_arrow <- function(y) msp_arrow_pt(CFP_X[["FCG"]] + CFP_WIDE + 3 / CFP_SCALE, y, CFP_X[["SD"]] - 3 / CFP_SCALE, y, CFP_ARROW_PT / CFP_SCALE, 4 / CFP_SCALE)

# The three panels of a row: the first page is as wide as the row and carries arrow and key.
cfp_row <- function(pairs, genes, lipids, from_edge, height, extra, names) {
  stopifnot(setequal(genes$gene, pairs$gene), setequal(lipids$lipid, pairs$lipid), identical(gsub("\n", "", lipids$label), lipids$lipid))
  stats::setNames(lapply(c("FCG", "SD", "WD"), function(cohort) {
    links <- data.frame(pairs[c("gene", "lipid")], r = pairs[[paste0("r_", cohort)]], state = if (cohort == "FCG") ifelse(pairs$link, "kept", "none") else pairs[[paste0("state_", cohort)]])
    # Not drawn: pairs outside the FCG network that are not gained. "also in FCG" is a pair strong in both cohorts that the
    # published network leaves out (three pairs of Cyp2c38 in Figure 3C); the legend says so.
    drop <- !pairs$link & links$state %in% c("none", "not measured", "also in FCG")
    page <- if (cohort == "FCG") c(0, 0, 612, height) else c(CFP_X[[cohort]], 0, CFP_WIDE, height)
    p <- msp_artboard_panel(c(cfp_network(links[!drop, ], genes, lipids, cohort, from_edge), if (cohort == "FCG") extra), NULL, page, "transparent")
    p$plot <- p$plot + ggplot2::coord_fixed(xlim = page[1L] + c(0, page[3L]), ylim = c(height, 0), expand = FALSE, clip = "off")
    list(plot = p$plot, page = page[3:4])
  }), names)
}

CFP_MISSING <- "Not measured in the 9M mice"
cfp_figure3c <- function(tables) {
  pairs <- tables$network_pairs[tables$network_pairs$network == "Figure 3C", ]
  index <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
  sections <- stats::setNames(vapply(index$sections, `[[`, "", "folder"), vapply(index$sections, `[[`, "", "id"))
  nodes <- msp_network_tables(msp_readers(), msp_file_paths(analysis_current(), sections))$nodes   # the colors of Figure 3C
  own <- function(v) { f <- nodes$fill[match(v, nodes$node)]; stopifnot(!anyNA(f)); f }
  top <- 27; step <- 21.6; key <- top + 4 * step + 21
  genes <- data.frame(gene = c("Cyp2d9", "Cyp2c38", "Cyp2b13", "Cyp2b9"), y = top + step * (0:3 * 4 / 3)); genes$own <- own(genes$gene)
  label <- c("PS(20:0_\n22:6)", "FA(15:2)", "TG(16:0_\n15:2_22:6)", "PG(18:1_\n15:2)", "FA(15:2;O)",
    "ST(29:2;\nO;S)", "HexCer(18:1;\nO2/18:0)", "Cer(18:0;\nO2/24:4)", "DG(22:0_\n22:6)", "SHexCer(\n34:2;O2)")
  lipids <- data.frame(lipid = gsub("\n", "", label), label, left = rep(c(TRUE, FALSE), each = 5L), y = top + step * 0:4); lipids$own <- own(lipids$lipid)
  stopifnot("A gained or sign-reversed link of S19L or S19M is not in the key" = !any(c(pairs$state_SD, pairs$state_WD) %in% c("gained", "sign reversed")))
  look <- rbind(cfp_style(c("kept", "kept", "lost", "not measured"), unname(GONADAL_COLORS[c("Ovaries", "Testes", "Ovaries", "Ovaries")])))
  extra <- c(cfp_key(key, c(14.2, 78, 144, 246, 342, 384), c("Positive r", "Negative r", "Kept, higher in females", "Kept, higher in males", "Lost", CFP_MISSING), look),
    cfp_arrow(top + 1.5 * step * 4 / 3))
  cfp_row(pairs, genes, lipids, 19, ceiling(key + 6), extra, c("FigureS19K", "FigureS19L", "FigureS19M"))
}

cfp_figure5d <- function(tables) {
  pairs <- tables$network_pairs[tables$network_pairs$network == "Figure 5D", ]
  top <- 44; pitch <- 60.48; key <- top + 3 * pitch + 43
  # Left column from top to bottom, then the right one, so that the gained links between neighbors stay short.
  label <- list(Fmo3 = c("LPE(O-20:0)", "PI(17:0_\n18:2)", "Cer(18:0;\nO3/22:0)", "LPE(O-22:0)", "Cer(18:0;\nO3/23:0)", "PC(O-20:0_\n18:2)"),
    Mtmr11 = c("PE(O-20:1_\n22:6)", "PE(O-22:1_\n22:6)", "PC(14:0_\n18:3)", "PE(O-24:2_\n22:6)", "PE(17:0_\n20:4)", "PI(38:5)"),
    Sult3a1 = c("PE(O-16:1_\n22:6)", "PG(20:4_\n22:4)", "PE(39:4)", "PG(22:4_\n22:4)", "Cer(18:2;\nO2/25:1)", "FA(28:6;O)"),
    Kitl = c("PE(22:1_\n20:4)", "PE(24:1_\n18:2)", "PC(24:1_\n18:2)", "PE(18:1_\n24:1)", "PE(18:1_\n22:1)", "PE(22:1_\n22:6)"))
  genes <- data.frame(gene = names(label), y = top + pitch * 0:3)
  genes$own <- unname(ZONATION_GONAD_COLORS[pairs$context[match(genes$gene, pairs$gene)]])
  lipids <- data.frame(lipid = gsub("\n", "", unlist(label)), label = unlist(label), left = rep(rep(c(TRUE, FALSE), each = 3L), 4L),
    y = rep(genes$y, each = 6L) + (rep(0:2, 8L) - 1) * 19, own = rep(genes$own, each = 6L), row.names = NULL)
  stopifnot("A pair above both cutoffs is missing from Figure 5D" = !any(c(pairs$state_SD, pairs$state_WD) == "also in FCG"))
  links <- pairs[pairs$link, ]
  stopifnot("A lipid stands beside a gene it is not linked to in Figure 5D" =
    identical(links$gene[match(lipids$lipid, links$lipid)], rep(genes$gene, each = 6L)))
  red <- ZONATION_GONAD_COLORS[["OPC"]]
  look <- cfp_style(c("kept", "sign reversed", "lost", "lost", "not measured"), red); look[4L, c("fill", "edge")] <- c("white", CFP_GAINED); look$pt[4L] <- 1.6
  extra <- c(cfp_key(key, c(14.2, 82, 156, 212, 294, 344, 410), c("Positive r", "Negative r", "Kept", "Sign reversed", "Lost", "Gained", CFP_MISSING), look),
    cfp_arrow(top + 1.5 * pitch))
  cfp_row(pairs, genes, lipids, 0, ceiling(key + 6), extra, c("FigureS19N", "FigureS19O", "FigureS19P"))
}

cfp_run <- function(args = commandArgs(TRUE)) {
  value <- function(key) sub(paste0("^--", key, "="), "", grep(paste0("^--", key, "=."), args, value = TRUE))
  if (length(value("output")) != 1L || !all(grepl("^--(output|tables)=.", args))) stop("Usage: cf453_fcg_networks_panels.R --output=DIR [--tables=DIR]", call. = FALSE)
  from <- if (length(value("tables"))) value("tables") else CFP_TABLES
  tables <- lapply(stats::setNames(nm = c("zonation_t_by_diet", "network_pairs")), function(name) utils::read.csv(file.path(from, paste0(name, ".csv")), stringsAsFactors = FALSE))
  tables$selected_genes <- utils::read.csv(CFP_SELECTED, stringsAsFactors = FALSE)
  dir.create(value("output"), recursive = TRUE, showWarnings = FALSE)
  panels <- c(list(FigureS19H = cfp_zonation(tables, "SD"), FigureS19I = cfp_zonation(tables, "WD"), FigureS19J = cfp_counts(tables)),
    cfp_figure3c(tables), cfp_figure5d(tables))
  layout <- utils::read.csv(CFP_LAYOUT)
  for (name in names(panels)) { page <- panels[[name]]$page
    stopifnot("A page of S19 is not the size its layout row expects" = all(page == layout[layout$reference == sub("^Figure", "Fig", name), c("width_pt", "height_pt")]))
    manuscript_panel_graphics(panels[[name]]$plot, file.path(value("output"), name), msp_page_mm(page[1L]), msp_page_mm(page[2L]), "transparent") }
  message("Wrote Figures S19H to S19P to ", value("output"))
}

if (sys.nframe() == 0L) cfp_run()
