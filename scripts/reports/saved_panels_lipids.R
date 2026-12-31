# Saved lipidome panels adapted from figure_1.R, figure_s1.R, figure_s2.R,
# figure_s11.R and figure_s24.R.
#
# Figures 1B, 1C and 1D are drawn here exactly as scripts/figures/figure_1.R draws them. Until
# 23 December 2026 the two scripts drew them differently, and it was figure_1.R's versions that
# were committed to results/figure_panels/Figure1/ and linked, at 100%, into FCGL_Fig1.ai. The page
# sizes now in the artwork are the intended ones, so those versions are the canonical ones and this route reproduces them: same page, same layout, same
# numbers. The page sizes below are figure_1.R's inch sizes written in mm (2.15 x 2.05, 2.45 x 2.65
# and 2.35 x 6.85 in); keep them, or the links move on the artboard and have to be repositioned.
# The supplementary panels that share these readers (S1A, S1C) keep their own layouts.
FIG1B_PAGE_MM <- c(54.61, 52.07)   # 2.15 x 2.05 in
# Figure 1C is set as old Figure 2D is, on old 2D's page width; the page is 10 pt taller, so that its foot is
# level with the foot of Figure 1D.
FIG1C_PAGE <- c(width = 197, height = 188)
FIG1C_REGION <- c(1.877, 1.474, 193.879, 184.713)
FIG1D_PAGE_MM <- c(59.69, 173.99)  # 2.35 x 6.85 in

# 1B and 1C link at 100%, 1D does not: FCGL_Fig1.ai places its 169 x 493 pt page in a
# 183.362 x 534.892 pt frame, measured off the artboard, so the link is 108.5% and every size in it
# reaches the page 8.5% large. The 9 pt x axis title printed at 9.765 pt, over the MSP_TEXT_PT
# ceiling - the last panel in the paper outside the 7-9 pt band - and the 0.2 pt axes at 0.217 pt,
# while 1B and 1C beside it print what they are given. So 1D is drawn 1.085 x larger, the area it
# already occupies, and a 100% link prints what the clamp promises. The printed area is unchanged to
# within half a point (183 x 535 pt drawn against the 183.36 x 534.89 placed). This one link must be
# set to 100%; until it is, it will place 8.5% large. This is the only panel of Figure 1 whose
# page moves, so it is the only relink.
FIG1D_LINK_SCALE <- 1.085

msp_lipid_pca <- function(io, paths, chromosome) {
  pca <- io$read(c(paths$fcg_matrix, paths$overview, paths$rna_meta), function(p) {
    matrix <- load_lipidomic_data(p[1L], verbose = FALSE)
    roster <- load_metadata(p[2L], verbose = FALSE)
    ids <- gsub("-", "_", utils::read.csv(p[3L])$sample_name)
    keep <- intersect(colnames(matrix), ids)
    stopifnot(all(keep %in% roster$sample), !anyDuplicated(roster$sample))
    fit <- msp_pca(matrix[, keep, drop = FALSE])
    fit$points <- dplyr::left_join(fit$points, roster, by = "sample")
    fit
  }, "matched lipid PCA")
  d <- pca$points
  d$group <- if (chromosome) d$allosome_type else d$gonadal_type
  colours <- if (chromosome) ALLOSOME_COLORS else GONADAL_COLORS
  stopifnot(all(d$group %in% names(colours)))
  axes <- sprintf("%s (%.0f%%)", pca$variance$PC, pca$variance$percent)
  tables <- list(points = d, variance = pca$variance)
  if (chromosome) {
    p <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = group)) +
      ggplot2::geom_point(size = 1.55) + ggplot2::scale_colour_manual(values = colours, name = NULL) +
      ggplot2::labs(x = axes[1L], y = axes[2L]) + msp_theme() + ggplot2::theme(legend.position = "top")
    return(msp_panel(p, tables, 55, 52))
  }
  # Figure 1B, as figure_1.R draws it: the two gonadal sexes named in their own colour above the
  # panel instead of a legend box, and all 43 mice drawn (the first-submission panel's y range hid
  # three of them). The 43 are the lipid-profiled mice that also have snRNA-seq.
  stopifnot(nrow(d) == 43L, sum(d$group == "Ovaries") == 21L, sum(d$group == "Testes") == 22L)
  # The two names are centred on the page together, 7 pt apart, on the baseline of the title line that
  # keeps their room. Their symbols are drawn in strokes: the glyphs of Arial are too thin.
  names_pt <- vapply(GONADAL_LABELS[c("Ovaries", "Testes")], function(label)
    attr(msp_sex_text(label, grid::unit(0, "npc"), grid::unit(0, "npc"), 8.5), "width_pt"), 0)
  names_left <- FIG1B_PAGE_MM[1L] * 72 / 25.4 / 2 - (sum(names_pt) + 7) / 2 + c(0, names_pt[[1L]] + 7)
  key <- lapply(1:2, function(i) {
    group <- c("Ovaries", "Testes")[i]
    ggplot2::annotation_custom(msp_sex_text(GONADAL_LABELS[[group]],
      grid::unit(1, "npc") + grid::unit(5.48 - FIG1B_PAGE_MM[1L] * 72 / 25.4 + names_left[i], "bigpts"),
      grid::unit(1, "npc") + grid::unit(9.8, "bigpts"), 8.5, GONADAL_COLORS[[group]], hjust = 0))
  })
  p <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = group)) +
    ggplot2::geom_point(size = 1.9, shape = 16) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-20, 20, 20), labels = msp_minus) +
    ggplot2::scale_y_continuous(breaks = seq(-20, 30, 10), labels = msp_minus) +
    ggplot2::labs(x = axes[1L], y = axes[2L], title = " ") + key + ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_classic(base_size = 11, base_family = manuscript_panel_font) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 8.5, hjust = .5, family = manuscript_panel_font,
        margin = ggplot2::margin(b = 8)),
      plot.title.position = "plot",
      axis.title = ggplot2::element_text(size = 9),
      axis.text = ggplot2::element_text(size = 7, colour = "black"),
      axis.line = ggplot2::element_line(linewidth = msp_pt_to_linewidth(MSP_AXIS_PT)),
      axis.ticks = ggplot2::element_line(linewidth = msp_pt_to_linewidth(MSP_AXIS_PT), colour = "black"))
  msp_panel(p, tables, FIG1B_PAGE_MM[1L], FIG1B_PAGE_MM[2L])
}

msp_lipid_gdx <- function(io, paths, supplementary) {
  d <- io$csv(file.path(paths$lipid, "fcg_gdx_correlation_source.csv"))
  s <- io$csv(file.path(paths$lipid, "fcg_gdx_correlation_statistics.csv"))
  msp_require(d, c("fcgl", "gdx_t", "color"), c("ID", "contrast"))
  msp_require(s, c("n_lipids", "r", "p_value"), "contrast")
  labels <- c("SM(18:1;O2/14:0)", "HexCer(18:1;O2/16:0)", "SM(41:0;O2)", "TG(16:0_15:2_22:6)",
    "PC(19:0_20:3)", "SM(18:1;O2/22:1)")
  titles <- c(testes_gonadosectomy = "Male GDX", ova_gonadosectomy = "Female GDX")
  d <- d[d$contrast %in% names(titles)[seq_len(if (supplementary) 2L else 1L)], ]
  s <- s[match(unique(d$contrast), s$contrast), ]
  d$group <- ifelse(d$color == "testes", "Testes", "Ovaries")
  stopifnot(all((d$fcgl > 0) == (d$group == "Testes")))
  d$labelled <- !supplementary & d$ID %in% labels
  d$plot_t <- if (supplementary) d$fcgl else pmax(-20, pmin(20, d$fcgl))
  predictions <- lapply(split(d, d$contrast), function(group) {
    contrast <- group$contrast[1L]
    ref <- s[s$contrast == contrast, ]
    test <- stats::cor.test(group$fcgl, group$gdx_t)
    stopifnot(ref$n_lipids == nrow(group), abs(unname(test$estimate) - ref$r) < 1e-12,
      abs(test$p.value / ref$p_value - 1) < 1e-6)
    # Figure 1C clamps the cloud to +/-20 and draws the band across the same range,
    # +/-20, so the fit spans the drawn cloud; Figure S1C shows the whole range.
    bounds <- if (supplementary) range(d$fcgl) else c(-20, 20)
    x <- data.frame(fcgl = seq(bounds[1L], bounds[2L], length.out = 200L))
    fit <- stats::lm(gdx_t ~ fcgl, data = group)
    data.frame(contrast = contrast, x, stats::predict(fit, x, interval = "confidence"))
  })
  line <- do.call(rbind, predictions)
  d$contrast <- factor(d$contrast, levels = names(titles))
  line$contrast <- factor(line$contrast, levels = names(titles))
  s$contrast <- factor(s$contrast, levels = names(titles))
  # 28 December 2026: BOTH panels now draw the y axis as **sham - GDX**, so the relationship reads
  # positive (James: "make y axis sham-GDX so that there is a positive relationship"). Figure 1C was
  # flipped first and Figure S1C was left behind, which put r = +0.72 in 1C and r = -0.718 in S1C for
  # the same comparison, in the same Results sentence. The saved statistics keep the GDX - sham sign
  # the analysis computed, so the negation happens here, after the cor.test assertions above have
  # checked each panel against them, and nothing upstream changes.
  d$gdx_t <- -d$gdx_t
  line[c("fit", "lwr", "upr")] <- -line[c("fit", "lwr", "upr")]
  if (supplementary) {
    # Each panel is the mirror image of what it was, so the r value moves from the top-right corner
    # to the bottom-right: with the sign flipped that corner is exactly as empty as the one it left.
    # U+2212 for the minus, in the r value and on both axes, as every other panel does.
    s$label <- sprintf("r = %s\np = %s", msp_minus(sprintf("%.3f", -s$r)), msp_format_p(s$p_value))
    stopifnot("Figure S1C's r is no longer the saved statistic with its sign flipped" =
      max(abs(vapply(split(d, d$contrast), function(g) stats::cor(g$fcgl, g$gdx_t), 0) +
        s$r[match(levels(d$contrast), s$contrast)])) < 1e-12)
    p <- ggplot2::ggplot(d, ggplot2::aes(plot_t, gdx_t)) +
      ggplot2::geom_ribbon(data = line, ggplot2::aes(x = fcgl, ymin = lwr, ymax = upr), inherit.aes = FALSE,
        fill = "grey70", alpha = .58) +
      ggplot2::geom_point(ggplot2::aes(colour = group), size = .69, stroke = 0) +
      ggplot2::geom_line(data = line, ggplot2::aes(fcgl, fit), inherit.aes = FALSE, linewidth = .26) +
      ggplot2::geom_text(data = s, ggplot2::aes(label = label), x = Inf, y = -Inf, inherit.aes = FALSE,
        hjust = 1.10, vjust = -0.2, family = manuscript_panel_font, size = 7, size.unit = "pt") +
      ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
      ggplot2::scale_x_continuous(labels = msp_minus) +
      ggplot2::scale_y_continuous(labels = msp_minus) +
      ggplot2::labs(x = "FCG gonadal sex bias (t)", y = "Intact vs gonadectomy (t, sham \u2212 GDX)") + msp_theme() +
      ggplot2::facet_wrap(~contrast, labeller = ggplot2::as_labeller(titles)) +
      ggplot2::theme(strip.background = ggplot2::element_blank())
    return(msp_panel(p, list(points = d, correlation = s, display_trend = line), 84, 66))  # 84 mm: S1A, S1B and S1C share one row
  }
  # Figure 1C, as figure_1.R draws it. Its y axis is the shared **sham - GDX** of the negation above.
  # The whole panel is therefore the mirror image of what it was: ylim, the r corner and the label
  # escape angles are all reflected about y = 0 below, so the layout James approved is preserved.
  # The six labelled lipids are placed by msp_place_labels(), so that no label or leader touches a
  # point, another label or the panel edge; the leader directions keep the ovary labels in the lower
  # half and the testis labels in the upper half, which is what stops the two colours reaching
  # across each other. The r value sits in the empty bottom-right corner on a leader to the fitted
  # line, as old Figure 2D sets its own.
  r <- stats::cor(d$fcgl, d$gdx_t)
  stopifnot(nrow(s) == 1L, "Figure 1C's r is no longer the saved statistic with its sign flipped" =
      abs(r + s$r) < 1e-12, sum(d$labelled) == length(labels),
    all((d$group[d$labelled] == "Testes") == (d$fcgl[d$labelled] > 0)))
  # The y axis and the corner of the r value are fixed, so the lipids have to stay inside them.
  stopifnot("A lipid of Figure 1C lies outside its y axis" = all(d$gdx_t > -7.4 & d$gdx_t < 11),
    "A lipid of Figure 1C lies under the r value" = !any(d$plot_t > 5 & d$gdx_t < -4.3))
  marked <- d[d$labelled, ]
  y_title_lines <- c("GDX", "gonadal sex bias (t-statistic)")
  fit_at <- function(x) stats::approx(line$fcgl, line$fit, x)$y
  stopifnot("A line of Figure 1C's y title is longer than its axis is tall" =
      max(vapply(y_title_lines, msp_width_pt, numeric(1), 8.93)) < 143.4,
    "Lipids of Figure 1C lie over the r value" = !any(d$plot_t > 11.5 & d$gdx_t > -5.4 & d$gdx_t < -3.2))
  # Type sizes, line weights, tick lengths, sparse labels and the leader of r are old Figure 2D's.
  p <- ggplot2::ggplot(d, ggplot2::aes(plot_t, gdx_t)) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = 1.392, stroke = 0) +
    ggplot2::geom_ribbon(data = line, ggplot2::aes(x = fcgl, ymin = lwr, ymax = upr), inherit.aes = FALSE,
      fill = "grey60", alpha = .4) +
    ggplot2::geom_line(data = line, ggplot2::aes(fcgl, fit), inherit.aes = FALSE, colour = "black",
      linewidth = msp_pt_to_linewidth(.187)) +
    ggplot2::annotate("segment", x = 13.2, y = -3.3, xend = 11, yend = fit_at(11), colour = "black",
      linewidth = msp_pt_to_linewidth(.258)) +
    ggplot2::annotate("text", x = 12.65, y = -4.2, hjust = 0, parse = TRUE, family = manuscript_panel_font,
      size = 8.93, size.unit = "pt",
      label = sprintf("italic(r)*\" = %s\"", msp_minus(sprintf("%.2f", r)))) +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-20, 20, 10), labels = msp_sparse_labels(c(-20, 0, 20))) +
    ggplot2::scale_y_continuous(breaks = seq(-6, 9, 3), labels = msp_sparse_labels(c(-6, 0, 6))) +
    ggplot2::coord_cartesian(xlim = c(-20, 20), ylim = c(-7.4, 11), clip = "off") +
    ggplot2::labs(x = msp_axis_title("Four Core Genotypes", "gonadal sex bias (t-statistic)", second_line = TRUE),
      y = msp_axis_title("GDX", "gonadal sex bias (t-statistic)", second_line = TRUE)) +
    msp_theme() + msp_markdown_titles(lineheight = 1.2) +
    ggplot2::theme(plot.margin = ggplot2::margin(), axis.ticks.length = grid::unit(1.794, "bigpts"),
      axis.text = ggplot2::element_text(size = 7.93), axis.title = ggplot2::element_text(size = 8.93),
      panel.background = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(margin = ggplot2::margin(r = 1.2)),
      axis.title.x = ggtext::element_markdown(size = 8.93, lineheight = 1.2, margin = ggplot2::margin(t = 1.38)),
      axis.title.y = ggtext::element_markdown(size = 8.93, angle = 90, lineheight = 1.2,
        margin = ggplot2::margin(r = -1)))
  placed <- msp_place_labels(p, data.frame(x = d$plot_t, y = d$gdx_t),
    data.frame(x = marked$plot_t, y = marked$gdx_t, label = marked$ID),
    width = FIG1C_REGION[3L] / 72, height = FIG1C_REGION[4L] / 72, fontsize = 7.93,
    r_in = .008, pad_in = .008, seg_pad_in = .004,
    seg_pts = data.frame(x = 1e6, y = 1e6),   # leaders may cross points: the cloud is dense
    # Mirrored about the horizontal with the data on 28 December 2026: the preference order is the
    # one that was tuned on the GDX - sham panel, reflected, so each label leaves its point in the
    # same direction relative to the cloud as it did before the flip.
    angles = lapply(marked$group, function(g) (360 - (if (g == "Ovaries")
      c(seq(25, 115, 5), seq(120, 160, 5), seq(0, 20, 5)) else
      c(seq(205, 295, 5), seq(300, 340, 5), seq(185, 200, 5)))) %% 360))
  placed$group <- marked$group[match(placed$label, marked$ID)]
  p <- p + ggplot2::geom_segment(data = placed, ggplot2::aes(x = x, y = y, xend = sx, yend = ly,
      colour = group), inherit.aes = FALSE, linewidth = msp_pt_to_linewidth(.258)) +
    ggplot2::geom_text(data = placed, ggplot2::aes(x = lx, y = ly, label = label, hjust = hjust,
      colour = group), inherit.aes = FALSE, size = 7.93, size.unit = "pt",
      family = manuscript_panel_font, vjust = .5)
  page <- msp_page(FIG1C_PAGE[["width"]], FIG1C_PAGE[["height"]], list(), p, FIG1C_REGION)
  msp_panel(page, list(points = d, correlation = s, display_trend = line, labels = placed),
    msp_page_mm(FIG1C_PAGE[["width"]]), msp_page_mm(FIG1C_PAGE[["height"]]), "transparent")
}

msp_lipid_class_strip <- function(io, paths) {
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  classes <- io$csv(file.path(paths$lipid, "enrichment/lipid_class_enrichment_gonadal.csv"))
  classes <- classes[order(classes$enrichment_score), ]
  tt$lipid_class <- sub("[(].*", "", tt$ID)
  d <- tt[tt$lipid_class %in% classes$lipid_class, ]
  d$lipid_class <- factor(d$lipid_class, levels = rev(classes$lipid_class))
  d$group <- ifelse(d$t > 0, "Testes", "Ovaries")
  # The 20 classes of the Workflow 03 class enrichment (ulm, >= 5 species), read top to bottom by
  # increasing enrichment score: Cer most female-biased, TG most male-biased. 1,048 of the 1,069
  # species fall in them; lipid_classes_below_enrichment_threshold carries the nine classes that are too small to be tested.
  stopifnot(identical(rev(levels(d$lipid_class)), c("Cer", "HexCer", "SM", "ST", "BMP", "LPG", "FA",
    "CL", "PS", "LPC", "PC", "CE", "PG", "DG", "LPI", "PA", "LPE", "PE", "PI", "TG")),
    nrow(d) == 1048L, all(table(d$lipid_class) >= 5L),
    "A lipid of Figure 1D lies outside its axis" = all(d$t > -23.6 & d$t < 29.5))
  # Full name over the bold abbreviation, broken as in the first submission. Class-name typos of the
  # assembled panel are fixed here (LPG = Lysophosphatidylglycerols; Lysophosphatidyl-ethanolamines).
  class_names <- c(
    Cer = "Ceramides<br>**(Cer)**", SM = "Sphingomyelins<br>**(SM)**",
    HexCer = "Hexosylceramides<br>**(HexCer)**", ST = "Sterols<br>**(ST)**",
    BMP = "Bis(monoacylglycero)-<br>phosphates **(BMP)**",
    LPG = "Lysophosphatidylglycerols<br>**(LPG)**", FA = "Fatty acids<br>**(FA)**",
    CL = "Cardiolipins<br>**(CL)**", PS = "Phosphatidylserines<br>**(PS)**",
    LPC = "Lysophosphatidylcholines<br>**(LPC)**", CE = "Cholesteryl esters<br>**(CE)**",
    PC = "Phosphatidylcholines<br>**(PC)**", PG = "Phosphatidylglycerols<br>**(PG)**",
    LPI = "Lysophosphatidyl-<br>inositols **(LPI)**", PA = "Phosphatidic acids<br>**(PA)**",
    DG = "Diglycerides<br>**(DG)**", LPE = "Lysophosphatidyl-<br>ethanolamines **(LPE)**",
    PE = "Phosphatidylethanol-<br>amines **(PE)**", PI = "Phosphatidylinositols<br>**(PI)**",
    TG = "Triglycerides<br>**(TG)**")
  p <- ggplot2::ggplot(d, ggplot2::aes(t, lipid_class, colour = group)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = .35) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = .25, seed = 1),
      size = .95, shape = 16) +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::scale_y_discrete(labels = class_names) +
    ggplot2::scale_x_continuous(breaks = c(-20, 0, 20), labels = msp_minus) +
    ggplot2::coord_cartesian(xlim = c(-23.6, 29.5), ylim = c(.35, 20.65), expand = FALSE) +
    ggplot2::labs(x = "Gonadal sex bias<br>(t-statistic)", y = NULL) +
    ggplot2::theme_classic(base_size = 9, base_family = manuscript_panel_font) +
    ggplot2::theme(
      axis.text.y = ggtext::element_markdown(size = 7.4, colour = "black",
        family = manuscript_panel_font, halign = 1, hjust = 1, lineheight = 1.15),
      axis.text.x = ggplot2::element_text(size = 7.5, colour = "black"),
      axis.title.x = ggtext::element_markdown(size = 9, family = manuscript_panel_font,
        halign = .5, lineheight = 1.2),
      # 0.2 pt axes, as 1B and 1C. The dashed zero line is data, not
      # furniture, so it keeps its own weight.
      axis.line = ggplot2::element_line(linewidth = msp_pt_to_linewidth(MSP_AXIS_PT)),
      axis.ticks = ggplot2::element_line(linewidth = msp_pt_to_linewidth(MSP_AXIS_PT), colour = "black"),
      # theme_classic() paints plot.background white over the WHOLE page and strokes its border in
      # white as well, so a transparent save device is not enough on its own to let the Figure 1E-1H
      # class brackets through 1D's right margin: the plot background has to go too. panel.background
      # stays as it is - it covers only x 92.41-179.0 of the 183 pt page, well clear of the bracket
      # column at 180.0-182.2 - so the data region looks exactly as it did.
      plot.background = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(4, 4, 4, 2))
  # Drawn at the size FCGL_Fig1.ai places it, so the 7.4, 7.5 and 9 pt above are printed points.
  #
  # TRANSPARENT page, 28 December 2026. assemble_main_figures.py lays the connector page down first
  # and the panels over it, and 1D's page spans x 225.40-408.40 on the artboard while the four class
  # brackets of Figure 1E-1H stand at x 405.44-407.60. An opaque white page painted them out from
  # the day they were drawn. James wants the brackets kept tight to 1D's data ("the idea is to have
  # them relatively close to the D data points, so keep them tight to D by giving them a transparent
  # background"), so the page gives way rather than the brackets moving. 1D's own ink ends at 404.56,
  # so nothing of this panel is behind them, and the brackets are the only connector ink inside its
  # rectangle. The exported PNG is unaffected: the connector pages are already transparent and the
  # export flattens onto white.
  msp_panel(msp_reference_lines_under(p), list(points = d, classes = classes),
    FIG1D_PAGE_MM[1L] * FIG1D_LINK_SCALE, FIG1D_PAGE_MM[2L] * FIG1D_LINK_SCALE,
    bg = "transparent")
}

# patchwork draws the wrapper's own plot.margin outside each sub-plot's, and the wrapper takes its
# theme from theme_get() rather than from the plots it holds, so a composed panel pays 5.5 pt of
# default margin on every edge on top of msp_theme()'s 2 mm. It is blank paper: nothing is drawn in
# it and no sub-plot reaches into it. msp_no_wrapper_margin() takes it off, which shortens and
# narrows the page by 11 pt in each dimension with every sub-plot, its type and its data region
# where they were: ggplot's 5.5 pt is 5.4785 PDF pt, so the pair comes to 10.959 pt against the
# whole 11 pt a cairo page can lose, and a data region ends up at most 0.04 pt smaller than it was
# (24 December 2026, so that the figure reaches the reader on one page). Any composed panel carries
# the same 11 pt; see the list in the commit that added this.
msp_no_wrapper_margin <- function(plot, keep_mm = 0) {
  plot + patchwork::plot_annotation(theme = ggplot2::theme(
    plot.margin = ggplot2::margin(keep_mm, keep_mm, keep_mm, keep_mm, "mm")))
}

# Figures 1E-1H. The species-level regression form of this panel drew Figures S2B-S2E until
# 27 December 2026, when Figure S2 gave that area to the sub-class drill-downs
# (scripts/reports/cohort_panels_subclass.R); the saved structural model behind it is unchanged and
# still the source of these tiles.
msp_lipid_structure <- function(io, paths, class) {
  root <- file.path(paths$lipid, "structural_model")
  all_species <- io$csv(file.path(root, "lipids_with_structure.csv"))
  all_species <- subset(all_species, lipid_class %in% c("SM", "BMP", "PG", "TG"))
  d <- subset(all_species, lipid_class == class)
  msp_require(d, c("logfc", "chain_length", "db_position"), "lipid_name")
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  index <- match(d$lipid_name, tt$ID)
  stopifnot(!anyNA(index), all(abs(d$logfc - tt$logFC[index]) < 1e-10),
    nrow(d) == sum(sub("[(].*", "", tt$ID) == class))
  d$display_logfc <- pmax(-1, pmin(1, d$logfc))
  p <- ggplot2::ggplot(d, ggplot2::aes(chain_length, db_position, fill = display_logfc)) +
    ggplot2::geom_tile(width = 1, height = .65) +
    ggplot2::scale_fill_gradient2(low = GONADAL_COLORS[["Ovaries"]], high = GONADAL_COLORS[["Testes"]],
      mid = "white", limits = c(-1, 1), labels = function(x) msp_minus(sprintf("%.1f", x)), name = "log2FC", guide = if (class == "SM")
        # A guide's own theme is not reached by msp_type_rules(), which clamps theme text into
        # MSP_TEXT_PT: plot_theme() cannot see it, so these two sizes have to honour the floor
        # themselves. They were 6.5 and 6 pt, the only type in Figure 1 below the 7 pt rule
        # and are now set at 7 pt. The bar keeps its printed size: it was
        # 13 x 2.4 mm on a page placed at 90%, so 11.7 x 2.16 mm on a page placed at 100%.
        ggplot2::guide_colourbar(display = "rectangles", position = "inside", barheight = grid::unit(11.7, "mm"),
          barwidth = grid::unit(2.16, "mm"), theme = ggplot2::theme(
            legend.title = ggplot2::element_text(size = MSP_TEXT_PT[1L]),
            legend.text = ggplot2::element_text(size = MSP_TEXT_PT[1L]))) else "none") +
    ggplot2::coord_cartesian(xlim = range(all_species$chain_length, na.rm = TRUE) + c(-1, 1),
      ylim = range(all_species$db_position, na.rm = TRUE) + c(-.6, .6), expand = FALSE) +
    ggplot2::labs(title = class, x = "Total carbons", y = "Double bonds") + msp_theme(7.5) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = .5), legend.position.inside = c(.82, .66))
  # 53 x 44 mm drawn, placed at 90% in FCGL_Fig1.ai, so nothing printed at the size it was
  # given: the clamped 7 pt reached the page as 6.3 pt. Drawn at the size it is actually
  # placed (0.9 x), these four link at 100% and MSP_TEXT_PT means printed points again.
  # The four links must be set to 100%; the printed area is unchanged.
  msp_panel(p, d, 53 * .9, 44 * .9)
}

msp_lipid_chains <- function(io, paths, length_only) {
  d <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  d$lipid_class <- sub("[(].*", "", d$ID)
  sphingolipids <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")
  inner <- ifelse(grepl("[(]", d$ID), sub("^[^(]*\\((.*)\\)$", "\\1", d$ID), "")
  chains <- lapply(strsplit(inner, "[_/]"), function(x) x[x != "0:0"])
  sphingolipid <- d$lipid_class %in% sphingolipids
  has_chains <- lengths(chains) >= 2 & !(d$lipid_class == "CL" & lengths(chains) < 4)
  has_acyl <- lengths(chains) == 2 & grepl("/", inner, fixed = TRUE)
  resolved <- which(ifelse(sphingolipid, has_acyl, has_chains))
  long <- do.call(rbind, lapply(resolved, function(i) {
    slot <- if (sphingolipid[i]) c("Sphingoid base", "N-acyl") else "Glycerolipid"
    data.frame(ID = d$ID[i], lipid_class = d$lipid_class[i], t = d$t[i], q = d$adj.P.Val[i], set = slot,
      chain = sub("^[OP]-", "", sub("[;(].*$", "", chains[[i]])))
  }))
  stopifnot(all(grepl("^[0-9]+:[0-9]+$", long$chain)))
  long <- unique(long)
  if (length_only) {
    points <- subset(long, set == "N-acyl")
    points$length <- as.integer(sub(":.*", "", points$chain))
    points$group <- ifelse(points$q < .05, ifelse(points$t > 0, "Testes", "Ovaries"), "Other")
    s <- do.call(rbind, lapply(split(points, points$length), function(x) data.frame(length = x$length[1L],
      n = nrow(x), median_t = stats::median(x$t), pct_female = 100 * mean(x$t < 0))))
    y <- max(points$t) + 7   # both rows of labels clear the highest point
    p <- ggplot2::ggplot(points, ggplot2::aes(length, t)) +
      ggplot2::annotate("rect", xmin = 15.5, xmax = 16.5, ymin = -Inf, ymax = Inf, fill = "#FCE6E6") +
      ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey45") +
      ggplot2::geom_point(ggplot2::aes(colour = group), position = ggplot2::position_jitter(width = .30, height = 0, seed = 1), size = 1) +
      ggplot2::geom_segment(data = s, ggplot2::aes(x = length - .38, xend = length + .38, y = median_t, yend = median_t), linewidth = .5) +
      ggplot2::geom_text(data = s, ggplot2::aes(x = length, y = y, label = n), size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
      ggplot2::geom_text(data = s, ggplot2::aes(x = length, y = y - 3.3, label = sprintf("%.0f%%", pct_female)),
        colour = GONADAL_COLORS[["Ovaries"]], size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
      ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Other = "grey64"), labels = gonad_labels, name = NULL) +
      ggplot2::labs(x = "Sphingolipid N-acyl chain length (carbons)", y = "Gonadal sex bias (t)") +
      msp_theme() + ggplot2::theme(legend.position = "top")
    return(msp_panel(p, list(points = points, chain_length = s), 148, 63))
  }
  sets <- split(long, long$set)
  sets[["Any position"]] <- long
  stats <- lapply(names(sets), function(set) {
    x <- sets[[set]]
    ref <- unique(x[c("ID", "lipid_class", "t")])
    s <- do.call(rbind, lapply(split(x$ID, x$chain), function(ids) {
      members <- ref$ID %in% ids
      t <- ref$t[members]
      data.frame(set = set,
        n_species = length(t), n_classes = length(unique(ref$lipid_class[members])), n_reference = nrow(ref),
        median_t = stats::median(t), pct_female = 100 * mean(t < 0),
        p_ranksum = if (length(t) >= 2 && sum(!members) >= 2) stats::wilcox.test(t, ref$t[!members])$p.value else NA_real_,
        p_signedrank = if (length(t) >= 2) stats::wilcox.test(t)$p.value else NA_real_)
    }))
    s$chain <- row.names(s)
    s$q_ranksum <- stats::p.adjust(s$p_ranksum, "BH")
    s$q_signedrank <- stats::p.adjust(s$p_signedrank, "BH")
    s
  })
  s <- do.call(rbind, stats)
  show <- subset(s, n_species >= 5 & set %in% c("Glycerolipid", "N-acyl"))
  show$key <- paste(show$set, show$chain)
  chain_order <- order(show$set, as.integer(sub(":.*", "", show$chain)), as.integer(sub(".*:", "", show$chain)))
  show$key <- factor(show$key, levels = rev(show$key[chain_order]))
  show$group <- ifelse(show$q_signedrank < .05, ifelse(show$median_t > 0, "Testes", "Ovaries"), "Other")
  points <- subset(long, paste(set, chain) %in% show$key)
  points$key <- factor(paste(points$set, points$chain), levels = levels(show$key))
  margin_x <- max(points$t) + 9
  p <- ggplot2::ggplot(points, ggplot2::aes(t, key)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey50") +
    ggplot2::geom_point(colour = "grey69", size = .62, position = ggplot2::position_jitter(width = 0, height = .2, seed = 1)) +
    ggplot2::geom_point(data = show, ggplot2::aes(median_t, key, fill = group), shape = 23, size = 1.6, stroke = .23) +
    ggplot2::geom_text(data = show, ggplot2::aes(x = margin_x, y = key, label = paste(n_species, n_classes, sep = " / ")),
      hjust = 1, family = manuscript_panel_font, size = 6.5, size.unit = "pt") +
    ggplot2::scale_fill_manual(values = c(GONADAL_COLORS, Other = "grey75"), labels = gonad_labels, name = NULL) +
    ggplot2::scale_y_discrete(labels = function(x) sub("^.* ", "", x)) +
    ggplot2::facet_grid(set ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(x = "Gonadal sex bias (t)", y = "Acyl chain", subtitle = "Counts at right give species / classes") +
    msp_theme(7.5) + ggplot2::theme(legend.position = "top", strip.background = ggplot2::element_blank())
  msp_panel(p, list(points = points, all_chain_statistics = s, displayed_chain_statistics = show), 96, 139)
}

# lipid_classes_below_enrichment_threshold: the classes Figure 1D cannot show. Figure 1D's rows are the Workflow 03 class
# enrichment, which tests a class only when it holds at least lipid_class_min_species species
# (5, scripts/core/lipid_classes.R; it is the decoupleR minsize, not a drawing rule, so lowering
# it would change every class score and the BH correction with them). Nine classes fall below it.
# The threshold is about how many species the export annotates, not how large their effects are:
# of these 21 species SHexCer(34:2;O2) has the 6th largest |t| in the whole 1,069-feature
# lipidome and two of the three Hex3Cer species are inside the top 15% (the third is just
# outside, rank 164 of 1,069), while others are flat. The panel shows all of them with their
# rank, so both halves of that are visible.
# (Before the 22 December deduplication, Workflow 49, this read ten classes, 22 species, 7th
# largest |t| in 1,254 features and all three Hex3Cer species inside the top 15%.)
# Uridine-5-diphosphoacetylglucosamine is a nucleotide sugar, not a lipid. It was in the export and
# so in this panel, as UDP-GlcNAc, until the 22 December deduplication removed it. The relabel below
# matches nothing today; it is kept in case an export brings the species back.
msp_sparse_lipid_classes <- function(io, paths) {
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  tested <- io$csv(file.path(paths$lipid, "enrichment/lipid_class_enrichment_gonadal.csv"))$lipid_class
  # Figure 1D takes the class from the name before the first bracket; the repository's shared rule
  # (harmonised_lipid_class) does the same but also folds the CoQ homologues into one class, which is
  # what keeps CoQ8 and CoQ9 together here. The two rules select exactly the same species, asserted
  # below, so this panel is still the complement of Figure 1D.
  tt$lipid_class <- harmonised_lipid_class(tt$ID)
  tt$abs_t_rank <- rank(-abs(tt$t), ties.method = "min")
  figure_1d <- sub("[(].*", "", tt$ID) %in% tested
  d <- tt[!tt$lipid_class %in% tested, c("ID", "lipid_class", "logFC", "t", "P.Value", "adj.P.Val", "abs_t_rank")]
  counts <- table(d$lipid_class)
  stopifnot(nrow(d) > 0L, max(counts) < lipid_class_min_species, setequal(d$ID, tt$ID[!figure_1d]))
  d$label <- ifelse(d$ID == "Uridine-5-diphosphoacetylglucosamine", "UDP-GlcNAc", d$ID)
  d$group <- ifelse(d$t > 0, "Testes", "Ovaries")
  d$significant <- d$adj.P.Val <= .05
  d$species_in_class <- as.integer(counts[d$lipid_class])
  # Classes by their strongest species, species by effect within the class, so the rows read
  # downwards from the largest male bias to the largest female bias.
  strongest <- tapply(abs(d$t), d$lipid_class, max)
  d <- d[order(-strongest[d$lipid_class], -d$t), ]
  d$label <- factor(d$label, levels = rev(d$label))
  # Two columns, eleven rows and ten (21 species; 11 + 11 before the 22 December deduplication). One
  # column of all of them needs about 86 mm of height, and the figure has no page left for that even
  # after its own panels were cut down (20 December 2026); eleven rows fit a 42 mm row beside them.
  # The split is purely layout: the order is unchanged and reads down the first column, then the second.
  limits <- range(c(0, d$t)) * 1.08   # zero always in view; no empty half when one side is longer
  d$column <- rep(1:2, each = ceiling(nrow(d) / 2))[seq_len(nrow(d))]
  column_plot <- function(part) {
    axis_title <- "Gonadal sex bias (t)"   # on both columns, so the two line up exactly
    pts <- ggplot2::ggplot(part, ggplot2::aes(t, droplevels(label))) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .25) +
      ggplot2::geom_point(ggplot2::aes(colour = group, fill = group, shape = significant),
        size = 1.2, stroke = .4) +
      ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
      ggplot2::scale_fill_manual(values = GONADAL_COLORS, guide = "none") +
      ggplot2::scale_shape_manual(values = c(`TRUE` = 21L, `FALSE` = 1L), guide = "none") +
      ggplot2::scale_x_continuous(breaks = c(-10, 0, 10, 20)) +
      ggplot2::coord_cartesian(xlim = limits) +
      ggplot2::labs(x = axis_title, y = NULL) + msp_theme(6.5) +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = 5.6),
        plot.margin = ggplot2::margin(1, .4, 1, 1, "mm"))
    rnk <- ggplot2::ggplot(part, ggplot2::aes(y = droplevels(label))) +
      ggplot2::geom_text(ggplot2::aes(x = 0, label = format(abs_t_rank, big.mark = ",", trim = TRUE)),
        family = manuscript_panel_font, size = 5.6 / ggplot2::.pt) +
      ggplot2::facet_grid(~"|t| rank") +
      ggplot2::scale_x_continuous(limits = c(-1, 1), breaks = 0, labels = "") +
      ggplot2::labs(x = " ", y = NULL) + msp_theme(6.5) +
      ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(), strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = 6),
        plot.margin = ggplot2::margin(1, 1, 1, 0, "mm"))
    patchwork::wrap_plots(pts, rnk, nrow = 1, widths = c(3.6, 1))
  }
  plot <- patchwork::wrap_plots(column_plot(d[d$column == 1L, ]),
    column_plot(d[d$column == 2L, ]), nrow = 1)
  # The two columns set their own 1 mm margin, so the wrapper's 5.5 pt (above) was not duplicating a
  # 2 mm margin here but making the page edge 2.94 mm. Keeping 1 mm on the wrapper leaves the panel
  # the same 2 mm of clear paper as the rest of the figure and gives back 5.33 pt in each dimension.
  # 138 x 40.4 mm is 391 x 114 pt against the 396 x 119 pt of 140 x 42: 5 pt narrower and shorter, a
  # third of a point less than the margin returns, so the two columns gain that third of a point
  # rather than losing any (24 December 2026, so that the figure reaches the reader on one page).
  msp_panel(msp_no_wrapper_margin(plot, keep_mm = 1), list(species = d), 138, 40.4)
}

msp_diet_reference <- function(io, paths) {
  effects <- cf453_manuscript_lipid_contrasts(io$csv(paths$diet))
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  stopifnot(!anyDuplicated(effects$lipid_label))
  d <- dplyr::inner_join(effects, data.frame(lipid_label = tt$ID, fcg_t = tt$t, fcg_q = tt$adj.P.Val), by = "lipid_label")
  d$pooled_WD <- (d$female_log2_WD_SD + d$male_log2_WD_SD) / 2
  d$remodelled <- d$female_BH_q <= .05 & d$male_BH_q <= .05 & sign(d$female_log2_WD_SD) == sign(d$male_log2_WD_SD)
  candidates <- which(d$remodelled)
  top <- head(candidates[order(-abs(d$pooled_WD[candidates]), d$lipid[candidates])], 50L)
  d$top <- seq_len(nrow(d)) %in% top
  d$group <- ifelse(d$fcg_t > 0, "Testes", "Ovaries")
  selected <- subset(d, top)
  summary <- do.call(rbind, lapply(list(Remodelled = subset(d, remodelled), `Top 50` = selected), function(x) {
    test <- stats::cor.test(x$pooled_WD, x$fcg_t)
    data.frame(n = nrow(x), r = unname(test$estimate), p = test$p.value)
  }))
  summary$group <- row.names(summary)
  d$display_group <- ifelse(d$top, d$group, ifelse(d$remodelled, "Remodelled", "Other"))
  d <- d[order(d$top), ]
  pts <- ggplot2::ggplot(d, ggplot2::aes(pooled_WD, fcg_t, colour = display_group)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey55") +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey55") +
    ggplot2::geom_point(size = .9, stroke = 0) +
    ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Remodelled = "grey52", Other = "grey82"), labels = gonad_labels, name = NULL) +
    ggplot2::labs(title = sprintf("Top %d diet-responsive: %d male-biased", nrow(selected), sum(selected$fcg_t > 0)), x = "Pooled WD versus SD log2FC", y = "FCG gonadal sex bias (t)",
      subtitle = paste(sprintf("%s (n = %d) · r = %.2f · p = %.2f", summary$group, summary$n, summary$r, summary$p), collapse = "\n")) +
    msp_theme(7.5) + ggplot2::theme(legend.position = "bottom", legend.margin = ggplot2::margin(0, 0, 0, 0))
  # 78 x 70 mm, so that the whole of Figure S18 fits one page. The source table names every lipid.
  msp_panel(pts, list(matched = d, correlation = summary), 78, 70)
}

msp_lipids <- function(panel, io, paths) {
  classes <- stats::setNames(c("SM", "BMP", "PG", "TG"), c("1E", "1F", "1G", "1H"))
  if (panel %in% names(classes)) return(msp_lipid_structure(io, paths, classes[[panel]]))
  if (panel %in% c("1B", "S1A")) return(msp_lipid_pca(io, paths, panel == "S1A"))
  if (panel %in% c("1C", "S1C")) return(msp_lipid_gdx(io, paths, panel == "S1C"))
  if (panel == "1D") return(msp_lipid_class_strip(io, paths))
  if (panel == "lipid_classes_below_enrichment_threshold") return(msp_sparse_lipid_classes(io, paths))
  if (panel %in% c("S8A", "S8B")) return(msp_lipid_chains(io, paths, panel == "S8B"))
  if (panel == "S19C") return(msp_diet_reference(io, paths))
  result <- switch(panel,
    S1B = msp_volcano(msp_lipid_effects(io, paths, "XY vs XX"), "Lipid log2FC (XY versus XX)",
      ALLOSOME_COLORS, probability = "P.Value", curved = FALSE),
    # 24 December 2026: at ggrepel's default clearance the repulsion settled with SHexCer(34:2;O2) and
    # PC(20:0_20:3) printed on top of each other - the same baseline to 0.02 pt, overlapping over
    # 33.59 pt, 74% of the width of the shorter - so neither could be read. It is not edge clipping;
    # the longer of the two stopped 8.3 pt short of the page. Nor is it the seed: msp_labels() already
    # seeds the repulsion at 706, and the arrangement is the same under other seeds and at 20,000
    # iterations, so it is where the forces settle rather than a run that stopped early. Raising the
    # clearance to .30 separates all seven names on a 215 x 181 pt page that does not change size.
    # Measured over the rendered page: .18 to .26 still collide, .30 and .34 are clean, and from .34
    # with more point clearance upwards a name is pushed off the page, so .30 sits in the middle of
    # the window rather than at its edge. Only this panel passes label_padding, so S1B (which labels
    # nothing) and S1E (clean as drawn) are untouched.
    S1D = msp_volcano(msp_lipid_effects(io, paths, "XXT vs XXO"), "Lipid log2FC (XXT versus XXO)",
      GONADAL_COLORS, labels = 8L, label_padding = .30),
    S1E = msp_volcano(io$csv(file.path(paths$lipid, "wild_type_validation/FigS1E_XYT_vs_XYT_WT_results.csv")),
      "Lipid log2FC (FCG XYT versus WT XYT)", stats::setNames(unname(GONADAL_COLORS), c("WT XYT", "FCG XYT")), labels = 8L))
  msp_panel(result$plot, result$data, if (panel == "S1B") 53 else 76, if (panel == "S1B") 48 else 64)
}
