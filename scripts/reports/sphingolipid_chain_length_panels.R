# Figure 3, panels A, B, C, E, F and G: the N-acyl chain-length circuit of hepatic sphingolipids.
#
#   Rscript scripts/reports/sphingolipid_chain_length_panels.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=DIR    # to a scratch directory
#
# Panel D, the design schematic of the knockdown round the figure follows, is drawn by
# scripts/reports/enzyme_knockdown_design_schematic.R.
#
# WHAT THE PANELS SAY.
#   A  The gonadal sex effect on human plasma sphingolipids by inferred N-acyl chain length.
#   B  The a priori panel of chain-length and saturation enzymes, by substrate group, against the
#      hepatocyte gonadal sex bias; the enzymes the knockdown arms follow are set in bold.
#   C  The same enzymes under male gonadectomy against that sex bias.
#   E  Knockdown efficiency of every arm the figure follows, in the box idiom of Figure 4E.
#   F  The knockdown effect by N-acyl chain length over the in vivo sex effect on the same axis.
#   G  The knockdown effect by lipid class, one prespecified set per row, across the text width.
#
# ONE PAGE, ONE TYPE SIZE AND ONE KEY. The panels were drawn for other figures before this one took
# them, so each arrived in its old figure's type. Every axis title on this page is 8 pt with the
# first-submission bold keyword and everything else is 7 pt; A, which came from Figure 1 at base
# size 9, is re-themed here rather than in its producer, which still draws the supplementary copy.
# Red and blue are the gonadal palette throughout and nothing else is coloured: in A and in F's
# upper panel they are the sex the lipid is biased towards, and in B, C, E and G the sex the gene
# is biased towards. The key is written as coloured words in B and F, in B's wording both times.
#
# GENE NAMES ARE PLACED BY MEASUREMENT, NOT BY ggrepel. ggrepel settles a label at draw time, so the
# result is not in ggplot_build() and cannot be asserted; names then sit on markers that are not
# their own. Here every name is searched for in the panel's own page points and "no name touches a
# marker or another name" is a stopifnot, so a later re-layout cannot quietly bring the collisions
# back. Hard-coded page coordinates are the house idiom for this figure; these are computed rather
# than typed, but live in the same space.
#
# NOTHING HERE FITS A MODEL. Every value is read from the saved release tables and asserted against
# them; the jitter seeds are fixed so that no point moves between runs.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")

CUR <- "results/current"
S01 <- file.path(CUR, "01_gonadal_sex_and_hepatic_lipid_homeostasis")
S02 <- file.path(CUR, "02_gonadal_sex_and_hepatocyte_gene_expression")
S03 <- file.path(CUR, "03_gonadal_sex_biased_regulatory_circuitry")
CS  <- file.path(S03, "in_vitro_validation/chain_specificity/tables")

FEMALE <- unname(GONADAL_COLORS[["Ovaries"]])
MALE   <- unname(GONADAL_COLORS[["Testes"]])
msp_fs <- 7 / ggplot2::.pt
sparse <- function(keep) function(v) ifelse(v %in% keep, sub("-", "\u2212", v), "")
hexof <- function(name) toupper(grDevices::rgb(t(grDevices::col2rgb(name)), maxColorValue = 255))

## The siRNA arms the figure follows, in one order shared by the efficiency panel and the class
## panel. The arm ordered against Elovl3 depletes Elovl1 and is reported as an Elovl1 knockdown.
ARMS_ORDER <- c(Cers6 = "Cers6", Elovl1 = "Elovl3", Sgms1 = "Sgms1", Scd1 = "Scd1")
LEAD <- "Cers6"

## The gonadal colour of an arm is the sign of that gene's own hepatocyte gonadal logFC, read from
## the saved fit. E colours its gene names this way and G colours its rows this way, so the two
## read the same table rather than each carrying its own copy of the answer.
arm_gonadal_colours <- function(genes, dir_S02) {
  ttop <- utils::read.csv(file.path(dir_S02, "pseudobulk/ttop_full_long.csv"))
  ttop <- ttop[ttop$cell_type == "Hepatocytes" & ttop$contrast == "Testes vs Ovaries" &
                 ttop$gene %in% genes, ]
  ttop <- ttop[match(genes, ttop$gene), ]
  stopifnot("an arm has no hepatocyte gonadal fit" = nrow(ttop) == length(genes),
            "an arm is not sex-biased in hepatocytes" = all(ttop$adj.P.Val < .05))
  structure(stats::setNames(ifelse(ttop$logFC < 0, FEMALE, MALE), genes), logFC = ttop$logFC)
}

## gridtext collapses every whitespace run and whitespace entity to one space and ignores padding on
## an inline span, so a gap between key words is a space set larger.
key_word <- function(label, colour, italic = FALSE) {
  mark <- if (italic) "***" else "**"
  sprintf("<span style='color:%s'>%s%s%s</span>", colour, mark, label, mark)
}
key_line <- function(labels, colours, italic = FALSE, gap_pt = 22) {
  gap <- sprintf("<span style='font-size:%gpt'> </span>", gap_pt)
  paste(mapply(key_word, labels, colours, MoreArgs = list(italic = italic)), collapse = gap)
}

## ---------------------------------------------------------------------
## Gene names placed by measurement, not by ggrepel.
## ggrepel settles a label's position at draw time, so the result is not in ggplot_build() and
## cannot be asserted, and when it was used here six names in B and five
## in C sat on markers that were not their own. Here every name is placed by a search in the
## panel's own page points, and "no name touches a marker or another name" is a stopifnot, so a
## later re-layout cannot quietly bring the collisions back. Hard-coded page coordinates are the

## ---------------------------------------------------------------------
LBL_SIZE   <- 7       # pt, the house in-panel label size
LBL_PAD_X  <- 1.8     # pt of clearance either side of the measured glyph box
LBL_HALF_H <- 5.0     # pt above and below the centre; a 7 pt line box is 7.8 pt tall
LBL_CLEAR  <- 0.6     # pt of clearance demanded around a marker
LBL_GAP    <- 1.6     # pt of clearance demanded between two names
LBL_RADII  <- c(8, 10, 12.5, 15.5, 19, 23, 28, 34, 41)
LBL_ANGLES <- seq(0, 350, by = 10)

## The panel rectangle in page points, and the data range it carries.
panel_geometry <- function(plot, width_pt, height_pt) {
  f <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(f, width = width_pt / 72, height = height_pt / 72,
                       family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plot)
  at <- g$layout[g$layout$name == "panel", ]
  stopifnot(nrow(at) == 1L)
  w <- grid::convertWidth(g$widths, "pt", valueOnly = TRUE)
  h <- grid::convertHeight(g$heights, "pt", valueOnly = TRUE)
  pp <- ggplot2::ggplot_build(plot)$layout$panel_params[[1L]]
  list(w = width_pt - sum(w[-seq(at$l, at$r)]), h = height_pt - sum(h[-seq(at$t, at$b)]),
       left = sum(w[seq_len(at$l - 1L)]), top = sum(h[seq_len(at$t - 1L)]),
       xr = pp$x.range, yr = pp$y.range)
}

## The width of the plotting area, in page points, for a panel that may carry several facets:
## panel_geometry() above answers only for a single-panel plot.
plotting_width_pt <- function(plot, width_pt, height_pt) {
  f <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(f, width = width_pt / 72, height = height_pt / 72,
                       family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plot)
  at <- g$layout[grepl("^panel", g$layout$name), ]
  stopifnot(nrow(at) >= 1L)
  w <- grid::convertWidth(g$widths, "pt", valueOnly = TRUE)
  width_pt - sum(w[-seq(min(at$l), max(at$r))])
}

## A label box against a set of discs, in page points.
lbl_clear <- function(cx, cy, hw, hh, o) {
  if (is.null(o) || !nrow(o)) return(TRUE)
  nx <- pmin(pmax(o$x, cx - hw), cx + hw)
  ny <- pmin(pmax(o$y, cy - hh), cy + hh)
  all((o$x - nx)^2 + (o$y - ny)^2 >= (o$r + LBL_CLEAR)^2)
}

## lab needs x, y, label, face, own_r; hard/soft need x, y, r - all in data coordinates.
## Candidates are tried radius-major, so a name stays as close to its marker as it can.
place_labels <- function(geo, lab, hard, soft = NULL) {
  sx <- geo$w / diff(geo$xr); sy <- geo$h / diff(geo$yr)
  to_pt <- function(o) if (is.null(o) || !nrow(o)) NULL else
    data.frame(x = (o$x - geo$xr[1L]) * sx, y = (o$y - geo$yr[1L]) * sy, r = o$r)
  H <- to_pt(hard); S <- to_pt(soft)
  lab$px <- (lab$x - geo$xr[1L]) * sx
  lab$py <- (lab$y - geo$yr[1L]) * sy
  lab$hw <- vapply(seq_len(nrow(lab)),
                   function(i) msp_width_pt(lab$label[i], LBL_SIZE, lab$face[i]), 0) / 2 + LBL_PAD_X
  lab$hh <- LBL_HALF_H
  cand <- expand.grid(a = LBL_ANGLES, r = LBL_RADII)
  lab$cx <- NA_real_; lab$cy <- NA_real_
  for (i in seq_len(nrow(lab))) {
    for (pass in 1:2) {                       # the second pass gives up on the soft obstacles
      for (k in seq_len(nrow(cand))) {
        cx <- lab$px[i] + cand$r[k] * cospi(cand$a[k] / 180)
        cy <- lab$py[i] + cand$r[k] * sinpi(cand$a[k] / 180)
        if (cx - lab$hw[i] < 1 || cx + lab$hw[i] > geo$w - 1) next
        if (cy - lab$hh[i] < 1 || cy + lab$hh[i] > geo$h - 1) next
        if (!lbl_clear(cx, cy, lab$hw[i], lab$hh[i], H)) next
        if (pass == 1L && !lbl_clear(cx, cy, lab$hw[i], lab$hh[i], S)) next
        done <- which(!is.na(lab$cx))
        if (length(done) && any(abs(cx - lab$cx[done]) < lab$hw[i] + lab$hw[done] + LBL_GAP &
                                abs(cy - lab$cy[done]) < lab$hh[i] + lab$hh[done] + LBL_GAP)) next
        lab$cx[i] <- cx; lab$cy[i] <- cy
        break
      }
      if (!is.na(lab$cx[i])) break
    }
  }
  stopifnot("a gene name could not be placed clear of the markers" = !anyNA(lab$cx))
  ## the leader runs from the marker's rim to the nearest point of the label box
  ex <- pmin(pmax(lab$px, lab$cx - lab$hw), lab$cx + lab$hw)
  ey <- pmin(pmax(lab$py, lab$cy - lab$hh), lab$cy + lab$hh)
  d  <- sqrt((ex - lab$px)^2 + (ey - lab$py)^2)
  step <- pmin(lab$own_r + LBL_CLEAR, d) / pmax(d, 1e-9)
  ## A name is drawn bare only when it has carried itself more than a marker's width from its own
  ## marker AND that marker is the clearly nearest one to its box. Otherwise it gets a leader, so
  ## a reader never has to guess which marker a name belongs to - which is the fault being fixed.
  own <- vapply(seq_len(nrow(lab)),
                function(i) which.min((H$x - lab$px[i])^2 + (H$y - lab$py[i])^2), 0L)
  unambiguous <- vapply(seq_len(nrow(lab)), function(i) {
    nx <- pmin(pmax(H$x, lab$cx[i] - lab$hw[i]), lab$cx[i] + lab$hw[i])
    ny <- pmin(pmax(H$y, lab$cy[i] - lab$hh[i]), lab$cy[i] + lab$hh[i])
    gap <- sqrt((H$x - nx)^2 + (H$y - ny)^2) - H$r
    o <- order(gap)
    o[1L] == own[i] && gap[o[2L]] - gap[o[1L]] > 1.5
  }, TRUE)
  ## and only when the leader would be long enough to read as one rather than as a stray tick
  lab$leader  <- (d > lab$own_r + 2.5 | !unambiguous) & (d - lab$own_r - LBL_CLEAR) > 3
  lab$lab_x   <- geo$xr[1L] + lab$cx / sx;                      lab$lab_y   <- geo$yr[1L] + lab$cy / sy
  lab$seg_x   <- geo$xr[1L] + (lab$px + (ex - lab$px) * step) / sx
  lab$seg_y   <- geo$yr[1L] + (lab$py + (ey - lab$py) * step) / sy
  lab$seg_xe  <- geo$xr[1L] + ex / sx;                          lab$seg_ye  <- geo$yr[1L] + ey / sy
  lab
}

## The test the placement has to pass, in the same page points.
label_overlaps <- function(geo, lab, obstacles) {
  sx <- geo$w / diff(geo$xr); sy <- geo$h / diff(geo$yr)
  ox <- (obstacles$x - geo$xr[1L]) * sx; oy <- (obstacles$y - geo$yr[1L]) * sy
  cx <- (lab$lab_x - geo$xr[1L]) * sx;   cy <- (lab$lab_y - geo$yr[1L]) * sy
  on_marker <- 0L; on_label <- 0L
  for (i in seq_len(nrow(lab))) {
    nx <- pmin(pmax(ox, cx[i] - lab$hw[i]), cx[i] + lab$hw[i])
    ny <- pmin(pmax(oy, cy[i] - lab$hh[i]), cy[i] + lab$hh[i])
    on_marker <- on_marker + sum((ox - nx)^2 + (oy - ny)^2 < (obstacles$r + LBL_CLEAR)^2)
    j <- seq_len(nrow(lab)) > i
    if (any(j)) on_label <- on_label +
      sum(abs(cx[i] - cx[j]) < lab$hw[i] + lab$hw[j] + LBL_GAP &
          abs(cy[i] - cy[j]) < lab$hh[i] + lab$hh[j] + LBL_GAP)
  }
  c(on_marker = on_marker, on_label = on_label)
}

## A marker's radius in page points, from its ggplot size (and stroke, for a ringed point).
dot_r <- function(size, stroke = 0) size * ggplot2::.pt / 2 + stroke / 2

## The placed names, their leaders and a coord that holds the panel to the range they were
## measured against - a text layer would otherwise retrain the scales and move everything.
label_layers <- function(geo, lab, colour_var = "direction", leader_pt = 0.3) {
  leaders <- lab[lab$leader, , drop = FALSE]
  out <- list()
  if (nrow(leaders))
    out <- c(out, list(ggplot2::geom_segment(data = leaders,
      ggplot2::aes(x = seg_x, y = seg_y, xend = seg_xe, yend = seg_ye,
                   colour = .data[[colour_var]]),
      linewidth = msp_pt_to_linewidth(leader_pt), inherit.aes = FALSE, show.legend = FALSE)))
  c(out, list(ggplot2::geom_text(data = lab,
      ggplot2::aes(x = lab_x, y = lab_y, label = label, colour = .data[[colour_var]],
                   fontface = face),
      family = manuscript_panel_font, size = LBL_SIZE / ggplot2::.pt, hjust = .5, vjust = .5,
      inherit.aes = FALSE, show.legend = FALSE),
    ggplot2::coord_cartesian(xlim = geo$xr, ylim = geo$yr, expand = FALSE)))
}

## The geometry the names were placed against must still be the geometry that is drawn.
check_geometry <- function(plot, geo, width_pt, height_pt, what) {
  got <- panel_geometry(plot, width_pt, height_pt)
  stopifnot(what = abs(got$w - geo$w) < 1e-6 && abs(got$h - geo$h) < 1e-6 &&
              max(abs(got$xr - geo$xr)) < 1e-9 && max(abs(got$yr - geo$yr)) < 1e-9)
  invisible(got)
}

## ---------------------------------------------------------------------
## Panel G: the knockdown effect by lipid class, one message per row.
## Each row names its own prespecified set beside the siRNA and prints that set's prespecified
## rank-sum p read from prespecified_chain_tests.csv (model primary_blocked) rather than typed.
## COLOUR. The row is drawn in the gonadal colour of the gene it knocks down - the colour that
## gene's name already carries in B, C and E - so the page uses one two-colour key throughout and
## the siRNA name in the strip is the coloured word that states it. A set marked in a row that is
## not its own test (the C16:0 N-acyl sphingolipids are marked in the Sgms1 row as well as in the
## Cers6 row) is drawn in a mid grey and sits under the row's own set, so only the set the row is
## about is in colour. Where a set occurs in a class, a thick coloured median bar sits against a
## thin grey one for the rest of that class: descriptive, and not the test, whose reference set
## differs by row. A 1.2 pt tick under each class name binds the angled labels to their columns.
## ---------------------------------------------------------------------
G_KEEP <- c("Cers6", "Sgms1", "Scd1")
G_SET  <- c(Cers6 = "C16:0 N-acyl sphingolipid", Sgms1 = "Sphingomyelin",
            Scd1  = "Glycerolipid with 16:1 or 18:1")
## the same strings, broken for the strip
G_SET_WRAP <- c(Cers6 = "C16:0 N-acyl<br>sphingolipid", Sgms1 = "Sphingomyelin",
                Scd1  = "Glycerolipid with<br>16:1 or 18:1")
stopifnot(identical(unname(gsub("<br>", " ", G_SET_WRAP)), unname(G_SET)))
## the prespecified test each row is about, named exactly as the results table names it
G_TEST <- c(Cers6 = "C16:0 N-acyl sphingolipids vs other N-acyl-resolved sphingolipids",
            Sgms1 = "SM vs all other lipids",
            Scd1  = paste("Chain-resolved glycerolipids carrying 16:1 or 18:1 vs other",
                          "chain-resolved glycerolipids"))
G_LEVELS <- c(unname(G_SET), "Other")   # every value the saved highlight column takes
G_NOTED  <- "grey30"      # a prespecified set marked in a row that is not that set's own test;
                          # darker than the grey55 median of the rest of a class, so the thick bar
                          # it carries cannot be read as that class's own median
G_BG     <- "grey80"      # the background cloud, paler than the points it sits behind
G_SPAN   <- 1000          # arbitrary units; the panel's x limits
G_GAP    <- 10            # a constant gap between classes
G_POW    <- 0.55          # sublinear, so MLCL keeps a readable floor against TG
G_FLOOR  <- 8             # species-equivalents: no class is thinner than this
G_SEED   <- 1L            # fixed, so no point moves between runs

g_p_text <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))


build_G <- function(S03, arm_colours, bands = FALSE, medians = TRUE, bg_size = .38, fg_size = 1.7,
                    ticks = TRUE, rules = FALSE, width_pt = 577, height_pt = 295) {
  stopifnot("Figure 3G has no gonadal colour for a row" = all(G_KEEP %in% names(arm_colours)),
            "Figure 3G would draw a colour that is not the gonadal palette" =
              all(arm_colours[G_KEEP] %in% c(FEMALE, MALE)))
  src <- file.path(S03, "in_vitro_validation/enzyme_knockdown")
  g_points <- utils::read.csv(file.path(src, "source_data", "FigureS13B_points.csv"),
                              stringsAsFactors = FALSE)
  order_classes <- names(sort(tapply(g_points$t[g_points$sirna == "Scd1"],
    g_points$lipid_class[g_points$sirna == "Scd1"], length), decreasing = TRUE))
  h <- g_points[g_points$sirna %in% G_KEEP, ]
  h$sirna <- factor(h$sirna, levels = G_KEEP)
  h$lipid_class <- factor(h$lipid_class, levels = order_classes)
  n_class <- as.integer(table(h$lipid_class[h$sirna == G_KEEP[1]])[order_classes])
  stopifnot(length(n_class) == 18L, nrow(h) == 2217L,
            sum(n_class) * length(G_KEEP) == nrow(h))

  width_u <- pmax(n_class, G_FLOOR)^G_POW
  width_u <- width_u / sum(width_u) * (G_SPAN - length(n_class) * G_GAP)
  centre_u <- cumsum(width_u + G_GAP) - width_u / 2 - G_GAP / 2
  names(width_u) <- names(centre_u) <- order_classes
  stopifnot(min(width_u) > 0, max(centre_u + width_u / 2) < G_SPAN)
  h$x <- centre_u[as.character(h$lipid_class)] +
    withr::with_seed(G_SEED, stats::runif(nrow(h), -.45, .45)) *
    width_u[as.character(h$lipid_class)]

  ## "own" is the set the row's prespecified test is about; "noted" is a set marked in this row
  ## that another row tests. The colour is the arm's, so the key is the siRNA name in the strip.
  h$mark <- ifelse(h$highlight == "Other", "Other",
    ifelse(h$highlight == G_SET[as.character(h$sirna)],
           paste0("own:", as.character(h$sirna)), "noted"))
  g_marks <- c(stats::setNames(unname(arm_colours[G_KEEP]), paste0("own:", G_KEEP)),
               noted = G_NOTED, Other = G_BG)
  stopifnot("Figure 3G draws a colour outside the gonadal palette and its greys" =
    all(g_marks %in% c(FEMALE, MALE, G_NOTED, G_BG)),
            "Figure 3G marks a set it cannot colour" = all(h$mark %in% names(g_marks)))

  fg <- h[h$highlight != "Other", ]
  got <- table(factor(fg$highlight, levels = G_LEVELS))
  stopifnot("a prespecified set has lost or gained points" =
    got[["C16:0 N-acyl sphingolipid"]] == 20L && got[["Sphingomyelin"]] == 28L &&
    got[["Glycerolipid with 16:1 or 18:1"]] == 254L && nrow(fg) == 302L)
  ## the borrowed set goes down first, so the row's own set is never hidden under it
  fg <- fg[order(fg$mark != "noted"), ]

  pre <- utils::read.csv(file.path(src, "tables", "prespecified_chain_tests.csv"),
                         stringsAsFactors = FALSE)
  pre <- pre[pre$model == "primary_blocked" & pre$prespecified & pre$sirna == pre$test_target, ]
  g_p <- vapply(G_KEEP, function(s) {
    row <- pre[pre$sirna == s & pre$test == G_TEST[[s]], ]
    stopifnot("the prespecified test for a row is not in the table" = nrow(row) == 1L)
    row$p_ranksum
  }, 0)
  stopifnot(all(g_p < 1e-5))

  ## The siRNA is the coloured word, as it is in E; the set it tests is named under it in black,
  ## so the colour cannot be read as a claim about the lipids themselves.
  strip <- stats::setNames(sprintf(
    "<span style='color:%s'>*%s*</span> siRNA<br>**%s**<br>*p* = %s",
    arm_colours[G_KEEP], G_KEEP, G_SET_WRAP[G_KEEP], g_p_text(g_p)), G_KEEP)

  med <- NULL
  if (medians) {
    med <- h |>
      dplyr::group_by(sirna, lipid_class, highlight, mark) |>
      dplyr::summarise(m = stats::median(t), n = dplyr::n(), .groups = "drop")
    hit <- unique(paste(fg$sirna, fg$lipid_class))
    med <- as.data.frame(med[paste(med$sirna, med$lipid_class) %in% hit & med$n >= 3L, ])
    med <- med[order(med$mark != "noted"), ]   # as for the points: the borrowed set underneath
    med$x0 <- centre_u[as.character(med$lipid_class)] - .42 * width_u[as.character(med$lipid_class)]
    med$x1 <- centre_u[as.character(med$lipid_class)] + .42 * width_u[as.character(med$lipid_class)]
  }
  band <- data.frame(xmin = centre_u - (width_u + G_GAP) / 2,
                     xmax = centre_u + (width_u + G_GAP) / 2)[seq(1, length(n_class), 2), ]

  p <- ggplot2::ggplot(h, ggplot2::aes(x, t))
  if (bands) p <- p + ggplot2::geom_rect(data = band, inherit.aes = FALSE,
    ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = "grey96", colour = NA)
  if (rules) p <- p + ggplot2::geom_vline(
    xintercept = utils::head(cumsum(width_u + G_GAP), -1) - G_GAP / 2,
    colour = "grey90", linewidth = msp_pt_to_linewidth(.2))
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey50") +
    ggplot2::geom_point(data = h[h$highlight == "Other", ], colour = G_BG, shape = 16,
                        size = bg_size, stroke = 0)
  if (medians) p <- p +
    ggplot2::geom_segment(data = med[med$highlight == "Other", ], inherit.aes = FALSE,
      ggplot2::aes(x = x0, xend = x1, y = m, yend = m), colour = "grey55",
      linewidth = msp_pt_to_linewidth(.55)) +
    ggplot2::geom_segment(data = med[med$mark != "Other", ], inherit.aes = FALSE,
      ggplot2::aes(x = x0, xend = x1, y = m, yend = m, colour = mark),
      linewidth = msp_pt_to_linewidth(1.3))
  p <- p +
    ggplot2::geom_point(data = fg, ggplot2::aes(colour = mark), shape = 16,
                        size = fg_size, stroke = 0) +
    ggplot2::facet_grid(sirna ~ ., labeller = ggplot2::as_labeller(strip)) +
    ggplot2::scale_colour_manual(values = g_marks, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, G_SPAN), breaks = unname(centre_u),
      labels = order_classes, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(labels = msp_minus) +
    ggplot2::labs(x = NULL, y = "**Knockdown** effect (t, siRNA \u2212 Neg2)") +
    msp_theme(8) + msp_markdown_titles("y") +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text.y = ggtext::element_markdown(size = 7, angle = 0, hjust = 0, halign = 0,
        lineheight = 1.2, margin = ggplot2::margin(0, 0, 0, 1.6, "mm")),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.ticks.x = if (ticks) ggplot2::element_line() else ggplot2::element_blank(),
      axis.ticks.length.x = ggplot2::unit(1.2, "pt"),
      panel.spacing.y = ggplot2::unit(2.4, "mm"))

  cat(sprintf(paste("G: %d points, %d in the three prespecified sets; widest %s %.0f units (%d",
                    "species), narrowest %s %.0f units (%d species); jitter seed %d\n"),
    nrow(h), nrow(fg), order_classes[which.max(width_u)], max(width_u), max(n_class),
    order_classes[which.min(width_u)], min(width_u), min(n_class), G_SEED))
  cat(sprintf("G rows: %s\n", paste(sprintf("%s (%s) -> %s, p = %s", G_KEEP,
    ifelse(arm_colours[G_KEEP] == FEMALE, "female-biased", "male-biased"), G_SET[G_KEEP],
    g_p_text(g_p)), collapse = "; ")))
  cat(sprintf("G marks: %s\n", paste(sprintf("%s %d", names(table(h$mark)),
    as.integer(table(h$mark))), collapse = "; ")))
  list(plot = p, width = width_pt, height = height_pt, points = h, medians = med, p = g_p)
}


## ---- the panels -------------------------------------------------------------

sclp_panels <- function(output) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  PT <- 25.4 / 72
  saved <- list()
  save_panel <- function(plot, letter, width_pt, height_pt) {
    stem <- file.path(output, paste0("Figure3", letter))
    manuscript_panel_graphics(plot, stem, width_pt * PT, height_pt * PT)
    saved[[letter]] <<- c(w = width_pt, h = height_pt)
    message(sprintf("Figure3%s  %.0f x %.0f pt", letter, width_pt, height_pt))
  }

  ## =====================================================================
  ## A - sphingolipid sex effect by inferred N-acyl length
  ## =====================================================================
  source("scripts/reports/cohort_panels_plasma.R")
  matched <- utils::read.csv(file.path(S01, "supplementary_tables",
    "TableS3b_human_plasma_lipidome_comparison.csv"), stringsAsFactors = FALSE)
  colors <- get_color_palette("gonadal")
  A <- plasma_sphingolipid_panel(matched,
    c(positive = colors[["Testes"]], negative = colors[["Ovaries"]], post_menopause = "#8c1c1c"))
  ## Minus signs on the y breaks, and Figure 3's type rather than Figure 1's. The producer sets
  ## this panel at base size 9, which was Figure 1's size when the panel was Figure 1K: 9 pt axis
  ## titles, 7.2 pt breaks, a 7.5 pt facet title. Every other panel of Figure 3 titles its axes at
  ## 8 pt and sets everything else at 7, so A is re-themed here rather than in its producer, which
  ## still draws the supplementary copy at its own size. At 8 pt the x title fits on one line, as
  ## it does in F, which plots the same axis; the assertion holds it inside the plotting area.
  ## Values, breaks, jitter seed and colours are the producer's and are untouched.
  A_W <- 180; A_H <- 209
  A_X_TITLE <- "N-acyl chain length (carbons)"
  pA <- A$plot +
    ggplot2::scale_y_continuous(n.breaks = 3, labels = msp_minus) +
    ggplot2::labs(x = A_X_TITLE) +
    msp_theme(8) +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7, colour = "black", lineheight = .95),
      panel.spacing = grid::unit(2, "mm"))
  stopifnot("Figure 3A's x title is wider than the panels it sits under" =
    msp_width_pt(A_X_TITLE, 8) < plotting_width_pt(pA, A_W, A_H))
  save_panel(pA, "A", A_W, A_H)

  ## =====================================================================
  ## B - enzyme survey by substrate group
  ## C - the same enzymes under male gonadectomy
  ## =====================================================================
  source("scripts/workflows/26_enzyme_panel.R")
  ep_tab <- ep_table(ep_fits())
  ep_ex <- ep_tab[ep_tab$expressed_hepatocytes, ]
  ep_points <- ep_ex[c("gene", "group", "sex_t", "sex_biased", "gdx_t")]
  ep_points$direction <- ifelse(ep_ex$sex_biased, paste0(ep_ex$direction, "-biased"), "not biased")
  stopifnot(nrow(ep_points) == 89L, sum(ep_points$sex_biased) == 26L)
  ep_colours <- c("female-biased" = FEMALE, "male-biased" = MALE, "not biased" = "grey68")

  ## The genes the knockdown panels follow, emphasised in B and C - and ONLY those. Sgms1 is a
  ## head-group enzyme and is not one of the 97 in this a priori panel (TableS15_enzyme_panel.csv
  ## lists Cers6, Elovl1 and Scd1 but no Sgms1), so B and C can emphasise three of the four. Adding
  ## it would change the panel, which is not a presentation change; its sex bias is carried by the
  ## colour of its gene name in E.
  panel_genes <- unique(ep_tab$gene)
  stopifnot("Sgms1 has appeared in the enzyme panel" = !("Sgms1" %in% panel_genes),
            all(c("Cers6", "Elovl1", "Scd1") %in% panel_genes))
  FOLLOWED <- intersect(names(ARMS_ORDER), panel_genes)
  cat(sprintf("B/C emphasise %s (of the arms %s); Sgms1 absent from the %d-enzyme panel\n",
              paste(FOLLOWED, collapse = ", "), paste(names(ARMS_ORDER), collapse = ", "),
              length(panel_genes)))
  face_of <- function(gene) ifelse(gene %in% FOLLOWED, "bold.italic", "italic")

  B <- enzyme_gonadal_panel(ep_points, ep_colours)
  b_points <- B$data$points
  b_points$face <- face_of(b_points$gene)
  ## The points are spread by a fixed jitter rather than by the producer's wider default: at this
  ## panel width +/- .24 of a group unit smears a group over 21 pt. The narrower panel does most
  ## of the work; the spread is also tightened to +/- .20, so a group is an 11 pt column. The
  ## y values are untouched - only plot_x is redrawn, under its own seed.
  B_JITTER <- .20
  B_SEED <- 515L
  stopifnot(all(abs(b_points$plot_x - as.integer(b_points$group)) <= .24 + 1e-9))
  b_points$plot_x <- as.integer(b_points$group) +
    withr::with_seed(B_SEED, stats::runif(nrow(b_points), -B_JITTER, B_JITTER))
  B$plot$data <- b_points     # the point layer inherits it; the names are placed below
  stopifnot(identical(class(B$plot$layers[[3]]$geom)[1], "GeomTextRepel"))
  B$plot$layers[[3]] <- NULL  # ggrepel out; the nine names are placed by measurement
  ## The group names are set at 45 degrees, the idiom G already uses on this page. Upright they
  ## needed a 41 pt pitch - the two longest wrapped lines measure 40.9 and 39.7 pt at 7 pt - which
  ## which would make B 261 pt wide. Angled, two lines each - the group counts are carried by the
  ## legend rather than the axis - the blocks are 2 line heights thick, so neighbours clear each
  ## other at a pitch of about 20 pt instead of 41. At 180 pt the pitch is 27.8 pt, and a SIXTH
  ## group would still have 23.2 pt: the scheme takes another column without a redesign.
  B_GROUPS <- c("De novo\nsynthesis", "Elongation\ncycle", "Desaturation\n",
                "Sphingoid base &\nN-acyl length", "Acyl-CoA\npool")
  stopifnot(length(B_GROUPS) == nrow(B$data$group_counts))
  b_labels <- B_GROUPS
  ## At 180 pt the three key words no longer fit on one 8 pt line, so the key is set at 7 pt,
  ## the house floor, with a 12 pt space between words.
  key_B <- key_line(c("Female-biased", "Male-biased", "BH q \u2265 0.05"),
                    c(FEMALE, MALE, hexof("grey68")), gap_pt = 12)
  pB_base <- B$plot +
    ggplot2::scale_colour_manual(values = ep_colours, breaks = names(ep_colours), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_len(nrow(B$data$group_counts)),
      labels = b_labels, expand = ggplot2::expansion(add = .42)) +
    ggplot2::scale_y_continuous(breaks = seq(-15, 10, by = 5),
      expand = ggplot2::expansion(mult = .12), labels = msp_minus) +
    ggplot2::labs(y = "**Hepatocyte** gonadal sex bias t<br>(male \u2212 female)", subtitle = key_B) +
    msp_markdown_titles("y") +
    ggplot2::theme(legend.position = "none",
      axis.text.x = ggplot2::element_text(size = 7, lineheight = .9, angle = 45, hjust = 1,
                                          vjust = 1),
      axis.ticks.x = ggplot2::element_blank(),
      plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5))

  ## The nine names, placed against all 89 markers.
  B_W <- 180; B_H <- 199
  B_DOT_R <- dot_r(1.4)
  geo_B <- panel_geometry(pB_base, B_W, B_H)
  b_obs <- data.frame(x = b_points$plot_x, y = b_points$sex_t, r = B_DOT_R)
  b_named <- b_points[b_points$label != "", ]
  b_named$x <- b_named$plot_x; b_named$y <- b_named$sex_t; b_named$own_r <- B_DOT_R
  stopifnot(nrow(b_named) == length(EP_NAMED))
  b_named <- place_labels(geo_B, b_named, hard = b_obs)
  stopifnot("a name in B sits on a marker or another name" =
              all(label_overlaps(geo_B, b_named, b_obs) == 0L))
  pB <- Reduce(`+`, label_layers(geo_B, b_named), pB_base)
  check_geometry(pB, geo_B, B_W, B_H, "placing B's names moved its panel")
  cat(sprintf("B names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt%s", b_named$label,
    b_named$cx - b_named$px, b_named$cy - b_named$py,
    ifelse(b_named$leader, " +leader", "")), collapse = "; ")))
  save_panel(pB, "B", B_W, B_H)

  ## C: every point and the fit are kept; the 26 labels come down to the nine EP_NAMED ones, of which
  ## the followed genes are bold italic. The lead gene also carries a black ring - with three bold
  ## names beside it, weight alone no longer says which one the rest of the figure is about.
  sb <- ep_points[ep_points$sex_biased, ]
  named <- sb[sb$gene %in% EP_NAMED, ]
  named$face <- face_of(named$gene)
  stopifnot(all(FOLLOWED %in% named$gene))
  lead_pt <- sb[sb$gene == LEAD, ]; stopifnot(nrow(lead_pt) == 1L)
  r <- stats::cor.test(sb$sex_t, sb$gdx_t, method = "pearson")
  subtitle_C <- sub("-", "\u2212", sprintf("Pearson r = %.2f, p = %.2g", r$estimate, r$p.value), fixed = TRUE)
  pC_base <- ggplot2::ggplot(sb, ggplot2::aes(sex_t, gdx_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1.35) +
    ggplot2::geom_point(data = lead_pt, ggplot2::aes(fill = direction), shape = 21,
                        size = 1.9, stroke = .45, colour = "black") +
    ggplot2::scale_fill_manual(values = ep_colours, guide = "none") +
    ggplot2::scale_colour_manual(values = ep_colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-10, 10, by = 5),
      expand = ggplot2::expansion(mult = .17), labels = msp_minus) +
    ggplot2::scale_y_continuous(n.breaks = 5, expand = ggplot2::expansion(mult = .17), labels = msp_minus) +
    ggplot2::labs(x = "**Hepatocyte** gonadal sex bias t<br>(male \u2212 female)",
      y = "**Male gonadectomy** t (GDX \u2212 sham)", subtitle = subtitle_C) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ## 7 pt, as B's subtitle and as every other statistic printed inside a panel on this page.
    ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 7, hjust = .5))

  ## The nine names, placed against all 26 markers and, where it can be managed, off the fit line.
  C_W <- 183; C_H <- 199
  C_DOT_R  <- dot_r(1.35)
  C_LEAD_R <- dot_r(1.9, .45)
  geo_C <- panel_geometry(pC_base, C_W, C_H)
  c_obs <- data.frame(x = sb$sex_t, y = sb$gdx_t,
                      r = ifelse(sb$gene == LEAD, C_LEAD_R, C_DOT_R))
  fit <- stats::lm(gdx_t ~ sex_t, data = sb)
  c_line <- data.frame(sex_t = seq(min(sb$sex_t), max(sb$sex_t), length.out = 200))
  c_line <- data.frame(x = c_line$sex_t, y = unname(stats::predict(fit, c_line)), r = 0.8)
  c_named <- named
  c_named$x <- c_named$sex_t; c_named$y <- c_named$gdx_t; c_named$label <- c_named$gene
  c_named$own_r <- ifelse(c_named$gene == LEAD, C_LEAD_R, C_DOT_R)
  stopifnot(nrow(c_named) == length(EP_NAMED))
  c_named <- place_labels(geo_C, c_named, hard = c_obs, soft = c_line)
  stopifnot("a name in C sits on a marker or another name" =
              all(label_overlaps(geo_C, c_named, c_obs) == 0L))
  pC <- Reduce(`+`, label_layers(geo_C, c_named), pC_base)
  check_geometry(pC, geo_C, C_W, C_H, "placing C's names moved its panel")
  cat(sprintf("C names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt%s", c_named$label,
    c_named$cx - c_named$px, c_named$cy - c_named$py,
    ifelse(c_named$leader, " +leader", "")), collapse = "; ")))
  save_panel(pC, "C", C_W, C_H)

  ## =====================================================================
  ## D - the knockdown design schematic, drawn by enzyme_knockdown_design_schematic.R
  ## E - knockdown efficiency of every arm the figure follows, in Figure 4E's idiom
  ## =====================================================================
  source("scripts/reports/cohort_panels_assay_reference.R")
  source("scripts/reports/cohort_panels_assay_transcripts.R")
  rna <- assay_csb_counts("data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv",
    "CSB334", c("Neg2", "Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1"))
  cpm <- t(t(rna$counts) / colSums(rna$counts)) * 1e6
  eff <- dplyr::bind_rows(lapply(names(ARMS_ORDER), function(gene) {
    row <- which(rna$gene == gene); stopifnot(length(row) == 1L)
    selected <- rna$metadata$condition %in% c("Neg2", ARMS_ORDER[[gene]])
    stopifnot(sum(selected) == 8L)
    values <- as.numeric(cpm[row, selected])
    data.frame(sample = colnames(rna$counts)[selected], facet = factor(gene, levels = names(ARMS_ORDER)),
      group = factor(ifelse(rna$metadata$condition[selected] == "Neg2", "Ctrl", "KD"),
                     levels = c("Ctrl", "KD")),
      cpm = values, scaled = values / max(values))
  }))
  eff_tests <- eff |>
    dplyr::group_by(facet) |>
    dplyr::summarise(p_value = stats::wilcox.test(scaled ~ group, exact = FALSE)$p.value, .groups = "drop") |>
    dplyr::mutate(label = sprintf("p = %.2f", p_value))
  ## Each gene's colour is the sign of its own hepatocyte gonadal logFC, read from the saved fit;
  ## G colours its rows from the same call, so the two panels cannot disagree about an arm.
  eff_colours <- arm_gonadal_colours(names(ARMS_ORDER), S02)
  cat(sprintf("E colours: %s\n", paste(names(eff_colours),
    sprintf("logFC %+.2f", attr(eff_colours, "logFC")), collapse = "; ")))
  ## The axis title carries the first-submission bold keyword, as B, C, F and G do on this page.
  E <- assay_scaled_box(eff, eff_tests, eff_colours, "**Target** expression<br>(max-normalised)",
                        81.5, 67.0, italic = TRUE)
  ## msp_box_format() sets the gene names at 8 pt; the rest of this page names genes at 7 pt.
  pE <- E$plot + msp_markdown_titles("y") + ggplot2::theme(
    strip.text = ggtext::element_markdown(size = 7, margin = ggplot2::margin(.5, 0, 0, 0, "mm")))
  save_panel(pE, "E", 231, 190)

  ## =====================================================================
  ## F - knockdown effect by chain length over the in vivo sex effect, in Figure 4H's idiom
  ## =====================================================================
  chain <- utils::read.csv(file.path(CS, "fcg_sex_effect_by_nacyl_chain.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(names(chain), c("C", "median_t", "n", "bias")), all(chain$n >= 3),
    identical(chain$bias, ifelse(chain$median_t > 0, "Male", "Female")))
  ## The guard c22_ceramide_chain_specificity.R keeps on this same series.
  stopifnot("A chain curve point of Figure 3F is off the axis" =
    all(chain$median_t[chain$C >= 15 & chain$C <= 27] > -18 &
        chain$median_t[chain$C >= 15 & chain$C <= 27] < 8))
  kd_chain <- utils::read.csv(file.path(CS, "knockdown_sex_effect_by_nacyl_chain.csv"), stringsAsFactors = FALSE)
  stopifnot(all(kd_chain$n >= 3))
  kd_other <- kd_chain[kd_chain$sirna != LEAD, ]
  kd_named <- kd_chain[kd_chain$sirna == LEAD, ]
  stopifnot(nrow(kd_other) + nrow(kd_named) == nrow(kd_chain), "Elovl3" %in% kd_other$sirna)
  G_X <- range(c(chain$C, kd_chain$C)); stopifnot(G_X[1] == 14, G_X[2] == 26)
  G_BRK <- seq(14, 26, 2)

  f_top <- ggplot(chain, aes(C, median_t)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_line(linewidth = 0.35, colour = "grey45") +
    geom_point(aes(colour = bias), shape = 16, size = 1.4) +
    scale_colour_manual(values = c(Male = MALE, Female = FEMALE), guide = "none") +
    annotate("text", x = 22, y = chain$median_t[chain$C == 22], label = "C22", colour = MALE,
             vjust = -0.9, size = msp_fs, family = manuscript_panel_font, fontface = "bold") +
    ## The key is written in B's words, so the page states its two colours the same way twice.
    annotate("text", x = 26, y = c(-14.2, -17.4), hjust = 1, size = msp_fs,
             family = manuscript_panel_font, label = c("Male-biased", "Female-biased"),
             colour = c(MALE, FEMALE)) +
    scale_x_continuous(limits = G_X, breaks = G_BRK) +
    scale_y_continuous(limits = c(-18, 8), breaks = c(-15, -10, -5, 0, 5), labels = sparse(c(-15, 0, 5))) +
    labs(x = NULL, y = "**Sex** effect in vivo<br>(median t)") +
    msp_theme() + msp_markdown_titles("y") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), plot.margin = margin(2, 2, 0.5, 2, "mm"))

  f_bot <- ggplot(kd_chain, aes(C, median_t)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey35") +
    geom_line(data = kd_other, aes(group = sirna), linewidth = 0.3, colour = "grey82") +
    geom_line(data = kd_named, aes(colour = sirna), linewidth = 0.45) +
    geom_point(data = kd_named, aes(colour = sirna), shape = 16, size = 1.4) +
    scale_colour_manual(values = stats::setNames(FEMALE, LEAD), guide = "none") +
    annotate("segment", x = 14.1, xend = 15.5, y = 15.0, yend = 15.0, colour = FEMALE, linewidth = 0.45) +
    annotate("text", x = 15.9, y = 15.0, hjust = 0, size = msp_fs, family = manuscript_panel_font,
             colour = FEMALE, fontface = "italic", label = LEAD) +
    scale_x_continuous(limits = G_X, breaks = G_BRK) +
    scale_y_continuous(limits = c(-15, 16.5), breaks = seq(-10, 10, 5), labels = sparse(c(-10, 0, 10))) +
    labs(x = "N-acyl chain length (carbons)", y = "**Knockdown** effect<br>(median t)") +
    msp_theme() + msp_markdown_titles("y") +
    theme(plot.margin = margin(0.5, 2, 2, 2, "mm"))
  save_panel(f_top / f_bot + plot_layout(heights = c(1.3, 1)), "F", 194, 220)


  ## =====================================================================
  ## G - knockdown effect by lipid class, across the full text width
  ## =====================================================================
  ## One marker size for every point: the background cloud and the marked sets are told apart by
  ## colour alone, and by the median rules drawn over them. The page is half its former height, so
  ## the rows are shorter and a single mid-sized marker reads better than the old .38 / 1.7 pair.
  G_DOT <- 0.9
  G <- build_G(S03, arm_colours = eff_colours, bands = FALSE, medians = TRUE, bg_size = G_DOT,
               fg_size = G_DOT, ticks = TRUE, rules = FALSE, width_pt = 577, height_pt = 148)
  save_panel(G$plot, "G", G$width, G$height)

  invisible(saved)
}

## ---- run --------------------------------------------------------------------

sclp_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: sphingolipid_chain_length_panels.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  sclp_panels(output)
}

if (sys.nframe() == 0L) sclp_run()
