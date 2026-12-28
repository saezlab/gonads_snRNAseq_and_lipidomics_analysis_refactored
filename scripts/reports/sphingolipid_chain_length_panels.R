# Figure 3, panels A and B, and Figure S7A: the N-acyl chain-length circuit of hepatic
# sphingolipids.
#
#   Rscript scripts/reports/sphingolipid_chain_length_panels.R                 # to results/figure_panels/
#   Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=DIR    # to a scratch directory
#
# The rest of Figure 3 is drawn elsewhere: panel C, the expression of the four arm genes in the two
# gonadal designs, by scripts/reports/arm_gene_expression_panel.R; panel D, the design schematic of
# the knockdown round the figure follows, by scripts/reports/enzyme_knockdown_design_schematic.R;
# and panels E, F and G, the three read-outs of that round, by
# scripts/reports/enzyme_knockdown_arm_grid.R.
#
# WHAT THE PANELS SAY.
#   Fig 3A    The gonadal sex effect on human plasma sphingolipids by inferred N-acyl chain length.
#   Fig 3B    The sex-biased chain-length and saturation enzymes under male gonadectomy against
#             that sex bias.
#   Fig S7A  The a priori panel of those enzymes, by substrate group, against the hepatocyte
#             gonadal sex bias; the enzymes the knockdown arms follow are set in bold. It stands
#             in the supplement beside the cell-type expression matrix of the same panel.
#
# ONE TYPE SIZE AND ONE KEY. The panels were drawn for other figures before these took them, so
# each arrived in its old figure's type. Every axis title is 8 pt with the first-submission bold
# keyword and everything else is 7 pt; Figure 3A, which came from Figure 1 at base size 9, is
# re-themed here rather than in its producer, which still draws the supplementary copy. Red and
# blue are the gonadal palette throughout and nothing else is coloured: in Figure 3A the sex the
# lipid is biased towards, in Figure 3B and Figure S7A the sex the gene is biased towards. The
# key is written as coloured words in Figure S7A.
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
S03 <- file.path(CUR, "03_gonadal_sex_biased_regulatory_circuitry")

FEMALE <- unname(GONADAL_COLORS[["Ovaries"]])
MALE   <- unname(GONADAL_COLORS[["Testes"]])
hexof <- function(name) toupper(grDevices::rgb(t(grDevices::col2rgb(name)), maxColorValue = 255))

## The siRNA arms the figure follows, named as the knockdown read-outs name them: the enzyme
## survey sets these genes in bold, so the panels agree on which enzymes the round tests. The arm ordered against Elovl3
## depletes Elovl1 and is reported as an Elovl1 knockdown.
ARMS_ORDER <- c(Cers6 = "Cers6", Elovl1 = "Elovl3", Sgms1 = "Sgms1", Scd1 = "Scd1")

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

## ---- the panels -------------------------------------------------------------

sclp_panels <- function(output, supp_output) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  dir.create(supp_output, recursive = TRUE, showWarnings = FALSE)
  PT <- 25.4 / 72
  saved <- list()
  ## `reference` is the panel's manuscript name, so a panel that moves between the figure and the
  ## supplement changes one string here and nothing else: the two directories are passed in.
  save_panel <- function(plot, reference, width_pt, height_pt) {
    directory <- if (startsWith(reference, "FigureS")) supp_output else output
    manuscript_panel_graphics(plot, file.path(directory, reference), width_pt * PT, height_pt * PT)
    saved[[reference]] <<- c(w = width_pt, h = height_pt)
    message(sprintf("%s  %.0f x %.0f pt", reference, width_pt, height_pt))
  }

  ## =====================================================================
  ## A - sphingolipid sex effect by inferred N-acyl length
  ## =====================================================================
  source("scripts/reports/cohort_panels_plasma.R")
  matched <- utils::read.csv(file.path(S01, "supplementary_tables",
    "TableS3b_human_plasma_lipidome_comparison.csv"), stringsAsFactors = FALSE)
  colors <- get_color_palette("gonadal")
  ## The marker size is passed in rather than raised in the producer, which still draws the
  ## supplementary copy of this panel at its own smaller size (James, 28 December 2026: "3a: make
  ## the points bigger").
  A_POINT <- 1.5
  A <- plasma_sphingolipid_panel(matched,
    c(positive = colors[["Testes"]], negative = colors[["Ovaries"]], post_menopause = "#8c1c1c"),
    point_size = A_POINT)
  ## Minus signs on the y breaks, and Figure 3's type rather than Figure 1's. The producer sets
  ## this panel at base size 9, which was Figure 1's size when the panel was Figure 1K: 9 pt axis
  ## titles, 7.2 pt breaks, a 7.5 pt facet title. Every other panel of Figure 3 titles its axes at
  ## 8 pt and sets everything else at 7, so A is re-themed here rather than in its producer, which
  ## still draws the supplementary copy at its own size. At 8 pt the x title fits on one line, as
  ## it does in Figure 3F, which plots the same axis; the assertion holds it inside the plotting area.
  ## Values, breaks, jitter seed and colours are the producer's and are untouched.
  A_W <- 166; A_H <- 209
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
  save_panel(pA, "Figure3A", A_W, A_H)

  ## =====================================================================
  ## Figure S7A - enzyme survey by substrate group
  ## Figure 3B    - the same enzymes under male gonadectomy
  ## =====================================================================
  source("scripts/workflows/26_enzyme_panel.R")
  ep_tab <- ep_table(ep_fits())
  ep_ex <- ep_tab[ep_tab$expressed_hepatocytes, ]
  ep_points <- ep_ex[c("gene", "group", "sex_t", "sex_biased", "gdx_t")]
  ep_points$direction <- ifelse(ep_ex$sex_biased, paste0(ep_ex$direction, "-biased"), "not biased")
  stopifnot(nrow(ep_points) == 89L, sum(ep_points$sex_biased) == 26L)
  ep_colours <- c("female-biased" = FEMALE, "male-biased" = MALE, "not biased" = "grey68")

  ## The genes the knockdown panels follow, emphasised in both scatters - and ONLY those. Sgms1 is
  ## a head-group enzyme and is not one of the 97 in this a priori panel (TableS15_enzyme_panel.csv
  ## lists Cers6, Elovl1 and Scd1 but no Sgms1), so they can emphasise three of the four. Adding it
  ## would change the panel, which is not a presentation change; its sex bias is carried by the
  ## colour of its gene name in the knockdown read-outs.
  panel_genes <- unique(ep_tab$gene)
  stopifnot("Sgms1 has appeared in the enzyme panel" = !("Sgms1" %in% panel_genes),
            all(c("Cers6", "Elovl1", "Scd1") %in% panel_genes))
  FOLLOWED <- intersect(names(ARMS_ORDER), panel_genes)
  cat(sprintf("S7A/3B emphasise %s (of the arms %s); Sgms1 absent from the %d-enzyme panel\n",
              paste(FOLLOWED, collapse = ", "), paste(names(ARMS_ORDER), collapse = ", "),
              length(panel_genes)))
  face_of <- function(gene) ifelse(gene %in% FOLLOWED, "bold.italic", "italic")

  ## James, 28 December 2026: "label a few more points". The extra names are Figure 3B's alone.
  ## Figure S7A draws all 89 expressed enzymes in a 180 pt page and its measured placement will not
  ## take a tenth name; Figure 3B draws only the 26 sex-biased ones in a 240 pt page, so it has the
  ## room. Every added name must be sex-biased, because 3B plots that half of the panel and asserts
  ## that it can name every gene on the list. They are the largest |t| of the 26 that were unnamed.
  B_EXTRA_NAMED <- c("Acss3", "Acnat2", "Cyb5a", "Oxsm", "Hsd17b12", "Sptlc1")
  B_NAMED <- c(EP_NAMED, B_EXTRA_NAMED)
  stopifnot("a name added to Figure 3B is not a sex-biased enzyme of the panel" =
              all(B_NAMED %in% ep_tab$gene[!is.na(ep_tab$sex_biased) & ep_tab$sex_biased]),
            "a name is listed twice for Figure 3B" = !anyDuplicated(B_NAMED))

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
  ## Draw order, not size: the markers are one layer, so ggplot draws them in the order of the
  ## layer's own data frame and a row further down covers a row above it. The unbiased majority is
  ## put first, so the grey cloud lies behind every coloured enzyme instead of over it.
  b_points <- b_points[order(b_points$direction != "not biased"), ]
  stopifnot("the grey enzymes are no longer drawn first in B" =
              !any(diff(b_points$direction != "not biased") < 0))
  B$plot$data <- b_points     # the point layer inherits it; the names are placed below
  stopifnot(identical(class(B$plot$layers[[3]]$geom)[1], "GeomTextRepel"))
  B$plot$layers[[3]] <- NULL  # ggrepel out; the names are placed by measurement
  ## The group names are set at 45 degrees. Upright they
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

  ## The names, placed against all 89 markers.
  B_W <- 180; B_H <- 199
  B_DOT_R <- dot_r(1.4)
  geo_B <- panel_geometry(pB_base, B_W, B_H)
  b_obs <- data.frame(x = b_points$plot_x, y = b_points$sex_t, r = B_DOT_R)
  b_named <- b_points[b_points$label != "", ]
  b_named$x <- b_named$plot_x; b_named$y <- b_named$sex_t; b_named$own_r <- B_DOT_R
  stopifnot(nrow(b_named) == length(EP_NAMED))
  b_named <- place_labels(geo_B, b_named, hard = b_obs)
  stopifnot("a name in Figure S7A sits on a marker or another name" =
              all(label_overlaps(geo_B, b_named, b_obs) == 0L))
  pB <- Reduce(`+`, label_layers(geo_B, b_named), pB_base)
  check_geometry(pB, geo_B, B_W, B_H, "placing Figure S7A's names moved its panel")
  cat(sprintf("S7A names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt%s", b_named$label,
    b_named$cx - b_named$px, b_named$cy - b_named$py,
    ifelse(b_named$leader, " +leader", "")), collapse = "; ")))
  save_panel(pB, "FigureS7A", B_W, B_H)

  ## C: every point and the fit are kept; the 26 labels come down to the EP_NAMED ones, of which the
  ## followed genes are bold italic. NO POINT CARRIES A BORDER. The lead gene used to be drawn a
  ## second time as a black-ringed marker, on the argument that with three bold names beside it
  ## weight alone did not say which gene the rest of the figure is about. James settled it on
  ## 28 December 2026 - "no black borders around points, like for Cers6" - and more plain names make
  ## that argument weaker rather than stronger, so the ring layer and the fill scale that served
  ## only it are gone.
  sb <- ep_points[ep_points$sex_biased, ]
  ## 28 December 2026: the gonadectomy axis reads **sham - GDX**, as Figure 1C and Figure S1D
  ## already do, so the relationship is drawn as the positive one it is - r = +0.86 where the
  ## panel used to print -0.86. Only the sign of the axis changes: every gene keeps its distance
  ## from zero, the fit keeps its slope magnitude, and the names keep their neighbours. Negated
  ## here, before `named` is cut from `sb`, so the two can never disagree.
  sb$gdx_t <- -sb$gdx_t
  named <- sb[sb$gene %in% B_NAMED, ]
  named$face <- face_of(named$gene)
  stopifnot(all(FOLLOWED %in% named$gene))
  r <- stats::cor.test(sb$sex_t, sb$gdx_t, method = "pearson")
  ## The flip is only a sign: a negative r here would mean the axis had been flipped twice, or not
  ## at all, and the panel would again say the opposite of Figures 1C and S1D.
  stopifnot("Figure 3B's gonadectomy axis no longer reads sham minus GDX" = r$estimate > 0)
  ## The p value is set as the Results text sets it, which is how Figure 3G sets its four
  ## (James, 28 December 2026: "show the pvalues with the same format as in the results text").
  ## One figure carries one convention, so this subtitle follows even though the request named 3F.
  subtitle_C <- sprintf("Pearson r = %s, %s",
    sub("-", "\u2212", sprintf("%.2f", r$estimate), fixed = TRUE),
    msp_p_markdown(r$p.value, bare_mantissa = TRUE))
  pC_base <- ggplot2::ggplot(sb, ggplot2::aes(sex_t, gdx_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1.35) +
    ggplot2::scale_colour_manual(values = ep_colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-10, 10, by = 5),
      expand = ggplot2::expansion(mult = .17), labels = msp_minus) +
    ggplot2::scale_y_continuous(n.breaks = 5, expand = ggplot2::expansion(mult = .17), labels = msp_minus) +
    ggplot2::labs(x = "**Hepatocyte** gonadal sex bias t<br>(male \u2212 female)",
      y = "**Male gonadectomy** t (sham \u2212 GDX)", subtitle = subtitle_C) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ## 7 pt, as the enzyme survey's subtitle and as every other statistic printed inside these panels.
    ggplot2::theme(plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5))

  ## The names, placed against all 26 markers and, where it can be managed, off the fit line.
  ## The page is wide because the design schematic beside it is a column: Figure 3's top row runs to
  ## the right ink edge every main figure shares, and this panel takes the width left between its two
  ## neighbours. The nine names are placed in the page's own points, so they take the extra width
  ## rather than being stretched into it.
  C_W <- 240; C_H <- 199
  C_DOT_R  <- dot_r(1.35)
  geo_C <- panel_geometry(pC_base, C_W, C_H)
  c_obs <- data.frame(x = sb$sex_t, y = sb$gdx_t, r = C_DOT_R)
  fit <- stats::lm(gdx_t ~ sex_t, data = sb)
  c_line <- data.frame(sex_t = seq(min(sb$sex_t), max(sb$sex_t), length.out = 200))
  c_line <- data.frame(x = c_line$sex_t, y = unname(stats::predict(fit, c_line)), r = 0.8)
  c_named <- named
  c_named$x <- c_named$sex_t; c_named$y <- c_named$gdx_t; c_named$label <- c_named$gene
  c_named$own_r <- C_DOT_R
  stopifnot(nrow(c_named) == length(B_NAMED))
  c_named <- place_labels(geo_C, c_named, hard = c_obs, soft = c_line)
  stopifnot("a name in Figure 3B sits on a marker or another name" =
              all(label_overlaps(geo_C, c_named, c_obs) == 0L))
  pC <- Reduce(`+`, label_layers(geo_C, c_named), pC_base)
  check_geometry(pC, geo_C, C_W, C_H, "placing Figure 3B's names moved its panel")
  cat(sprintf("3B names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt%s", c_named$label,
    c_named$cx - c_named$px, c_named$cy - c_named$py,
    ifelse(c_named$leader, " +leader", "")), collapse = "; ")))
  save_panel(pC, "Figure3B", C_W, C_H)

  invisible(saved)
}

## ---- run --------------------------------------------------------------------

## Two destinations, because the enzyme survey stands in the supplement while the other two panels
## stand in Figure 3. --output=DIR sends every panel to one scratch directory: the three stems are
## distinct, so nothing is overwritten there.
sclp_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: sphingolipid_chain_length_panels.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  supp <- if (length(args)) output else "results/figure_panels/FigureS7"
  sclp_panels(output, supp)
}

if (sys.nframe() == 0L) sclp_run()
