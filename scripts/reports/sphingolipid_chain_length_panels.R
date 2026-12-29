# Figure 1K, Figure 3, panels A, B and I, and Figure S7A: the N-acyl chain-length circuit of hepatic
# sphingolipids.
#
#   Rscript scripts/reports/sphingolipid_chain_length_panels.R                 # to results/figure_panels/
#   Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=DIR    # to a scratch directory
#
# The rest of Figure 3 is drawn elsewhere: panel C, the design schematic of the knockdown round the
# figure follows, by scripts/reports/enzyme_knockdown_design_schematic.R; and panels D, E and F, the
# three read-outs of that round, by scripts/reports/enzyme_knockdown_arm_grid.R.
#
# WHAT THE PANELS SAY.
#   Fig 1K    The gonadal sex effect on sphingolipids by N-acyl chain length, mouse liver over human
#             plasma on one chain-length axis.
#   Fig 3A    The gonadal sex effect on MOUSE LIVER sphingolipids by N-acyl chain length.
#   Fig 3I    The same measure in HUMAN PLASMA, closing the figure. Until 29 December 2026 the two
#             were one panel on a shared chain-length axis; Figure 3 now runs mouse data, then the
#             protein panels, then the human validation, so the halves stand in different rows and
#             are redrawn at their own page sizes.
#   Fig 3B    Every hepatocyte-expressed enzyme of the panel under male gonadectomy against its
#             Four Core Genotypes gonadal sex bias, the sex-biased ones coloured.
#   Fig S7A  The lipid-structure enzyme panel, by substrate group, against the hepatocyte
#             gonadal sex bias; the enzymes the knockdown arms follow are set in bold. It stands
#             in the supplement beside the cell-type expression matrix of the same panel.
#
# WHICH PANEL. Since 28 December 2026 both scatters draw the EXPANDED, Gene Ontology-defined
# lipid-structure panel of 366 genes (James: "we should be using the larger panel for everything...
# the figures reflect the latest best we could come up with irrespective of our priors"), of which
# 324 are expressed in hepatocytes and 97 are sex-biased. The 97-gene list the November 2026
# analysis used is still scored on every run of Workflow 26 and is marked in Table S15, but it is no
# longer what any figure draws.
#
# ONE TYPE SIZE AND ONE KEY. The panels were drawn for other figures before these took them, so
# each arrived in its old figure's type. Every axis title is 8 pt with the first-submission bold
# keyword and everything else is 7 pt; Figure 3A, which came from Figure 1 at base size 9, is
# re-themed here rather than in its producer, which still draws the supplementary copy. Red and
# blue are the gonadal palette throughout and nothing else is coloured: in Figures 3A and 3I the
# sex the lipid is biased towards, in Figure 3B and Figure S7A the sex the gene is biased
# towards. The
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
## survey sets these genes in bold, so the panels agree on which enzymes the round tests.
ARMS_ORDER <- c(Cers6 = "Cers6", Elovl1 = "Elovl1", Sgms1 = "Sgms1", Scd1 = "Scd1")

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
## `min_leader` (Figure 3B, 28 December 2026) demands that every accepted box stand at least that
## many points clear of its own marker's rim, which is what makes an UNCONDITIONAL leader line
## possible: a name that sits against its marker has no room for a segment to be drawn in.
place_labels <- function(geo, lab, hard, soft = NULL, min_leader = 0) {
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
        if (min_leader > 0) {
          bx <- min(max(lab$px[i], cx - lab$hw[i]), cx + lab$hw[i])
          by <- min(max(lab$py[i], cy - lab$hh[i]), cy + lab$hh[i])
          if (sqrt((bx - lab$px[i])^2 + (by - lab$py[i])^2) - lab$own_r[i] - LBL_CLEAR < min_leader)
            next
        }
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
  ## and only when the leader would be long enough to read as one rather than as a stray tick.
  ## Under `min_leader` every box was accepted with that much room, so every name gets its leader:
  ## James, 28 December 2026, "please always use a connector so its obvious which gene is which
  ## label (Elovl1 is not obvious)".
  lab$leader  <- if (min_leader > 0) rep(TRUE, nrow(lab)) else
    (d > lab$own_r + 2.5 | !unambiguous) & (d - lab$own_r - LBL_CLEAR) > 3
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

## The width of each line of a markdown axis title, in page points. The lines are split on <br> and
## a **bold** span inside a line is measured bold, so the number is the width the page will actually
## set rather than the whole string measured in one face.
msp_title_line_pt <- function(title, size = 8) {
  vapply(strsplit(title, "<br>", fixed = TRUE)[[1L]], function(line) {
    pieces <- strsplit(line, "**", fixed = TRUE)[[1L]]
    sum(vapply(seq_along(pieces), function(i) if (!nzchar(pieces[i])) 0 else
      msp_width_pt(pieces[i], size, if (i %% 2L == 0L) "bold" else "plain"), 0))
  }, 0, USE.NAMES = FALSE)
}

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

sclp_panels <- function(output, supp_output, figure1_output) {
  dir.create(figure1_output, recursive = TRUE, showWarnings = FALSE)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  dir.create(supp_output, recursive = TRUE, showWarnings = FALSE)
  PT <- 25.4 / 72
  saved <- list()
  ## `reference` is the panel's manuscript name, so a panel that moves between the figure and the
  ## supplement changes one string here and nothing else: the two directories are passed in.
  save_panel <- function(plot, reference, width_pt, height_pt) {
    directory <- if (startsWith(reference, "FigureS")) supp_output else
      if (startsWith(reference, "Figure1")) figure1_output else output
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
  ## it does in Figure 3E, which plots the same axis; the assertion holds it inside the plotting area.
  ## Values, breaks, jitter seed and colours are the producer's and are untouched.
  ##
  ## SPLIT IN TWO, 29 December 2026. Until then this was ONE panel carrying both facets, mouse
  ## liver stacked over human plasma on a shared chain-length axis. Figure 3 now runs in three
  ## rows - all the mouse data, then the two protein panels, then the human validation - so the
  ## two halves stand in different rows and cannot share an artboard any more. They are REDRAWN
  ## at their own page sizes, each with its own chain-length axis, not cropped or rescaled out of
  ## the old page: 3A is the mouse half at the head of row 1, 3I the human half at the foot of
  ## row 3, which is where the figure now ends.
  ##
  ## Both halves come from the same `A$plot`, so the species, the jitter seed, the colours and
  ## the facet titles are the producer's and are untouched; only the rows drawn change. The
  ## assertions below hold each half to the 70 matched compositions the whole panel carried.
  A_X_TITLE <- "N-acyl chain length (carbons)"
  ## Figure 1K: both species, at Figure 1's type (9 pt axis titles, 7 pt ticks, 7.5 pt headings, as
  ## 1J beside it) and at 1J's page height, so the two x axes stand level.
  K_W <- 166; K_H <- 208
  pK <- A$plot +
    ggplot2::scale_y_continuous(n.breaks = 3, labels = msp_minus) +
    ggplot2::labs(x = A_X_TITLE) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 7),
      axis.title.x = ggplot2::element_text(size = 9),
      plot.margin = ggplot2::margin(2, 2, 2, 1, "mm"))
  stopifnot("Figure 1K has lost one of the 70 matched compositions in a species" =
      identical(as.integer(table(pK$data$contrast)), c(70L, 70L)),
    "Figure 1K's x title is wider than the panels it sits under" =
      msp_width_pt(A_X_TITLE, 9) < plotting_width_pt(pK, K_W, K_H))
  save_panel(pK, "Figure1K", K_W, K_H)

  sphingolipid_half <- function(contrast_key, reference, width_pt, height_pt) {
    d <- A$plot$data
    stopifnot("the chain-length panel no longer carries the contrast this half draws" =
                contrast_key %in% levels(d$contrast))
    d <- d[d$contrast == contrast_key, , drop = FALSE]
    d$contrast <- droplevels(d$contrast)
    stopifnot("a half of the chain-length panel has lost one of the 70 matched compositions" =
                nrow(d) == 70L, nlevels(d$contrast) == 1L)
    p <- A$plot
    p$data <- d
    p <- p +
      ggplot2::scale_y_continuous(n.breaks = 3, labels = msp_minus) +
      ggplot2::labs(x = A_X_TITLE) +
      msp_theme(8) +
      ggplot2::theme(strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = 7, colour = "black", lineheight = .95),
        panel.spacing = grid::unit(2, "mm"))
    stopifnot("the chain-length x title is wider than the panel it sits under" =
      msp_width_pt(A_X_TITLE, 8) < plotting_width_pt(p, width_pt, height_pt))
    save_panel(p, reference, width_pt, height_pt)
    invisible(p)
  }
  ## 3A is 199 pt tall, not the 209 of the two-facet page, so it and Figure 3B stand on one
  ## height in row 1 and their letters sit on one baseline without either panel being moved.
  sphingolipid_half("mouse", "Figure3A", 166, 199)
  ## 3I takes the 250 pt height of the two protein panels beside it in row 3. That height was
  ## chosen so the last row fills the band under the knockdown row with equal white space above
  ## and below it, measured on ink: at 210 pt the figure left 88 pt of blank page at the foot
  ## against the 27 and 40 pt of Figures 1 and 2.
  sphingolipid_half("sex", "Figure3I", 171, 250)

  ## =====================================================================
  ## Figure S7A - enzyme survey by substrate group
  ## Figure 3B    - the same enzymes under male gonadectomy
  ## =====================================================================
  source("scripts/workflows/26_enzyme_panel.R")
  ## The EXPANDED, Gene Ontology-defined panel since 28 December 2026: 366 genes, of which 324 are
  ## expressed in hepatocytes and 97 are sex-biased in them.
  ep_tab <- ep_table(ep_fits(), "expanded")
  ep_ex <- ep_tab[ep_tab$expressed_hepatocytes, ]
  ep_points <- ep_ex[c("gene", "group", "sex_t", "sex_biased", "gdx_t")]
  ep_points$direction <- ifelse(ep_ex$sex_biased, paste0(ep_ex$direction, "-biased"), "not biased")
  stopifnot("the enzyme panel is no longer the expanded 366-gene list" = nrow(ep_tab) == 366L,
            nrow(ep_points) == 324L, sum(ep_points$sex_biased) == 97L)
  ep_colours <- c("female-biased" = FEMALE, "male-biased" = MALE, "not biased" = "grey68")

  ## The genes the knockdown panels follow, emphasised in both scatters - and ONLY those. All four
  ## are in the expanded panel and all four are sex-biased in hepatocytes on their own merits:
  ## Cers6 t = -9.46, Sgms1 -6.84 (group "Head group and backbone"), Elovl1 +5.31, Scd1 +2.78. Until
  ## 28 December 2026 the figures drew the 97-gene list, which held no head-group enzyme, so Sgms1
  ## could not be emphasised and its bias was carried only by the colour of its name in the knockdown
  ## read-outs. Sgms2 IS in the expanded panel and is NOT sex-biased (t = 0.17), so the two
  ## sphingomyelin synthases separate; the legend says so.
  panel_genes <- unique(ep_tab$gene)
  FOLLOWED <- intersect(names(ARMS_ORDER), panel_genes)
  stopifnot("an arm gene has left the enzyme panel" =
              setequal(FOLLOWED, c("Cers6", "Elovl1", "Sgms1", "Scd1")),
            "Sgms2 is no longer in the panel, so the legend's isoform contrast is unsupported" =
              "Sgms2" %in% panel_genes,
            "Sgms2 has become sex-biased, which the legend's isoform contrast denies" =
              !isTRUE(ep_tab$sex_biased[ep_tab$gene == "Sgms2"]))
  cat(sprintf("S7A/3B emphasise %s (of the arms %s) in the %d-enzyme panel\n",
              paste(FOLLOWED, collapse = ", "), paste(names(ARMS_ORDER), collapse = ", "),
              length(panel_genes)))
  face_of <- function(gene) ifelse(gene %in% FOLLOWED, "bold.italic", "italic")

  ## Figure 3B names the FOUR genes of interest and nothing else (James, 28 December 2026: "label
  ## fewer points overall... maybe even just the four genes of interest"). It draws 97 sex-biased
  ## markers where it used to draw 26, and a complete set of names cannot be placed clear of that
  ## many; four names with unconditional leaders is what the panel can carry and say unambiguously.
  ## This reverses the six extra names of earlier the same day (Acss3, Acnat2, Cyb5a, Oxsm,
  ## Hsd17b12, Sptlc1), which were added on "label a few more points" and are now withdrawn.
  B_NAMED <- c("Cers6", "Sgms1", "Elovl1", "Scd1")
  stopifnot("a name of Figure 3B is not a sex-biased enzyme of the panel" =
              all(B_NAMED %in% ep_tab$gene[!is.na(ep_tab$sex_biased) & ep_tab$sex_biased]),
            "a name is listed twice for Figure 3B" = !anyDuplicated(B_NAMED),
            "Figure 3B no longer names exactly the four genes the figure follows" =
              setequal(B_NAMED, FOLLOWED))

  B <- enzyme_gonadal_panel(ep_points, ep_colours)
  b_points <- B$data$points
  b_points$face <- face_of(b_points$gene)
  ## The points are spread by a fixed jitter rather than by the producer's default, so that the
  ## spread is set against THIS page's pitch and not the producer's. On 28 December 2026 the
  ## expanded panel took the largest group from 30-odd enzymes to 112, so the spread was widened
  ## from +/- .20 of a group unit to +/- .32: at the 25.9 pt pitch of the eight-column page that is
  ## a 16.6 pt column rather than a 10.4 pt one, which is what 112 markers of 2.5 pt radius need to
  ## be read as a cloud. Neighbouring columns still clear each other (.32 < .5). The y values are
  ## untouched - only plot_x is redrawn, under its own seed.
  B_JITTER <- .32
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
  ## other at a pitch of about 20 pt instead of 41. The 28 December 2026 switch to the expanded
  ## panel took the columns from five to eight, which is what the scheme was kept for: the page
  ## grows to B_W and the pitch is asserted below rather than assumed. The labels are the
  ## workflow's own (enzyme_groups in 26_enzyme_panel.R), so a ninth group would arrive here
  ## already wrapped instead of being typed in a second time.
  b_labels <- unname(ep_group_labels(ep_points))
  stopifnot("Figure S7A's axis has a label for every group of the panel, and no more" =
              length(b_labels) == nrow(B$data$group_counts))
  ## At 180 pt the three key words no longer fit on one 8 pt line, so the key is set at 7 pt,
  ## the house floor, with a 12 pt space between words.
  key_B <- key_line(c("Female-biased", "Male-biased", "BH q \u2265 0.05"),
                    c(FEMALE, MALE, hexof("grey68")), gap_pt = 12)
  B_Y_TITLE <- "**Four Core Genotypes**<br>gonadal sex bias (t-statistic)"
  pB_base <- B$plot +
    ggplot2::scale_colour_manual(values = ep_colours, breaks = names(ep_colours), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_len(nrow(B$data$group_counts)),
      labels = b_labels, expand = ggplot2::expansion(add = .42)) +
    ggplot2::scale_y_continuous(breaks = seq(-15, 10, by = 5),
      expand = ggplot2::expansion(mult = .12), labels = msp_minus) +
    ## Worded as Figure 3B's x axis is, and as Figures 1C and 2D word the same measure, so the three
    ## panels that carry this contrast agree: the cohort spelled out and bold, the measure after it.
    ggplot2::labs(y = B_Y_TITLE, subtitle = key_B) +
    msp_markdown_titles("y") +
    ggplot2::theme(legend.position = "none",
      axis.text.x = ggplot2::element_text(size = 7, lineheight = .9, angle = 45, hjust = 1,
                                          vjust = 1),
      axis.ticks.x = ggplot2::element_blank(),
      plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5))

  ## The names, placed against all 324 markers.
  ## The page grew from 180 to 248 pt on 28 December 2026, when the expanded panel took the axis
  ## from five columns to eight: at 180 pt eight columns would stand at a 17.4 pt pitch, under the
  ## ~20 pt two angled lines need to clear each other. S7A sits alone on its supplementary row, so
  ## the extra width costs no other panel anything.
  B_W <- 248; B_H <- 199
  B_PITCH_MIN <- 20
  B_DOT_R <- dot_r(1.4)
  geo_B <- panel_geometry(pB_base, B_W, B_H)
  stopifnot("Figure S7A's group columns are closer together than two angled lines can clear" =
              geo_B$w / nrow(B$data$group_counts) >= B_PITCH_MIN,
            "a line of Figure S7A's y axis title is longer than the plotting area beside it" =
              all(msp_title_line_pt(B_Y_TITLE) <= geo_B$h))
  cat(sprintf("S7A: %d groups at a %.2f pt pitch in a %g pt page\n",
              nrow(B$data$group_counts), geo_B$w / nrow(B$data$group_counts), B_W))
  b_obs <- data.frame(x = b_points$plot_x, y = b_points$sex_t, r = B_DOT_R)
  b_named <- b_points[b_points$label != "", ]
  b_named$x <- b_named$plot_x; b_named$y <- b_named$sex_t; b_named$own_r <- B_DOT_R
  stopifnot(nrow(b_named) == length(EP_NAMED))
  ## Every name carries a leader here too: at 324 markers a bare name is no more readable in the
  ## survey than it was in Figure 3B, and one figure keeps one convention.
  b_named <- place_labels(geo_B, b_named, hard = b_obs, min_leader = 3)
  stopifnot("a name in Figure S7A sits on a marker or another name" =
              all(label_overlaps(geo_B, b_named, b_obs) == 0L),
            "a name in Figure S7A carries no leader line" = all(b_named$leader))
  pB <- Reduce(`+`, label_layers(geo_B, b_named), pB_base)
  check_geometry(pB, geo_B, B_W, B_H, "placing Figure S7A's names moved its panel")
  cat(sprintf("S7A names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt%s", b_named$label,
    b_named$cx - b_named$px, b_named$cy - b_named$py,
    ifelse(b_named$leader, " +leader", "")), collapse = "; ")))
  save_panel(pB, "FigureS7A", B_W, B_H)

  ## C: THE WHOLE EXPRESSED PANEL, fit and all. Until 28 December 2026 this panel drew, and fitted,
  ## only the sex-biased enzymes. That conditions the fit on its own x axis - it keeps the genes with
  ## large |sex t| and drops those near zero - so the r it printed was inflated by the selection, and
  ## the selection was made on a result. James, 28 December 2026: "why are you computing the Pearson
  ## r for 3B on just 97 sex biased genes and not the full enzyme panel?" and, of the drawing,
  ## "showing all of the >200 genes in the lipid metabolism panel, with non-sex-biased ones in grey".
  ## So the panel now draws every expressed enzyme that has a gonadectomy fit and quotes the
  ## unconditioned r over exactly those points: the fit and the cloud are the same set, and a reader
  ## cannot take a subset fit for a description of the whole. The size of the selection effect, for
  ## the record: r = +0.62 over all of them, +0.80 over the sex-biased 97 alone, and +0.86 over the
  ## 26 sex-biased of the old 97-gene list, which is the value the first revision printed.
  ##
  ## Only the four followed genes are named, all four bold italic. NO POINT CARRIES A BORDER. The
  ## lead gene used to be drawn a second time as a black-ringed marker, on the argument that with
  ## three bold names beside it weight alone did not say which gene the rest of the figure is about.
  ## James settled it on 28 December 2026 - "no black borders around points, like for Cers6" - and
  ## more plain names make that argument weaker rather than stronger, so the ring layer and the fill
  ## scale that served only it are gone.
  ## Five of the 324 expressed enzymes fail filterByExpr in the smaller gonadectomy cohort and have
  ## no male-GDX t at all. They are dropped from the panel rather than drawn on a line they were
  ## never measured on; all five are non-biased, so no coloured gene leaves the cloud.
  sb <- ep_points[!is.na(ep_points$gdx_t), ]
  stopifnot("a sex-biased enzyme has no male-gonadectomy fit, so Figure 3B would lose a coloured point" =
              !any(is.na(ep_points$gdx_t) & ep_points$sex_biased),
            "Figure 3B no longer draws every expressed enzyme with a gonadectomy fit" =
              nrow(sb) == 319L && sum(sb$sex_biased) == 97L)
  ## 28 December 2026: the gonadectomy axis reads **sham - GDX**, as Figure 1C and Figure S1D
  ## already do, so the relationship is drawn as the positive one it is. Only the sign of the axis
  ## changes: every gene keeps its distance from zero, the fit keeps its slope magnitude, and the
  ## names keep their neighbours. Negated here, before `named` is cut from `sb`, so the two can
  ## never disagree.
  sb$gdx_t <- -sb$gdx_t
  ## Draw order, not size: the grey majority goes down first so that it lies behind every coloured
  ## enzyme instead of over it, exactly as Figure S7A orders its own cloud.
  sb <- sb[order(sb$direction != "not biased"), ]
  named <- sb[sb$gene %in% B_NAMED, ]
  named$face <- face_of(named$gene)
  stopifnot(all(FOLLOWED %in% named$gene))
  r <- stats::cor.test(sb$sex_t, sb$gdx_t, method = "pearson")
  r_biased <- stats::cor.test(sb$sex_t[sb$sex_biased], sb$gdx_t[sb$sex_biased], method = "pearson")
  ## The flip is only a sign: a negative r here would mean the axis had been flipped twice, or not
  ## at all, and the panel would again say the opposite of Figures 1C and S1D.
  stopifnot("Figure 3B's gonadectomy axis no longer reads sham minus GDX" = r$estimate > 0)
  cat(sprintf("3B: Pearson r %+.4f (p = %.3g) over all %d drawn enzymes; %+.4f (p = %.3g) over the %d sex-biased alone\n",
              r$estimate, r$p.value, nrow(sb), r_biased$estimate, r_biased$p.value, sum(sb$sex_biased)))
  ## The p value is set as the Results text sets it, which is how Figure 3F sets its four
  ## (James, 28 December 2026: "show the pvalues with the same format as in the results text").
  ## One figure carries one convention, so this subtitle follows even though the request named 3E.
  subtitle_C <- sprintf("Pearson r = %s, %s",
    sub("-", "\u2212", sprintf("%.2f", r$estimate), fixed = TRUE),
    msp_p_markdown(r$p.value, bare_mantissa = TRUE))
  ## The two axes are worded as Figures 1C and 2D word the same pair (James, 28 December 2026:
  ## "make clear in the X axis of 3B that it's FCG... like in 2D and 1C"): the COHORT is spelled out
  ## and carries the bold, and the measure follows it. Measured from the committed panels, 1C and 2D
  ## print "Four Core Genotypes / gonadal sex bias (t-statistic)" against "GDX gonadal sex bias
  ## (t-statistic, sham - GDX)" since the 28 December decision ("statistic, also in figures")
  ## was applied to the renderers, and "Male" is kept on the gonadectomy axis because that cohort
  ## is male-only. Bold on the cohort is what James's bold rule asks for - both axes are hepatocyte
  ## pseudobulk contrasts, so "Hepatocyte" never was the word that told them apart. The tissue is
  ## now the legend's to state. The widths are asserted below rather than eyeballed, because
  ## "Four Core Genotypes" is 81.79 pt where "Hepatocyte" was 44.47.
  C_POINT <- 1.0
  C_X_TITLE <- "**Four Core Genotypes**<br>gonadal sex bias (t-statistic)"
  C_Y_TITLE <- "**Male GDX** gonadal sex bias<br>(t-statistic, sham \u2212 GDX)"
  pC_base <- ggplot2::ggplot(sb, ggplot2::aes(sex_t, gdx_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .24, colour = "grey68") +
    ## The markers came down from 1.35 to C_POINT on 28 December 2026, when the panel went from 26
    ## points to 319: at 1.35 the cloud read as a band rather than as enzymes. The fit is drawn
    ## AFTER the points, so the reference line stands above the data as it does everywhere else in
    ## this paper, and it is fitted on every point drawn.
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = C_POINT) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = .35) +
    ggplot2::scale_colour_manual(values = ep_colours, breaks = names(ep_colours), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-10, 10, by = 5),
      expand = ggplot2::expansion(mult = .17), labels = msp_minus) +
    ggplot2::scale_y_continuous(n.breaks = 5, expand = ggplot2::expansion(mult = .17), labels = msp_minus) +
    ggplot2::labs(x = C_X_TITLE, y = C_Y_TITLE, subtitle = subtitle_C) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ## 7 pt, as the enzyme survey's subtitle and as every other statistic printed inside these panels.
    ggplot2::theme(plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5))

  ## The four names, placed against all 97 markers and, where it can be managed, off the fit line,
  ## each at least C_LEADER points clear of its own marker's rim so that EVERY one of them carries a
  ## leader line. The names are placed in the page's own points, so a change of page width re-places
  ## them rather than stretching them.
  ## 240 -> 196 pt on 29 December 2026 (James: "make 3B narrower"), so its plotting area is near square.
  C_W <- 196; C_H <- 199
  C_LEADER <- 3
  C_DOT_R  <- dot_r(C_POINT)
  geo_C <- panel_geometry(pC_base, C_W, C_H)
  ## Each axis title is two lines of markdown; a line must fit the side of the plotting area it is
  ## turned along - the x title against the width, the y title against the height.
  stopifnot("a line of Figure 3B's x axis title is wider than the plotting area it sits under" =
              all(msp_title_line_pt(C_X_TITLE) <= geo_C$w),
            "a line of Figure 3B's y axis title is longer than the plotting area it stands beside" =
              all(msp_title_line_pt(C_Y_TITLE) <= geo_C$h))
  cat(sprintf("3B axis titles: x %s pt of %.1f; y %s pt of %.1f\n",
              paste(sprintf("%.1f", msp_title_line_pt(C_X_TITLE)), collapse = "/"), geo_C$w,
              paste(sprintf("%.1f", msp_title_line_pt(C_Y_TITLE)), collapse = "/"), geo_C$h))
  c_obs <- data.frame(x = sb$sex_t, y = sb$gdx_t, r = C_DOT_R)
  fit <- stats::lm(gdx_t ~ sex_t, data = sb)
  c_line <- data.frame(sex_t = seq(min(sb$sex_t), max(sb$sex_t), length.out = 200))
  c_line <- data.frame(x = c_line$sex_t, y = unname(stats::predict(fit, c_line)), r = 0.8)
  c_named <- named
  c_named$x <- c_named$sex_t; c_named$y <- c_named$gdx_t; c_named$label <- c_named$gene
  c_named$own_r <- C_DOT_R
  stopifnot(nrow(c_named) == length(B_NAMED))
  c_named <- place_labels(geo_C, c_named, hard = c_obs, soft = c_line, min_leader = C_LEADER)
  stopifnot("a name in Figure 3B sits on a marker or another name" =
              all(label_overlaps(geo_C, c_named, c_obs) == 0L),
            "a name in Figure 3B carries no leader line" = all(c_named$leader))
  pC <- Reduce(`+`, label_layers(geo_C, c_named), pC_base)
  check_geometry(pC, geo_C, C_W, C_H, "placing Figure 3B's names moved its panel")
  cat(sprintf("3B names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt%s", c_named$label,
    c_named$cx - c_named$px, c_named$cy - c_named$py,
    ifelse(c_named$leader, " +leader", "")), collapse = "; ")))
  save_panel(pC, "Figure3B", C_W, C_H)

  invisible(saved)
}

## ---- run --------------------------------------------------------------------

## Three destinations: Figure 1K, the enzyme survey in the supplement, and the other three panels
## in Figure 3. --output=DIR sends every panel to one scratch directory: the five
## stems are distinct, so nothing is overwritten there.
sclp_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: sphingolipid_chain_length_panels.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  supp <- if (length(args)) output else "results/figure_panels/FigureS7"
  figure1 <- if (length(args)) output else "results/figure_panels/Figure1"
  sclp_panels(output, supp, figure1)
}

if (sys.nframe() == 0L) sclp_run()
