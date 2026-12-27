# Figure 3 knockdown block, candidate "matrix": every arm against every lipid class and every set.
#
#   Rscript scripts/reports/figure3_knockdown_block_matrix.R                 # to _candidates/
#   Rscript scripts/reports/figure3_knockdown_block_matrix.R --output=DIR    # to a scratch directory
#
# WHAT IT SHOWS. Five rows, one per siRNA arm, over twenty-two columns: the eighteen lipid classes
# the knockdown lipidomics measured, then the four prespecified sets. A cell is one marker whose
# area is the size of that arm's median knockdown t in that class or set, filled where the median
# is below zero and open where it is above. The cell where an arm meets the set it targets is drawn
# in the gonadal colour of the gene it depletes; every other cell is grey. The strip beside each row
# names the arm, the set it targets and that set's rank-sum p.
#
# WHY IT IS OFFERED. the class survey spends 576 x 148 pt on 2,217 markers of which 302 carry the argument,
# and at one marker size the background and the marked sets no longer separate. The same argument is
# a table: each arm moves its own set and leaves the other classes where they were. Read as a table
# it takes five rows, carries five arms rather than three and all four sets rather than three, and
# nothing is hidden behind anything else.
#
# WHAT IT GIVES UP. Every species. A cell is a median, so the reader cannot see the spread behind
# it, cannot tell a coherent shift of thirty species from a median dragged by a few, and the
# distribution-free test the p comes from is no longer visible as a distribution. Where the class survey
# over-draws, this under-draws.
#
# COLOUR. Red and blue stay the gonadal palette and are used only for the cells where an arm meets
# its own set. Direction is carried by fill and not by a second colour scale, so the page keeps the
# one two-colour key it has everywhere else.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/reports/cohort_panels_assay_reference.R")
source("scripts/reports/cohort_panels_assay_transcripts.R")
source("scripts/reports/figure3_knockdown_block_common.R")

FKM_GAP <- 1.6          # columns of empty space between the classes and the sets
FKM_REF_T <- 12         # the median the key's largest marker stands for
FKM_REF_PT <- 7.2       # that marker's diameter, in points; area is proportional to the median
FKM_RAISED <- "grey45"  # the outline of a class whose median moved up
FKM_LOWERED <- "grey35" # the fill of a class whose median moved down
FKM_SET_SHORT <- c("C16:0 N-acyl sphingolipid" = "C16:0 N-acyl",
                   "C24+ N-acyl sphingolipid" = "C24+ N-acyl",
                   "Sphingomyelin" = "Sphingomyelin",
                   "Glycerolipid with 16:1 or 18:1" = "16:1 or 18:1 glycerolipid")

fkm_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))

# A marker's ggplot size for a median t: area proportional to the size of the median.
fkm_marker <- function(median_t) FKM_REF_PT * sqrt(abs(median_t) / FKM_REF_T) / ggplot2::.pt

# The size key, drawn as markers rather than written as words because what it explains is an area.
# It is placed in the empty corner under the row strips, so it takes no height from the page.
fkm_key <- function() {
  shown <- c(2, 6, 12)
  marks <- data.frame(x = c(3.10, 4.30, 5.50, 0.25, 3.10), y = c(rep(2.4, 3), .9, .9),
                      size = fkm_marker(c(shown, 8, 8)),
                      fill = c(rep(FKM_LOWERED, 3), FKM_LOWERED, NA),
                      ink = c(rep(FKM_LOWERED, 3), FKM_LOWERED, FKM_RAISED))
  text <- data.frame(x = c(0, 3.40, 4.60, 5.85, 0.60, 3.45),
    y = c(2.4, rep(2.4, 3), .9, .9),
    label = c("Median |t|", as.character(shown), "lowered", "raised"),
    hjust = 0, vjust = .5)
  ggplot2::ggplot(marks, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(size = size, colour = ink, fill = fill), shape = 21,
                        stroke = msp_pt_to_linewidth(.45)) +
    ggplot2::geom_text(data = text, ggplot2::aes(x, y, label = label, hjust = hjust,
                                                 vjust = vjust),
      inherit.aes = FALSE, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_size_identity() + ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_cartesian(xlim = c(0, 9.3), ylim = c(0, 3.3), expand = FALSE) +
    ggplot2::theme_void(base_family = manuscript_panel_font) +
    ggplot2::theme(plot.margin = ggplot2::margin())
}

# The strip beside a row: the arm as a coloured word, then the set or sets it targets with their
# rank-sum p. An arm that targets no set says so, so an empty strip is never read as an omission.
fkm_strip <- function(arm, colour, own) {
  head <- sprintf("<span style='color:%s'>*%s*</span> siRNA", colour, arm)
  if (!nrow(own)) return(paste0(head, "<br>no prespecified set"))
  lines <- sprintf("%s, *p* = %s%s", FKM_SET_SHORT[own$set], fkm_p(own$p_ranksum),
                   ifelse(own$prespecified, "", "*"))
  paste(c(head, lines), collapse = "<br>")
}

fkm_panel <- function(width_pt = 576, height_pt = 196) {
  arms <- fkb_arms()
  effects <- fkb_effects()
  pre <- fkb_tests()
  classes <- attr(effects, "drawn_classes")

  ## The class cells: the median knockdown t of every species of that class in that arm.
  cells <- stats::aggregate(t ~ reported + lipid_class, effects, stats::median)
  names(cells)[names(cells) == "t"] <- "median_t"
  cells$column <- as.character(cells$lipid_class)
  cells$block <- "class"
  cells$own <- FALSE

  ## The set cells: the median the test table records, so a cell and the p beside it are one number.
  ## The C16:0 set is claimed by two targets and so appears twice in the test table; the set's
  ## median in an arm does not depend on which target claims it, and the duplicate is dropped after
  ## checking that the two rows agree.
  twice <- stats::aggregate(median_t_set ~ reported + set, pre,
                            function(v) diff(range(v)))
  stopifnot("two rows of one set in one arm disagree about its median" =
              max(twice$median_t_set) < 1e-9)
  sets <- pre[!duplicated(pre[c("reported", "set")]), ]
  own_cell <- unique(paste(pre$reported[pre$own], pre$set[pre$own]))
  sets <- data.frame(reported = sets$reported, column = sets$set, median_t = sets$median_t_set,
                     block = "set",
                     own = paste(sets$reported, sets$set) %in% own_cell,
                     stringsAsFactors = FALSE)
  d <- rbind(cells[c("reported", "column", "median_t", "block", "own")], sets)

  order_cols <- c(classes, names(FKM_SET_SHORT))
  stopifnot("the matrix would draw a column it cannot label" = setequal(d$column, order_cols),
            "the matrix is not every arm by every column" =
              nrow(d) == nlevels(arms$reported) * length(order_cols))
  x_of <- stats::setNames(c(seq_along(classes),
                            length(classes) + FKM_GAP + seq_along(FKM_SET_SHORT)), order_cols)
  d$x <- x_of[d$column]
  d$lowered <- d$median_t < 0
  colour_of <- stats::setNames(arms$colour, as.character(arms$reported))
  d$ink <- ifelse(d$own, colour_of[as.character(d$reported)],
                  ifelse(d$lowered, FKM_LOWERED, FKM_RAISED))
  d$fill <- ifelse(d$lowered, d$ink, NA_character_)
  d$y <- 1

  ## Marker area is the size of the median, so a cell twice the area is twice the shift. The scale
  ## is fixed to FKM_REF_T rather than to the largest cell, so the key reads in round numbers and a
  ## later data change cannot silently rescale every other marker.
  biggest <- max(abs(d$median_t))
  d$size <- fkm_marker(d$median_t)
  stopifnot("a matrix marker would be wider than its column" =
              max(d$size) * ggplot2::.pt < 10)

  strips <- vapply(seq_len(nrow(arms)), function(i) {
    arm <- as.character(arms$reported[i])
    own <- pre[pre$own & as.character(pre$reported) == arm, ]
    fkm_strip(arm, arms$colour[i], own[order(match(own$set, names(FKM_SET_SHORT))), ])
  }, "")
  names(strips) <- as.character(arms$reported)

  rule <- length(classes) + FKM_GAP / 2
  labels <- c(classes, unname(FKM_SET_SHORT))

  plot <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_vline(xintercept = rule, linewidth = msp_pt_to_linewidth(.2),
                        colour = "grey75") +
    ggplot2::geom_point(ggplot2::aes(size = size, colour = ink, fill = fill), shape = 21,
                        stroke = msp_pt_to_linewidth(.45)) +
    ggplot2::facet_grid(reported ~ ., labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(breaks = unname(x_of), labels = labels,
                                expand = ggplot2::expansion(add = .8)) +
    ggplot2::scale_y_continuous(breaks = NULL, expand = ggplot2::expansion(add = .62)) +
    ggplot2::labs(x = NULL, y = NULL) +
    msp_theme(8) +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text.y = ggtext::element_markdown(size = 7, angle = 0, hjust = 0, halign = 0,
        lineheight = 1.2, margin = ggplot2::margin(0, 0, 0, 1.6, "mm")),
      axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
      axis.ticks.length.x = grid::unit(1.2, "pt"),
      panel.spacing.y = grid::unit(0, "mm"))

  plot <- plot + patchwork::inset_element(fkm_key(), left = .775, bottom = 0, right = 1,
                                          top = .32, align_to = "full")

  cat(sprintf("matrix: %d arms x %d columns (%d classes, %d sets); largest median %.2f t\n",
              nlevels(arms$reported), length(order_cols), length(classes), length(FKM_SET_SHORT),
              biggest))
  cat(sprintf("matrix own cells: %s\n", paste(sprintf("%s/%s %.2f t, p = %s%s",
    pre$reported[pre$own], pre$set[pre$own], pre$median_t_set[pre$own],
    fkm_p(pre$p_ranksum[pre$own]),
    ifelse(pre$prespecified[pre$own], "", " (post hoc)")), collapse = "; ")))
  list(plot = plot, width = width_pt, height = height_pt, data = d)
}

## ---- run --------------------------------------------------------------------

fkm_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args)
  panel <- fkm_panel()
  fkb_save(panel$plot, output, "fig3dg_matrix", panel$width, panel$height)

  source("scripts/reports/enzyme_knockdown_design_schematic.R")
  arms <- fkb_arms()
  four <- arms[arms$reported != "Elovl6", ]
  four$reported <- droplevels(four$reported)
  block_h <- 10 + 220 + 18 + panel$height
  items <- list(
    list(plot = fkb_design_panel(), letter = "D", x = 0, y = 18, w = 118, h = 212),
    list(plot = fkb_efficiency_panel(four), letter = "E", x = 135, y = 34, w = 231, h = 190),
    list(plot = fkb_chain_panel(arms), letter = "F", x = 382, y = 10, w = 194, h = 220),
    list(plot = panel$plot, letter = "G", x = 0, y = 10 + 220 + 18,
         w = panel$width, h = panel$height))
  fkb_block(items, file.path(output, "fig3dg_matrix_block.pdf"), 576, block_h)
  message(sprintf("fig3dg_matrix_block  576 x %.0f pt", block_h))
  invisible(panel)
}

if (sys.nframe() == 0L) fkm_run()
