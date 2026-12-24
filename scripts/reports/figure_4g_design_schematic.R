# Figure 4G: the same-section MALDI-MSI and RNA FISH workflow, drawn from the repository.
#
#   Rscript scripts/reports/figure_4g_design_schematic.R                 # to results/figure_panels/Figure4/
#   Rscript scripts/reports/figure_4g_design_schematic.R --output=DIR    # to a scratch directory
#
# 4G was the last hand-made panel of Figure 4. It is a slide of sections, two instruments and the two
# zone read-outs, and a schematic made of boxes, dots, arrows and text is exactly what a script can draw,
# so the paper's hard rule applies to it like any other panel: derived from scripts and data here,
# written to results/figure_panels/, linked into Illustrator and never embedded (James, 23 December
# 2026). Nothing below is traced from the artwork except geometry.
#
#   6 cores, 3 mice per sex   Experiment 4 of the MALDI-MSI upload, one tissue-microarray core per mouse,
#                             read from data/maldi_msi/expt4/samples.csv
#   PP and PC                 the two FISH zones every ion is summarised over, read from the same
#                             experiment's core_zone_means.csv rather than typed
#
# The artwork printed no n at all: the slide carried six coloured sections and nothing said what they
# were. The six dots are now drawn from the roster itself, one per core and coloured by that core's sex,
# and the count is written under the slide.
#
# GEOMETRY, measured from FCGL_Fig4.ai (24 December 2026). The artwork is a PDF whose page is the
# artboard, so the Illustrator positions are the page's own and every coordinate below is an artboard
# point, directly comparable with the .ai. Hard-coded coordinates are correct here, not a smell.
#
# TYPE SIZE, and why the panel does NOT grow. Every label in 4G is 7 pt, which is exactly the paper's
# floor (MSP_TEXT_PT is c(7, 9)), so unlike Figures 1I and 2H the schematic is drawn at the artwork's own
# size, the link page keeps the artwork's coordinates and James places it at 100%.
#
# WHAT IS NOT DRAWN, and why. Two stock photographs of instruments sit on the chain, the MALDI source
# under "lipids" (x 80.32-94.72, y 503.96-531.32 on the artboard) and the imager under "RNA"
# (x 122.48-139.04, y 510.08-526.28). They are pictures of particular machines with no outline in this
# repository, and the repository's own LC-MS icon is neither of them, so they are left out and the page
# is TRANSPARENT: both pictures stay where they are in Illustrator and show through the link. They, the
# panel letter G and the MALDI-MS IMAGING banner - which is 12 pt and heads the whole block G to J, not
# this panel - are the only manual parts of Figure 4G.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_line_pt, msp_arrow_pt
# FEMALE, MALE and s10_circles(). Figure S10's schematics already carry the paper's two sex colours and
# a circle helper of the right weight, and that file guards its own run behind sys.nframe(), so it can be
# sourced rather than copied.
source("scripts/reports/figure_s10_design_schematics.R")

FIG4G_TEXT_PT <- 7              # every label in the panel, measured in FCGL_Fig4.ai
FIG4G_RULE_PT <- .4             # slide rule, arrow shaft and section outline, measured in FCGL_Fig4.ai
FIG4G_HEAD_PT <- 3.99           # arrowhead side, from the head corners in FCGL_Fig4.ai

# The link's rectangle on the FCGL_Fig4.ai artboard: left, top, width and height in points, width and
# height whole because cairo cuts a page down to whole points.
FIG4G_PAGE <- c(45.2, 490.9, 143, 52)

# The slide, its frosted band and the grid the sections sit on, in artboard points from FCGL_Fig4.ai.
FIG4G_SLIDE <- c(left = 47.211, top = 497.774, width = 12.642, height = 34.547)
FIG4G_FROST <- 507.42           # where the frosted band ends and the body begins
FIG4G_SLIDE_EDGE <- "#808c9b"
FIG4G_SLIDE_FROST <- "#b0bac8"
FIG4G_SLIDE_BODY <- "#d0d6df"
FIG4G_SECTION_X <- c(male = 51.575, female = 55.490)      # the artwork puts the male column on the left
FIG4G_SECTION_Y <- c(513.659, 517.507, 521.355)
FIG4G_SECTION_R <- 1.647

# The three arrows of the chain, all on one baseline, and the labels over the two instruments.
FIG4G_ARROWS <- data.frame(x = c(64.067, 105.032, 143.959), xend = c(74.618, 115.582, 154.510),
  y = 517.822, yend = 517.821)
FIG4G_STEPS <- data.frame(label = c("lipids", "RNA"), x = c(88.680, 131.380), baseline = 497.920,
  stringsAsFactors = FALSE)
FIG4G_READOUT_X <- 158.960
FIG4G_READOUT_Y <- c(514.970, 523.810)
FIG4G_COUNT <- c(x = 47.211, baseline = 539.000)          # the new line under the slide

## ---- the sections, and what must still be true of them ----------------------

# Experiment 4 of the MALDI-MSI upload: one tissue-microarray core per mouse, three mice per sex, all on
# one slide, each core measured for lipids by MALDI and then for Cyp2e1 and Cyp2f2 by RNA FISH on the
# same section. The zone names are taken from the derived means rather than typed, so a renamed zone
# fails here instead of being drawn as the wrong read-out.
fig4g_sections <- function(samples = "data/maldi_msi/expt4/samples.csv",
                           means = "data/maldi_msi/expt4/core_zone_means.csv") {
  d <- utils::read.csv(samples, colClasses = "character")
  msp_require(d, c("core", "sex", "mouse_note"), "core")
  # The means are one row per ion, core and zone, so no column of them is a key; the columns the panel
  # reads are required by name instead.
  z <- utils::read.csv(means, colClasses = "character")
  sexes <- c(Male = "male", Female = "female")
  stopifnot(
    "The Experiment 4 zone means still carry the columns Figure 4G reads" =
      all(c("zone_method", "core", "zone") %in% names(z)),
    "Figure 4G is drawn for the six Experiment 4 cores" =
      nrow(d) == 6L && !anyDuplicated(d$core),
    "Figure 4G is drawn for three mice of each sex" =
      identical(as.integer(table(factor(d$sex, names(sexes)))), c(3L, 3L)),
    "Figure 4G's cores are one per mouse" =
      all(grepl("one tissue-microarray core per mouse", d$mouse_note, fixed = TRUE)),
    "Figure 4G's cores are the cores the zone means were derived for" =
      setequal(z$core, d$core),
    "Figure 4G's read-outs are the two FISH zones of Experiment 4" =
      setequal(z$zone[z$zone_method == "fish_zone"], c("periportal", "pericentral")))
  sections <- data.frame(core = d$core, sex = unname(sexes[d$sex]), stringsAsFactors = FALSE)
  sections$colour <- c(female = FEMALE, male = MALE)[sections$sex]
  sections
}

## ---- the drawing ------------------------------------------------------------

fig4g_panel <- function(sections) {
  # One dot per core, down each sex's own column in roster order, so the drawing cannot show a section
  # the delivery does not have.
  dots <- do.call(rbind, lapply(names(FIG4G_SECTION_X), function(sex) {
    rows <- sections[sections$sex == sex, ]
    stopifnot("A Figure 4G column has more cores than the slide has places" =
      nrow(rows) == length(FIG4G_SECTION_Y))
    data.frame(core = rows$core, sex = sex, colour = rows$colour,
      x = FIG4G_SECTION_X[[sex]], y = FIG4G_SECTION_Y, stringsAsFactors = FALSE)
  }))
  count <- sprintf("%d cores, %d mice per sex", nrow(sections), nrow(sections) / 2L)
  readout <- c("PP lipids", "PC lipids")

  right <- FIG4G_PAGE[1L] + FIG4G_PAGE[3L]
  bottom <- FIG4G_PAGE[2L] + FIG4G_PAGE[4L]
  cap <- .716 * FIG4G_TEXT_PT
  stopifnot(
    "A Figure 4G section runs outside the slide" =
      all(dots$x - FIG4G_SECTION_R > FIG4G_SLIDE[["left"]] &
        dots$x + FIG4G_SECTION_R < FIG4G_SLIDE[["left"]] + FIG4G_SLIDE[["width"]]) &&
      all(dots$y - FIG4G_SECTION_R > FIG4G_FROST &
        dots$y + FIG4G_SECTION_R < FIG4G_SLIDE[["top"]] + FIG4G_SLIDE[["height"]]),
    "A Figure 4G step label runs into its neighbour" =
      all(diff(FIG4G_STEPS$x) > (msp_width_pt(FIG4G_STEPS$label, FIG4G_TEXT_PT)[-1L] +
        msp_width_pt(FIG4G_STEPS$label, FIG4G_TEXT_PT)[-nrow(FIG4G_STEPS)]) / 2),
    # Mirrors Figure 1I: the two read-out lines are set on one gap, and nothing else.
    "Figure 4G's read-out lines are not set on one gap" =
      length(unique(round(diff(FIG4G_READOUT_Y), 4L))) == 1L,
    "Figure 4G's text stays on its page" =
      FIG4G_SLIDE[["left"]] >= FIG4G_PAGE[1L] &&
      FIG4G_READOUT_X + max(msp_width_pt(readout, FIG4G_TEXT_PT)) <= right &&
      FIG4G_COUNT[["x"]] + msp_width_pt(count, FIG4G_TEXT_PT) <= right &&
      min(FIG4G_STEPS$baseline) - cap >= FIG4G_PAGE[2L] &&
      FIG4G_COUNT[["baseline"]] + .212 * FIG4G_TEXT_PT <= bottom,
    "Figure 4G's count line runs into the slide" =
      FIG4G_COUNT[["baseline"]] - cap > FIG4G_SLIDE[["top"]] + FIG4G_SLIDE[["height"]])

  slide_bottom <- FIG4G_SLIDE[["top"]] + FIG4G_SLIDE[["height"]]
  slide_right <- FIG4G_SLIDE[["left"]] + FIG4G_SLIDE[["width"]]
  band <- function(top, bottom, fill) ggplot2::annotate("rect", xmin = FIG4G_SLIDE[["left"]],
    xmax = slide_right, ymin = top, ymax = bottom, fill = fill, colour = NA)

  layers <- c(
    # The slide: a frosted label band over a clear body, the one rule between them, and the outline last
    # so that it draws over both fills at its measured weight.
    list(band(FIG4G_SLIDE[["top"]], FIG4G_FROST, FIG4G_SLIDE_FROST),
      band(FIG4G_FROST, slide_bottom, FIG4G_SLIDE_BODY),
      msp_line_pt(FIG4G_SLIDE[["left"]], FIG4G_FROST, slide_right, FIG4G_FROST, FIG4G_RULE_PT,
        colour = FIG4G_SLIDE_EDGE),
      s10_rect(FIG4G_SLIDE[["left"]], FIG4G_SLIDE[["top"]], FIG4G_SLIDE[["width"]],
        FIG4G_SLIDE[["height"]], colour = FIG4G_SLIDE_EDGE, line = FIG4G_RULE_PT)),
    # One section per core, coloured by the sex of the mouse it came from.
    lapply(seq_len(nrow(dots)), function(i)
      s10_circles(dots$x[i], dots$y[i], FIG4G_SECTION_R, fill = dots$colour[i], colour = NA, line = 0)),
    list(msp_text_pt(FIG4G_COUNT[["x"]], FIG4G_COUNT[["baseline"]], count, FIG4G_TEXT_PT, hjust = 0)),
    list(msp_arrow_pt(FIG4G_ARROWS$x, FIG4G_ARROWS$y, FIG4G_ARROWS$xend, FIG4G_ARROWS$yend,
      FIG4G_RULE_PT, FIG4G_HEAD_PT)),
    # What each instrument measures, over the picture of it; and the two zone read-outs it ends in.
    list(msp_text_pt(FIG4G_STEPS$x, FIG4G_STEPS$baseline, FIG4G_STEPS$label, FIG4G_TEXT_PT),
      msp_text_pt(FIG4G_READOUT_X, FIG4G_READOUT_Y, readout, FIG4G_TEXT_PT, hjust = 0)))
  # Transparent, so the two instrument photographs of the artwork keep showing through the link.
  msp_artboard_panel(layers, list(sections = sections, dots = dots[c("core", "sex", "x", "y")]),
    FIG4G_PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fig4g_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_4g_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure4"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  sections <- fig4g_sections()
  panel <- fig4g_panel(sections)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure4G"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure4G  %.2f x %.2f mm (%g x %g pt), top left %g, %g on the artboard",
    panel$width, panel$height, FIG4G_PAGE[3L], FIG4G_PAGE[4L], FIG4G_PAGE[1L], FIG4G_PAGE[2L]))
  print(sections)
  invisible(panel)
}

if (sys.nframe() == 0L) fig4g_run()
