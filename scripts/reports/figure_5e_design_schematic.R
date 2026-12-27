# Figure 5E: the same-section MALDI-MSI and RNA FISH workflow, drawn from the repository.
# It was Figure 5G until 28 December 2026, when the Xenium C9 images went to the supplement as Figure S13E
# and this schematic and the MALDI scatter rose into the left of the Xenium band (it was Figure 5D for part
# of that day). It is Figure 5E since the relettering of 28 December 2026, which put the Xenium pair under
# one letter D and gave the letters of Figure 5 the order the page is read in. Only the letter and the
# page's place on the artboard have ever changed; the drawing is the same, in the same coordinates.
#
#   Rscript scripts/reports/figure_5e_design_schematic.R                 # to results/figure_panels/Figure5/
#   Rscript scripts/reports/figure_5e_design_schematic.R --output=DIR    # to a scratch directory
#
# 4G was the last hand-made panel of Figure 4. It is a slide of sections, two instruments and the two
# zone read-outs, and a schematic made of boxes, dots, arrows and text is exactly what a script can draw,
# so the paper's hard rule applies to it like any other panel: derived from scripts and data here,
# written to results/figure_panels/, linked into Illustrator and never embedded. Nothing below is
# traced from the artwork except geometry.
#
#   the six dots         Experiment 4 of the MALDI-MSI upload, one tissue-microarray core per mouse,
#                        three mice per sex, read from data/maldi_msi/expt4/samples.csv
#   PP and PC            the two FISH zones every ion is summarised over, read from the same
#                        experiment's core_zone_means.csv rather than typed
#
# The six dots are drawn from the roster itself, one per core and coloured by that core's sex, so the
# drawing cannot show a section the delivery does not have.
#
# NO n IS PRINTED. A "6 cores, 3 mice per sex" line was written under the slide on 25 December 2026 and
# removed the same day: the artwork
# printed no n, and the n belongs in the Figure 5E legend, not on the artboard. The roster is still
# asserted to be six cores, one per mouse, three mice per sex in fig4g_sections() below, so a changed
# delivery fails here even though nothing in the panel says the number any more.
#
# GEOMETRY, measured from FCGL_Fig4.ai (24 December 2026). The artwork is a PDF whose page is the
# artboard, so the Illustrator positions are the page's own and every coordinate below is an artboard
# point, directly comparable with the .ai. Hard-coded coordinates are correct here, not a smell.
#
# TYPE SIZE, and why the panel does NOT grow. Every label in 4G is 7 pt, which is exactly the paper's
# floor (MSP_TEXT_PT is c(7, 9)), so unlike Figures 1I and 2H the schematic is drawn at the artwork's own
# size, the link page keeps the artwork's coordinates and it is placed at 100%.
#
# THE TWO INSTRUMENT PICTURES. Two stock drawings of machines sit on the chain, the MALDI source under
# "lipids" and the imager under "RNA". They used to be left out, on the assumption that they would keep
# showing through the transparent page from Illustrator. Compared with the hand-made version the
# exported panel was incomplete: the arrows pointed at nothing, because the moment the embedded group under the link is deleted the pictures
# go with it - exactly how Figure 4I lost its spectrometers the same night. Anything a panel needs has to
# be inside the panel, so both are drawn here now, at the positions measured off FCGL_Fig4.ai.
#
# The page stays TRANSPARENT all the same, so the panel letter G (x 12.16, y 466.56) and the 12 pt
# MALDI-MS IMAGING banner (x 49.68, y 475.21) - which heads the whole block G to J, not this panel - still
# show through from Illustrator. Both sit above this page, and they are the only manual parts left.
#
# WHAT IS STILL NOT TRACED. The slide is itself a raster in the artwork (470 x 172 px, rotated 90
# degrees into place). It is a plain shape, so it is drawn here in vector rather than pasted: a frosted
# label band over a clear body, the one rule between them and an outline, which prints as the raster does
# without carrying a picture of a slide around. Only the two machines, which no script or data here can
# produce, stay pictures.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_line_pt, msp_arrow_pt
# FEMALE, MALE and s10_circles(). Those schematics already carry the paper's two sex colours and
# a circle helper of the right weight, and that file guards its own run behind sys.nframe(), so it can be
# sourced rather than copied.
source("scripts/reports/pnpla3_and_lipid_treatment_design_schematics.R")

FIG4G_TEXT_PT <- 7              # every label in the panel, measured in FCGL_Fig4.ai
FIG4G_RULE_PT <- .4             # slide rule, arrow shaft and section outline, measured in FCGL_Fig4.ai
FIG4G_HEAD_PT <- 3.99           # arrowhead side, from the head corners in FCGL_Fig4.ai

# The link's rectangle on the FCGL_Fig4.ai artboard: left, top, width and height in points, width and
# height whole because cairo cuts a page down to whole points.
#
# This is the window on to the ARTWORK's coordinates, not the panel's place on Figure 5 today. The two were
# the same until 28 December 2026; since the panel moved up into the Xenium band they are not, and where the
# page goes is the Fig5E row of results/figure_panels/main_figure_layout.csv (36.1716, 286.9537). Keeping the
# window where the artwork drew it is what makes the move a placement and not a redrawing: every coordinate
# below still reads against the .ai, and the page this script writes is unchanged to the byte.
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

# The two machines, each where FCGL_Fig4.ai puts it. The positions are the placement matrices of the
# artwork's own rasters, converted to the artboard's top-left origin, so every number below can be read
# straight off the .ai: the MALDI source [16.1293 -0.0111 0.0197 28.6165 79.2595 259.8756] and the imager
# [17.3446 0 0 18.5296 121.6304 264.9135], with y = 792 - (f + d) for the top edge of a 792 pt page. The
# MALDI source's b and c are a rotation of 0.04 degrees, which is a slip of the hand on the artboard rather
# than anything meant; it is dropped and the picture is set square, which moves no corner by 0.02 pt.
# The artwork's own placements are kept: each picture sits a little left of the centre of the word
# over it, the MALDI source by 1.36 pt and the imager by 1.08 pt, and that is the layout, not an error to
# tidy. Both fall inside the existing 143 x 52 pt page, so the page does not change and the link updates
# in place.
#
# The pictures are the artwork's own pixels, not a re-render: the rasters were lifted out of the .ai's
# PDF image objects with their soft masks, so each is the source at its native resolution (the MALDI
# source 155 x 275, 692 dpi at the size used; the imager 322 x 344, 1337 dpi) rather than a screenshot of
# a screenshot. The imager is the slide scanner already tracked for Figure 5B's heading row - the same
# drawing, to the byte in RGB, and already keyed free of its white background - so it is used from there
# rather than copied into a second place. The MALDI source appears nowhere else and is new.
FIG4G_PICTURES <- local({
  size <- data.frame(
    step = c("lipids", "RNA"),
    file = c("data/artwork/instruments/fig4g_maldi_source.png",
      "data/RNA_FISH/gdx_csb177/artwork/slide_scanner.png"),
    x = c(79.260, 121.630), y = c(503.508, 508.557),
    width = c(16.129, 17.345), height = c(28.617, 18.530), stringsAsFactors = FALSE)
  stopifnot("A Figure 5E instrument picture is missing" = all(file.exists(size$file)))
  size
})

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
    "The Experiment 4 zone means still carry the columns Figure 5E reads" =
      all(c("zone_method", "core", "zone") %in% names(z)),
    "Figure 5E is drawn for the six Experiment 4 cores" =
      nrow(d) == 6L && !anyDuplicated(d$core),
    "Figure 5E is drawn for three mice of each sex" =
      identical(as.integer(table(factor(d$sex, names(sexes)))), c(3L, 3L)),
    "Figure 5E's cores are one per mouse" =
      all(grepl("one tissue-microarray core per mouse", d$mouse_note, fixed = TRUE)),
    "Figure 5E's cores are the cores the zone means were derived for" =
      setequal(z$core, d$core),
    "Figure 5E's read-outs are the two FISH zones of Experiment 4" =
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
    stopifnot("A Figure 5E column has more cores than the slide has places" =
      nrow(rows) == length(FIG4G_SECTION_Y))
    data.frame(core = rows$core, sex = sex, colour = rows$colour,
      x = FIG4G_SECTION_X[[sex]], y = FIG4G_SECTION_Y, stringsAsFactors = FALSE)
  }))
  readout <- c("PP lipids", "PC lipids")

  right <- FIG4G_PAGE[1L] + FIG4G_PAGE[3L]
  bottom <- FIG4G_PAGE[2L] + FIG4G_PAGE[4L]
  cap <- .716 * FIG4G_TEXT_PT
  stopifnot(
    "A Figure 5E section runs outside the slide" =
      all(dots$x - FIG4G_SECTION_R > FIG4G_SLIDE[["left"]] &
        dots$x + FIG4G_SECTION_R < FIG4G_SLIDE[["left"]] + FIG4G_SLIDE[["width"]]) &&
      all(dots$y - FIG4G_SECTION_R > FIG4G_FROST &
        dots$y + FIG4G_SECTION_R < FIG4G_SLIDE[["top"]] + FIG4G_SLIDE[["height"]]),
    "A Figure 5E step label runs into its neighbour" =
      all(diff(FIG4G_STEPS$x) > (msp_width_pt(FIG4G_STEPS$label, FIG4G_TEXT_PT)[-1L] +
        msp_width_pt(FIG4G_STEPS$label, FIG4G_TEXT_PT)[-nrow(FIG4G_STEPS)]) / 2),
    # Mirrors Figure 1I: the two read-out lines are set on one gap, and nothing else.
    "Figure 5E's read-out lines are not set on one gap" =
      length(unique(round(diff(FIG4G_READOUT_Y), 4L))) == 1L,
    "Figure 5E's text stays on its page" =
      FIG4G_SLIDE[["left"]] >= FIG4G_PAGE[1L] &&
      FIG4G_READOUT_X + max(msp_width_pt(readout, FIG4G_TEXT_PT)) <= right &&
      min(FIG4G_STEPS$baseline) - cap >= FIG4G_PAGE[2L],
    # The two machines are the one thing in the panel that cannot be recomputed, so the geometry they are
    # borrowed into is checked instead: each has to stay on the page, to stand between the arrow that ends
    # before it and the arrow that starts after it, and to hang below the word that names it.
    "A Figure 5E instrument picture is not on the step it belongs to" =
      identical(FIG4G_PICTURES$step, FIG4G_STEPS$label),
    "A Figure 5E instrument picture runs off its page" =
      all(FIG4G_PICTURES$x >= FIG4G_PAGE[1L] & FIG4G_PICTURES$x + FIG4G_PICTURES$width <= right &
        FIG4G_PICTURES$y >= FIG4G_PAGE[2L] & FIG4G_PICTURES$y + FIG4G_PICTURES$height <= bottom),
    "A Figure 5E instrument picture runs into an arrow" =
      all(FIG4G_PICTURES$x > FIG4G_ARROWS$xend[-nrow(FIG4G_ARROWS)] &
        FIG4G_PICTURES$x + FIG4G_PICTURES$width < FIG4G_ARROWS$x[-1L]),
    "A Figure 5E instrument picture runs into the word over it" =
      all(FIG4G_PICTURES$y - FIG4G_STEPS$baseline > 0),
    # A crop replaced by one of another shape would be stretched silently; the drawn box has to keep the
    # file's own aspect ratio, to a thousandth.
    "A Figure 5E instrument picture is drawn out of its own shape" =
      all(abs(FIG4G_PICTURES$width / FIG4G_PICTURES$height - vapply(FIG4G_PICTURES$file,
        function(f) {px <- dim(png::readPNG(f)); px[2L] / px[1L]}, numeric(1L))) < .001))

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
    list(msp_arrow_pt(FIG4G_ARROWS$x, FIG4G_ARROWS$y, FIG4G_ARROWS$xend, FIG4G_ARROWS$yend,
      FIG4G_RULE_PT, FIG4G_HEAD_PT)),
    # The two machines, each at the place FCGL_Fig4.ai gives it. They go in before the words so that a
    # label always reads over its picture rather than under it.
    lapply(seq_len(nrow(FIG4G_PICTURES)), function(i)
      msp_picture_pt(FIG4G_PICTURES$file[i], FIG4G_PICTURES$x[i], FIG4G_PICTURES$y[i],
        FIG4G_PICTURES$width[i], FIG4G_PICTURES$height[i])),
    # What each instrument measures, over the picture of it; and the two zone read-outs it ends in.
    list(msp_text_pt(FIG4G_STEPS$x, FIG4G_STEPS$baseline, FIG4G_STEPS$label, FIG4G_TEXT_PT),
      msp_text_pt(FIG4G_READOUT_X, FIG4G_READOUT_Y, readout, FIG4G_TEXT_PT, hjust = 0)))
  # Transparent, so the panel letter G and the MALDI-MS IMAGING banner, which stay in Illustrator
  # above this page, still show through the link.
  msp_artboard_panel(layers, list(sections = sections, dots = dots[c("core", "sex", "x", "y")]),
    FIG4G_PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fig4g_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_5e_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure5"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  sections <- fig4g_sections()
  panel <- fig4g_panel(sections)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure5E"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure5E  %.2f x %.2f mm (%g x %g pt), top left %g, %g in the artwork's coordinates",
    panel$width, panel$height, FIG4G_PAGE[3L], FIG4G_PAGE[4L], FIG4G_PAGE[1L], FIG4G_PAGE[2L]))
  print(sections)
  invisible(panel)
}

if (sys.nframe() == 0L) fig4g_run()
