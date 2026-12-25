# Figure 6A: study design of the chronic Western diet cohort (diet-by-sex grid and the two assays).
#
#   Rscript scripts/reports/cf453_study_design_panel.R --output=FRESH_DIRECTORY
#
# Colour shows sex only. Diet is shown by the livers and by the open (SD) and filled (WD) circles of 6G to 6K, because
# light and dark red and blue already mean periportal and pericentral. Two liver features follow the mouse data:
#   size      length scales with the cube root of the mean liver weight, so drawn volume scales with weight
#   droplets  number scales with the mean macrovesicular steatosis score (0 on SD in both sexes)
# Droplet positions are random and carry no information. The liver and the instrument are redrawn from the icons in Figure 1A;
# their outlines moved to scripts/reports/study_design_icons.R on 24 December 2026, when Figures 1A, 2A and 2E came to need them too.
# The two arrows into the assays were doubled in length on 2026-12-20 (arms -7.4 to -16.4 rather than -7.4 to -11.9);
# the instrument, the UMAP and their labels moved down by the same 4.5 mm and the panel grew from 70.5 to 75 mm tall,
# so every other gap and every drawn size is unchanged.
# The UMAP is the real embedding of the 345,861 reprocessed nuclei, drawn here from
# data/cohorts/cf453/reprocessed/{umap_coordinates.csv.gz, nuclei.csv.gz} - the same two files Figure S26A uses.
# Hepatocytes are black and every other cell type one grey, so the thumbnail says which nuclei the rest of Figure 6
# goes on to use. It replaced the hand-drawn icon (data/cohorts/cf453/artwork/umap_icon.png) on 2026-12-20; the icon
# is kept only so the panel can still be drawn if the coordinate export is ever absent.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/study_design_icons.R")   # sdp_shapes, sdp_smooth, sdp_instrument

sdp_droplets_per_point <- 16

# FCGL_Fig6.ai placed this panel at 80.2%, the only panel of the paper not linked at 100%. Every text
# run in it is 7 pt, so it printed at 5.6 pt - under the 7 pt floor the rest of the paper keeps, and the
# smallest type in the manuscript. The type system assumes 100% (MSP_TEXT_PT in
# scripts/reports/manuscript_panel_io.R: "Panels are placed at 100% in Illustrator, so the panel's own
# point sizes are the printed ones"), so the page is drawn at 80.2% of its old size instead and the type
# is left at 7 pt. Linked at 100% the panel then prints at exactly the size it does today, with its
# labels at 7 pt. theme_void() has no plot margin, so the drawing fills the page and scales with it
# exactly. Set sdp_link_scale to 1 to restore the 36 x 75 mm page.
sdp_link_scale <- .802
# The cohort heading. James, 24 December 2026: "please add a label at the top of 6A, analogous to the
# Four Core Genotypes in 1A, 'Western diet'". FCGL_Fig1.ai sets that one in 9 pt Arial bold, left
# aligned over its grid. The old drawing left 2.3 mm of design space above the SD and WD row and a
# 9 pt line needs 9 / sdp_link_scale = 11.2 pt of it, so the page grows by sdp_title_mm at the top
# rather than the heading being squeezed in. The width, the drawing and every position in it are
# unchanged, so the panel grows upwards only - but the link still has to be moved up by
# sdp_title_mm * sdp_link_scale = 3.2 mm (9.1 pt) in Illustrator, or the artwork shifts down.
#
# On 25 December 2026 the heading became the whole comparison and the SD and WD column labels went:
# James, "6A: Write Standard diet (SD) vs. Western Diet (SD), with the Standard and Western in bold"
# (the second (SD) a slip of the keyboard for (WD), which is what is drawn), and "you can delete the
# SD and WD already there, and move the new text up a bit to create a gap". The band those labels
# occupied is what makes room for the second line, so the page is exactly the size it was.
#
# The size dropped from 9 pt to 7 pt, because the sentence has to fit the narrowest page in the paper
# and be centred on the grid, which is not centred on the page (see sdp_plot). Set in one line it
# measures 169.4 pt at 9 pt and 131.7 pt at 7 pt against a page 81 pt wide, so it is broken after
# "vs."; its longer line is then 91.0 pt at 9 pt, 80.9 pt at 8 pt, 75.8 pt at 7.5 pt and 70.8 pt at
# 7 pt, and a line centred on the grid can be no wider than 2 * (37 - 20.5) * 2.25 = 74.2 pt. Only
# 7 pt clears that, and it clears it by 1.7 pt a side. So Figure 1A's "Four Core Genotypes" and this
# heading now differ in size as well as in alignment - 1A's is three words at 9 pt flush left over a
# wider grid, this one a whole sentence at the paper's 7 pt floor centred over the narrowest panel in
# it - and they are no longer the same type. 7 pt is the panel's body size as well, so the heading is
# told apart by its two bold words, its position and the gap below it rather than by being larger.
sdp_title_mm <- 4
sdp_title_pt <- 7
# Baseline of the lower heading line above the top of the grid, and baseline to baseline of the two
# lines, in drawing units (1 unit = 2.25 pt, see sdp_pt_per_unit). 3.5 sets the lines 7.9 pt apart.
# The block first sat at 1.5, centred in its band with 2.0 pt of air above it and 2.0 pt below; it was
# raised by .55 units (1.24 pt) on 25 December 2026 (James: "6a looks good but can you pls slightly
# move the heading up"), which opens the gap over the boxes to 3.2 pt and leaves .85 pt above the
# upper line's ascenders inside the drawing. That is the tighter of the two margins, but the drawing
# is 36 x 79 units in a device of 81 x 179 pt and coord_fixed() fits it at 2.25 pt a unit, so there
# are 177.75 pt of drawing centred in 179 pt of page: .62 pt of the page lies above the top of the
# drawing as well, and the ascenders end 1.47 pt from the paper. The stopifnot below holds the
# heading to the drawing, which is the conservative of the two edges.
sdp_title_base <- 2.05
sdp_title_lead <- 3.5
# The drawn ranges, used both by coord_fixed() and by the heading's own arithmetic below.
sdp_xlim <- c(1, 37)
sdp_ylim <- c(-40.8, 38.2)
sdp_page_mm <- c(width = 36, height = 75 + sdp_title_mm) * sdp_link_scale

# Points of page per drawing unit - needed to lay the heading out in real Arial widths, and not the
# obvious 36 mm / 36 units. Two things stand between the asked-for page and the drawn one. R's PDF
# devices truncate the page to whole points, so the 28.872 x 63.358 mm asked for here (81.84 x 179.60 pt)
# is drawn on a device of exactly 81 x 179 pt. coord_fixed() then fits the 36 x 79 units into that at
# one scale for both axes, the smaller of 81/36 = 2.25 and 179/79 = 2.266, so a unit is 2.25 pt and the
# drawing is centred in the 1.25 pt of height left over. Measuring the heading against 81.84/36 = 2.273
# instead would understate every line by 1%, which at this width is more than its whole margin.
sdp_pt_per_unit <- min(floor(sdp_page_mm[["width"]] / 25.4 * 72) / diff(sdp_xlim),
                       floor(sdp_page_mm[["height"]] / 25.4 * 72) / diff(sdp_ylim))

sdp_inside <- function(x, y, shape) {
  n <- nrow(shape); j <- c(n, seq_len(n - 1L))
  crosses <- (shape$y > y) != (shape$y[j] > y) & x < (shape$x[j] - shape$x) * (y - shape$y) / (shape$y[j] - shape$y) + shape$x
  sum(crosses, na.rm = TRUE) %% 2L == 1L
}

# Droplets of mixed size that stay inside the lobes and do not overlap.
sdp_droplets <- function(n, lobes, seed) {
  set.seed(seed)
  kept <- data.frame(x = numeric(), y = numeric(), r = numeric())
  radii <- sort(rep_len(c(.045, .034, .026, .02), n), decreasing = TRUE)
  ring <- seq(0, 2 * pi, length.out = 13L)
  for (r in radii) for (attempt in seq_len(5000L)) {
    x <- stats::runif(1L, -.5, .5); y <- stats::runif(1L, -.35, .35)
    fits <- any(vapply(lobes, function(l) all(mapply(sdp_inside, x + 1.5 * r * cos(ring), y + 1.5 * r * sin(ring), MoreArgs = list(shape = l))), logical(1L)))
    if (fits && all(sqrt((kept$x - x)^2 + (kept$y - y)^2) > kept$r + r + .018)) { kept <- rbind(kept, data.frame(x, y, r)); break }
  }
  stopifnot(nrow(kept) == n)
  kept
}

sdp_groups <- function(path) {
  d <- utils::read.csv(path, check.names = FALSE)
  d$weight <- suppressWarnings(as.numeric(d[["Liver absolute weight (g)"]]))
  d$steatosis <- d[["Macrovesicular steatosis (score)"]]
  groups <- c("Female-SD", "Female-WD", "Male-SD", "Male-WD")
  stopifnot(setequal(d$Group, groups), table(d$Group) == 7L, sum(is.na(d$weight)) == 1L, !anyNA(d$steatosis))
  mean_of <- function(v) as.numeric(tapply(v, factor(d$Group, groups), mean, na.rm = TRUE))
  g <- data.frame(group = groups, sex = sub("-.*", "", groups), diet = sub(".*-", "", groups), mice = 7L,
    liver_weight_g = mean_of(d$weight), macrovesicular_steatosis = mean_of(d$steatosis))
  g$length <- (g$liver_weight_g / max(g$liver_weight_g))^(1 / 3)
  g$droplets <- round(sdp_droplets_per_point * g$macrovesicular_steatosis)
  g
}

sdp_plot <- function(g, umap) {
  colours <- stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("Female", "Male"))
  shade <- function(colour) grDevices::colorRampPalette(c(colour, "black"))(100L)[18L]
  # Positions in mm of the 36 x 75 mm design, drawn at sdp_link_scale of that size (see above), so the
  # 7 pt labels take 1/sdp_link_scale as much room against the artwork as they did. The only labels of
  # the grid are Female and Male (James, 24 December 2026: less text in the upper half; 25 December:
  # the SD and WD column heads deleted); the two diets are named in the heading, left to right as the
  # columns stand, and the duration (8 months) and the n are in the legend. The boxes are square in the space
  # this leaves.
  left <- 5.5; box <- 14.6; high <- 14.6; gap <- .8; drop <- 3.9
  g$cx <- left + box / 2 + (g$diet == "WD") * (box + gap)
  g$cy <- high / 2 + (g$sex == "Female") * (high + gap)
  shapes <- lapply(sdp_shapes, sdp_smooth)
  top <- 2 * high + gap
  heads <- unique(g[c("diet", "cx")])
  # sdp_ylim is written out above so that the heading can be measured against the page before the plot
  # is built; it has to stay the range the drawing itself asks for.
  stopifnot("sdp_ylim no longer matches Figure 6A's drawing" =
    isTRUE(all.equal(sdp_ylim, c(-36.9 - drop, top + 4.2 + sdp_title_mm))))
  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = g, ggplot2::aes(xmin = cx - box / 2, xmax = cx + box / 2, ymin = cy - high / 2, ymax = cy + high / 2),
      fill = "white", colour = "black", linewidth = .2)
  circle <- seq(0, 2 * pi, length.out = 41L)
  for (i in seq_len(nrow(g))) {
    width <- 12.9 * g$length[i]
    place <- function(s) data.frame(x = g$cx[i] + width * s$x, y = g$cy[i] + width * s$y)
    fill <- colours[[g$sex[i]]]
    p <- p + ggplot2::geom_polygon(data = place(shapes$whole), ggplot2::aes(x, y), fill = shade(fill))
    for (lobe in shapes[-1L]) p <- p + ggplot2::geom_polygon(data = place(lobe), ggplot2::aes(x, y), fill = fill)
    if (g$droplets[i]) {
      d <- sdp_droplets(g$droplets[i], shapes[c("main", "upper", "lower")], seed = 2L)
      d$x <- g$cx[i] + width * d$x; d$y <- g$cy[i] + width * d$y; d$r <- width * d$r
      ring <- do.call(rbind, lapply(seq_len(nrow(d)), function(k)
        data.frame(x = d$x[k] + d$r[k] * cos(circle), y = d$y[k] + d$r[k] * sin(circle), id = k)))
      p <- p + ggplot2::geom_polygon(data = ring, ggplot2::aes(x, y, group = id), fill = "#FFF4CC", colour = shade(fill), linewidth = .12)
    }
  }
  text <- function(...) ggplot2::geom_text(..., size.unit = "pt", family = manuscript_panel_font, lineheight = .95)
  rows <- data.frame(sex = c("Female", "Male"), y = c(high * 1.5 + gap, high / 2))
  # Assays below the grid, centred on the two columns.
  centre <- heads$cx[match(c("SD", "WD"), heads$diet)]
  middle <- mean(centre)
  scale <- 13.6 / 820
  for (part in sdp_instrument()) {
    at <- data.frame(x = centre[1L] - .3 + (part$xy[, 1L] - 411) * scale, y = -23.7 - drop - (part$xy[, 2L] - 330) * scale)
    p <- p + ggplot2::geom_polygon(data = at, ggplot2::aes(x, y), fill = part$fill)
  }
  wide <- 13.4; tall <- wide * nrow(umap) / ncol(umap)
  if (tall > 12.0) { wide <- wide * 12.0 / tall; tall <- 12.0 }
  p <- p + ggplot2::annotation_raster(umap, centre[2L] - wide / 2, centre[2L] + wide / 2, -23.4 - drop - tall / 2, -23.4 - drop + tall / 2, interpolate = FALSE) +
    ggplot2::annotate("segment", x = middle, xend = middle, y = -1.2, yend = -7.4 - drop, linewidth = .3) +
    ggplot2::annotate("path", x = centre[c(1L, 1L, 2L, 2L)], y = c(-16.4, -7.4, -7.4, -16.4) - drop, linewidth = .3,
      arrow = grid::arrow(length = grid::unit(1.5, "mm"), angle = 25, ends = "both", type = "closed"), linejoin = "mitre") +
    text(data = data.frame(x = centre, y = -33.2 - drop, label = c("bulk\nlipidomics", "sci-\nRNA-seq")), ggplot2::aes(x, y, label = label), size = 7)
  # The cohort heading, on two lines in the band the page gained (see sdp_title_mm), so nothing
  # underneath it moves and the page keeps its 81 x 179 pt. The open and filled circles that used to
  # stand beside SD and WD moved to Figure 6G on 24 December 2026 ("move the closed/open circle key
  # to 6G where it is needed"), which is where open-for-SD and filled-for-WD has to be read; the two
  # words themselves went on 25 December, and the diets are now named in the heading alone, left to
  # right as the columns stand.
  #
  # ggplot2 takes one fontface per layer, so "Standard" and "Western" cannot be emboldened inside a
  # string. Each line is instead cut into a bold run and a plain run, both measured in Arial at
  # sdp_title_pt and laid out from the left in absolute page points, with the bold runs in one layer
  # and the plain runs in another - the absolute placement this panel uses everywhere else.
  # string_width() is asked at res = 7200 and scaled down because at its default 72 dpi it rounds each
  # run to a whole point, and the longer line has under two points to spare.
  #
  # Both lines are centred on the grid, as the one-word heading was (James, 24 December 2026: "please
  # center the new western diet heading"). The grid is not centred on the page - it runs from x 5.5 to
  # 35.5 inside a drawn range of 1 to 37, so its centre is 20.5 against the page's 19 - and that, not
  # the width of the page, is what fixes the type size: a grid-centred line can only reach the right
  # edge, 2 * (37 - 20.5) * sdp_pt_per_unit = 74.2 pt. See sdp_title_pt for the measured alternatives.
  title_runs <- list(list(c("Standard", "bold"), c(" diet (SD) vs.", "plain")),
                     list(c("Western", "bold"), c(" diet (WD)", "plain")))
  run_units <- function(label, face)
    systemfonts::string_width(label, family = manuscript_panel_font, bold = face == "bold",
      size = sdp_title_pt, res = 7200) * 72 / 7200 / sdp_pt_per_unit
  title <- do.call(rbind, lapply(seq_along(title_runs), function(i) {
    label <- vapply(title_runs[[i]], `[`, "", 1L)
    face <- vapply(title_runs[[i]], `[`, "", 2L)
    widths <- as.numeric(mapply(run_units, label, face))
    start <- middle - sum(widths) / 2
    stopifnot("A line of Figure 6A's heading runs off the page" =
      start > sdp_xlim[1L], start + sum(widths) < sdp_xlim[2L])
    data.frame(x = start + c(0, cumsum(widths)[-length(widths)]), label = label, face = face,
      y = top + sdp_title_base + (length(title_runs) - i) * sdp_title_lead)
  }))
  # Arial's ink reaches .73 em above the baseline and .18 em below it, so a wording or a type size that
  # no longer fits the band above the grid fails here rather than printing over the boxes or off the top.
  em <- sdp_title_pt / sdp_pt_per_unit
  stopifnot("Figure 6A's heading overruns the band above its grid" =
    max(title$y) + .73 * em < sdp_ylim[2L], min(title$y) - .18 * em > top)
  # vjust = 0 puts the baseline on y, so the runs of a line share one baseline whatever glyphs they hold.
  title_layer <- function(face) text(data = title[title$face == face, ], ggplot2::aes(x, y, label = label),
    size = sdp_title_pt, hjust = 0, vjust = 0, fontface = face)
  p + title_layer("bold") + title_layer("plain") +
    text(data = rows, ggplot2::aes(left - 1.9, y, label = sex, colour = sex), size = 7, angle = 90, fontface = "bold") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::coord_fixed(xlim = sdp_xlim, ylim = sdp_ylim, expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = manuscript_panel_font)
}

# The UMAP thumbnail: the real embedding, rendered to a raster here rather than read from a stored image, so the panel
# stays reproducible from the two tracked nucleus files. Hepatocytes carry the panel's own sex colours - female red,
# male blue, the same two values as the livers above - and everything else is one grey, so the thumbnail says both
# which nuclei the rest of Figure 6 uses and that the two hepatocyte lobes are the sexes. Drawn in a random order so
# neither sex is systematically painted over the other, and off-screen at 300 dpi because the thumbnail occupies about
# 13 mm in the finished panel and a vector layer of 345,861 points cannot be opened in Illustrator.
#
# The one hepatocyte-labelled cluster held out of the sex colouring is res-0.03 cluster 7 (2,847 nuclei, median
# UMAP 1 = 12.80), the small island at the far right. It is the cluster that carries low-level immune and endothelial
# marker detection alongside its hepatocyte markers (Figure S26B: Ptprc .08, Adgre1 .07, Clec4g .16, Reln .17), it sits
# apart from both lobes, and it is left grey with the other cell types so the thumbnail shows two blocks of colour and
# nothing else. Named by cluster rather than by a coordinate box so the rule cannot drift with the embedding.
sdp_umap_grey <- "#B3B3B3"
sdp_umap_offlobe_cluster <- 7L

sdp_umap_raster <- function(coords = "data/cohorts/cf453/reprocessed/umap_coordinates.csv.gz",
                            nuclei = "data/cohorts/cf453/reprocessed/nuclei.csv.gz",
                            fallback = "data/cohorts/cf453/artwork/umap_icon.png") {
  if (!file.exists(coords) || !file.exists(nuclei)) {
    message("UMAP coordinates absent; falling back to the hand-drawn icon ", fallback)
    return(grDevices::as.raster(png::readPNG(fallback)))
  }
  xy <- utils::read.csv(coords, stringsAsFactors = FALSE)
  ct <- utils::read.csv(nuclei, stringsAsFactors = FALSE)[, c("X", "sample", "cell_type", "sex")]
  d <- merge(xy, ct, by = c("X", "sample"))
  stopifnot(nrow(d) == nrow(xy), "cluster" %in% names(d))
  sexes <- stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("female", "male"))
  hep <- d$cell_type == "Hepatocytes" & d$cluster != sdp_umap_offlobe_cluster
  stopifnot(all(d$sex[hep] %in% names(sexes)))
  colour <- ifelse(hep, sexes[d$sex], sdp_umap_grey)
  message(sprintf("UMAP thumbnail: %d female and %d male hepatocyte nuclei coloured, %d nuclei grey (%d of them cluster %d)",
                  sum(hep & d$sex == "female"), sum(hep & d$sex == "male"), sum(!hep),
                  sum(d$cell_type == "Hepatocytes" & d$cluster == sdp_umap_offlobe_cluster), sdp_umap_offlobe_cluster))
  set.seed(1L)
  shuffle <- sample.int(nrow(d))
  d <- d[shuffle, ]; colour <- colour[shuffle]
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file), add = TRUE)
  grDevices::png(file, width = 1000L, height = 1000L, res = 300L, bg = "white", type = "cairo")
  old <- graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot(d$umap_1, d$umap_2, pch = 16L, cex = .12, asp = 1, axes = FALSE, ann = FALSE,
                 col = grDevices::adjustcolor(colour, alpha.f = .35))
  graphics::par(old)
  grDevices::dev.off()
  grDevices::as.raster(png::readPNG(file))
}

sdp_run <- function(args = commandArgs(TRUE)) {
  if (length(args) != 1L || !startsWith(args, "--output=")) stop("Supply --output=FRESH_DIRECTORY.", call. = FALSE)
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory.", call. = FALSE)
  dir.create(output, recursive = TRUE)
  groups <- sdp_groups("data/cohorts/cf453/Mouse_phenotypes.csv")
  utils::write.csv(groups, file.path(output, "groups.csv"), row.names = FALSE)
  umap <- sdp_umap_raster()
  manuscript_panel_graphics(sdp_plot(groups, umap), file.path(output, "Figure6A"),
    sdp_page_mm[["width"]], sdp_page_mm[["height"]])
  print(groups)
}
sdp_run()
