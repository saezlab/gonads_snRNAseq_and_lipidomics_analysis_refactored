# Figure 6A: study design of the chronic Western diet cohort (diet-by-sex grid and the two assays).
#
#   Rscript scripts/reports/cf453_study_design_panel.R --output=FRESH_DIRECTORY
#
# Colour shows sex only. Diet is shown by the livers and by the open (SD) and filled (WD) circles of 6G to 6K, because
# light and dark red and blue already mean periportal and pericentral. Two liver features follow the mouse data:
#   size      length scales with the cube root of the mean liver weight, so drawn volume scales with weight
#   droplets  number scales with the mean macrovesicular steatosis score (0 on SD in both sexes)
# Droplet positions are random and carry no information. The liver and the instrument are redrawn from the icons in Figure 1A.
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
# aligned over its grid, which is what is drawn here. The old drawing left 2.3 mm of design space above
# the SD and WD row and a 9 pt line needs 9 / sdp_link_scale = 11.2 pt of it, so the page grows by
# sdp_title_mm at the top rather than the heading being squeezed in. The width, the drawing and every
# position in it are unchanged, so the panel grows upwards only - but the link still has to be moved up
# by sdp_title_mm * sdp_link_scale = 3.2 mm (9.1 pt) in Illustrator, or the artwork shifts down.
sdp_title_mm <- 4
sdp_title_pt <- 9
sdp_page_mm <- c(width = 36, height = 75 + sdp_title_mm) * sdp_link_scale

# Outlines in the pixels of the enlarged icon (1200 wide, y downwards).
sdp_shapes <- list(
  whole = c(22,635, 40,530, 85,420, 165,285, 270,185, 420,130, 545,102, 600,112, 622,126, 655,112, 720,138, 790,205, 838,285,
    910,365, 985,480, 1030,570, 1040,620, 1010,675, 920,710, 800,765, 720,778, 620,762, 530,722, 480,660, 435,612, 380,598,
    270,630, 195,632, 160,595, 132,550, 90,605, 45,672),
  main = c(195,632, 270,630, 380,580, 450,520, 530,425, 600,290, 625,200, 612,125, 545,102, 420,130, 270,185, 165,285, 125,370,
    122,470, 145,560),
  upper = c(655,112, 720,138, 790,205, 838,285, 862,370, 835,455, 775,503, 700,510, 620,478, 570,430, 578,380, 630,310, 662,230,
    652,160),
  lower = c(910,365, 985,480, 1030,570, 1040,620, 1010,675, 920,710, 800,765, 720,778, 620,762, 530,722, 480,660, 465,600,
    490,540, 560,500, 640,508, 720,528, 800,515, 857,462, 880,385, 872,335),
  tail = c(22,635, 40,530, 85,440, 100,500, 125,548, 90,605, 45,672))

# Closed smooth curve through the points (centripetal parameter keeps the corners tight).
sdp_smooth <- function(xy, n = 240L) {
  p <- matrix(xy, ncol = 2L, byrow = TRUE)
  p <- rbind(p, p[1L, ])
  t <- c(0, cumsum(sqrt(sqrt(rowSums(diff(p)^2)))))
  at <- seq(0, max(t), length.out = n)
  data.frame(x = (stats::spline(t, p[, 1L], method = "periodic", xout = at)$y - 531) / 1020,
    y = -(stats::spline(t, p[, 2L], method = "periodic", xout = at)$y - 440) / 1020)
}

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

# LC-MS instrument. Corners in an 820 x 620 box, y downwards.
sdp_instrument <- function() {
  shape <- function(fill, ...) list(fill = fill, xy = matrix(c(...), ncol = 2L, byrow = TRUE))
  box <- function(fill, x0, y0, x1, y1) shape(fill, x0, y0, x1, y0, x1, y1, x0, y1)
  bottle <- function(x, y) list(box("#DDEFF5", x - 13, y + 16, x + 13, y + 30),
    shape("#DDEFF5", x - 13, y + 22, x + 13, y + 22, x + 25, y + 42, x + 25, y + 75, x - 25, y + 75, x - 25, y + 42), box("#4F74B8", x - 13, y, x + 13, y + 17))
  dark <- "#43484B"; line <- "#23272A"; pale <- "#E3E4E8"; body <- "#E7E3E1"
  c(bottle(93, 52), bottle(145, 46), bottle(197, 58),
    list(box("#34393C", 48, 122, 235, 168), box("#9A9DA0", 32, 112, 250, 119), box("#9A9DA0", 32, 112, 38, 168), box("#9A9DA0", 162, 112, 168, 168),
      shape("#9A9DA0", 222, 112, 230, 108, 270, 152, 270, 178, 263, 178, 263, 156),
      # pump and autosampler stack
      box("#6A6E71", 28, 550, 232, 590), box("#6A6E71", 244, 552, 310, 592),
      box(dark, 25, 168, 165, 552), box(pale, 165, 168, 238, 556), box("#4E8DB5", 221, 180, 236, 556), box(pale, 238, 178, 258, 556), box(dark, 258, 178, 318, 556),
      box(line, 14, 275, 26, 360), box(line, 36, 180, 152, 252), box("#3A3F42", 42, 186, 146, 246), box("#0B0B0B", 42, 312, 144, 382), box("#2E3336", 54, 322, 132, 370),
      box(line, 25, 263, 238, 267), box(line, 25, 431, 238, 435),
      # source housing
      shape("#CFCFD1", 318, 182, 328, 176, 328, 556, 318, 550), box("#D8D4D2", 326, 176, 520, 566), box(dark, 334, 183, 511, 557),
      box("#D8D4D2", 355, 302, 485, 506), box(dark, 364, 311, 476, 497),
      shape("#A9ABAE", 402, 430, 442, 428, 442, 486, 420, 486), shape("#26292B", 370, 330, 372, 300, 366, 280, 388, 274, 410, 306, 410, 334),
      box("#D5D7DA", 412, 312, 445, 336), shape("#B4B6BA", 430, 336, 462, 330, 462, 412, 430, 434), box(pale, 340, 336, 434, 434), box("#8B8E90", 350, 360, 410, 410),
      box("#34393C", 444, 374, 458, 392),
      # mass analyser
      shape("#5E5A57", 368, 562, 520, 576, 760, 584, 738, 612, 368, 596), shape("#CFCAC7", 766, 158, 808, 184, 808, 546, 766, 586),
      shape(body, 518, 164, 748, 157, 766, 158, 766, 586, 518, 574), shape("#5F87C6", 746, 157, 766, 158, 766, 586, 700, 581, 724, 460, 740, 300),
      box("#B9C7BE", 530, 257, 736, 263), box("#A9A5A2", 796, 288, 805, 500)))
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
  # the grid are Female, Male, SD and WD (James, 24 December 2026: less text in the upper half); the diet
  # names, the 32 weeks and the n are in the legend. The boxes are square in the space this leaves.
  left <- 5.5; box <- 14.6; high <- 14.6; gap <- .8; drop <- 3.9
  g$cx <- left + box / 2 + (g$diet == "WD") * (box + gap)
  g$cy <- high / 2 + (g$sex == "Female") * (high + gap)
  shapes <- lapply(sdp_shapes, sdp_smooth)
  top <- 2 * high + gap
  heads <- unique(g[c("diet", "cx")])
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
  heads$fill <- ifelse(heads$diet == "SD", "white", "black")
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
  # The cohort heading, in Figure 1A's own setting: 9 pt Arial bold, left aligned on the leftmost ink
  # of the drawing below it, which is the rotated sex labels. Its baseline sits in the band the page
  # gained (see sdp_title_mm), so nothing underneath it moves.
  p + text(data = data.frame(x = left - 2.55, y = top + 4.2 + sdp_title_mm / 2, label = "Western diet"),
      ggplot2::aes(x, y, label = label), size = sdp_title_pt, hjust = 0, fontface = "bold") +
    ggplot2::geom_point(data = heads, ggplot2::aes(cx - 2.05, top + 1.9, fill = fill), shape = 21, size = 1.3, stroke = .35) +
    text(data = heads, ggplot2::aes(cx - .35, top + 1.9, label = diet), size = 7, hjust = 0) +
    text(data = rows, ggplot2::aes(left - 1.9, y, label = sex, colour = sex), size = 7, angle = 90, fontface = "bold") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::coord_fixed(xlim = c(1, 37), ylim = c(-36.9 - drop, top + 4.2 + sdp_title_mm), expand = FALSE, clip = "off") +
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
