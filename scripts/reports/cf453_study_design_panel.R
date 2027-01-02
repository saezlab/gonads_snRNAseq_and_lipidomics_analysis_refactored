# Figure 6A: study design of the chronic Western diet cohort (diet-by-sex grid and the two assays).
#
#   Rscript scripts/reports/cf453_study_design_panel.R --output=FRESH_DIRECTORY
#
# Colour shows sex only. Diet is shown by the livers and by the filled (SD) and open (WD) circles of the rest of the
# figure, because light and dark red and blue already mean periportal and pericentral. Two liver features follow the
# mouse data:
#   size      length scales with the cube root of the mean liver weight, so drawn volume scales with weight
#   droplets  number scales with the mean macrovesicular steatosis score (0 on SD in both sexes)
# Droplet positions are random and carry no information. The liver and the instrument are the outlines of
# scripts/reports/study_design_icons.R. The UMAP is the embedding of the 345,861 reprocessed nuclei, drawn here from
# data/cohorts/cf453/reprocessed/{umap_coordinates.csv.gz, nuclei.csv.gz}, the two files Figure S18D uses.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/study_design_icons.R")   # sdp_shapes, sdp_smooth, sdp_instrument

sdp_droplets_per_point <- 16

# The page in points; the drawing is laid out in points as well, with y running upwards from the foot.
SDP_PAGE <- c(width = 82, height = 124)
# left: centre of the SD column. The two columns stand 5.5 pt apart, half the 11 pt they were drawn at first; the
# Western column is the one that moves, so the panel keeps its left edge and Figure 6 keeps the single left edge
# that 6A, S20B, S20D and old 6L share. The width that frees stays as margin on the right: 6A shares its row with 6B-6E
# and the page stays 82 pt wide.
SDP_GRID <- c(left = 24.2, pitch = 34.5, box = 29, high = 24.6, gap = 1.8, top = 105.6)
# The column headers, one over each column of the grid: the diet name in bold over two lines, centred on its own
# column. The filled and open circles that stood before them are gone - the key under Figure S20B carries that.
SDP_HEAD <- c(size = 7, base = 4.4, lead = 7.9)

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
  at <- as.list(SDP_GRID)
  centre <- at$left + c(SD = 0, WD = at$pitch)
  rows <- at$top - at$high / 2 - c(Female = 0, Male = at$high + at$gap)
  g$cx <- unname(centre[g$diet]); g$cy <- unname(rows[g$sex])
  foot <- min(rows) - at$high / 2
  shapes <- lapply(sdp_shapes, sdp_smooth)
  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = g, ggplot2::aes(xmin = cx - at$box / 2, xmax = cx + at$box / 2, ymin = cy - at$high / 2, ymax = cy + at$high / 2),
      fill = "white", colour = "black", linewidth = .2)
  circle <- seq(0, 2 * pi, length.out = 41L)
  for (i in seq_len(nrow(g))) {
    width <- 25.6 * g$length[i]
    place <- function(s) data.frame(x = g$cx[i] + width * s$x, y = g$cy[i] + width * s$y)
    fill <- colours[[g$sex[i]]]
    p <- p + ggplot2::geom_polygon(data = place(shapes$whole), ggplot2::aes(x, y), fill = shade(fill))
    for (lobe in shapes[-1L]) p <- p + ggplot2::geom_polygon(data = place(lobe), ggplot2::aes(x, y), fill = fill)
    if (g$droplets[i]) {
      d <- sdp_droplets(g$droplets[i], shapes[c("main", "upper", "lower")], seed = 2L)
      d$x <- g$cx[i] + width * d$x; d$y <- g$cy[i] + width * d$y; d$r <- width * d$r
      ring <- do.call(rbind, lapply(seq_len(nrow(d)), function(k)
        data.frame(x = d$x[k] + d$r[k] * cos(circle), y = d$y[k] + d$r[k] * sin(circle), id = k)))
      p <- p + ggplot2::geom_polygon(data = ring, ggplot2::aes(x, y, group = id), fill = "#FFF4CC", colour = shade(fill), linewidth = .1)
    }
  }
  text <- function(...) ggplot2::geom_text(..., size.unit = "pt", family = manuscript_panel_font, lineheight = .95)
  # The two assays under the grid, centred on the two columns. The instrument is 820 of its own pixels wide.
  assay <- 26.4; scale <- 24 / 820
  for (part in sdp_instrument()) {
    q <- data.frame(x = centre[["SD"]] - .5 + (part$xy[, 1L] - 411) * scale, y = assay - (part$xy[, 2L] - 330) * scale)
    p <- p + ggplot2::geom_polygon(data = q, ggplot2::aes(x, y), fill = part$fill)
  }
  shrink <- min(22 / ncol(umap), 21 / nrow(umap)); wide <- ncol(umap) * shrink; tall <- nrow(umap) * shrink
  p <- p + ggplot2::annotation_raster(umap, centre[["WD"]] - wide / 2, centre[["WD"]] + wide / 2, assay - tall / 2, assay + tall / 2, interpolate = FALSE) +
    # The flow from the two diets down to the two assays. 0.4 pt with msp_page_arrow's head, which every
    # connector and flow arrow in the manuscript now carries: that head is 2.76 pt along the shaft and
    # 1.6 pt either side of it, which grid::arrow() asks for as the length of the slanted side,
    # sqrt(2.76^2 + 1.6^2) = 3.190 pt, at atan(1.6 / 2.76) = 30.1 degrees.
    ggplot2::annotate("segment", x = mean(centre), xend = mean(centre), y = foot - 2, yend = foot - 8, linewidth = msp_linewidth(.4)) +
    ggplot2::annotate("path", x = centre[c(1L, 1L, 2L, 2L)], y = foot - c(16.5, 8, 8, 16.5), linewidth = msp_linewidth(.4),
      arrow = grid::arrow(length = grid::unit(3.190, "pt"), angle = 30.1, ends = "both", type = "closed"), linejoin = "mitre") +
    text(data = data.frame(x = unname(centre), y = 8.6, label = c("bulk\nlipidomics", "sci-\nRNA-seq")), ggplot2::aes(x, y, label = label), size = 7)
  # The headers: both lines bold, each measured in Arial and centred on its own column.
  head <- as.list(SDP_HEAD)
  title <- data.frame(diet = rep(c("SD", "WD"), each = 2L), label = c("Standard", "diet (SD)", "Western", "diet (WD)"),
    y = at$top + head$base + c(head$lead, 0))
  title$run <- mapply(msp_width_pt, title$label, head$size, "bold")
  title$x <- unname(centre[title$diet]) - title$run / 2
  left <- title$x; right <- title$x + title$run; western <- title$diet == "WD"
  # The widest lines of the two headers are almost as wide as the boxes under them, so the white between the two
  # headers is about the 5.5 pt between the columns themselves; 3 pt is about half a space at 7 pt and is the least
  # that still reads as two headers rather than one line.
  stopifnot("Figure 6A's two column headers are set too close to be read apart" = min(left[western]) - max(right[!western]) > 3,
    "A column header of Figure 6A runs off the page" = min(left) > 0 && max(right) < SDP_PAGE[["width"]] &&
      max(title$y) + .73 * head$size < SDP_PAGE[["height"]],
    "Figure 6A's column headers print over its grid" = min(title$y) - .21 * head$size > at$top)
  # The sex of each row, as the drawn symbol, 5.4 pt left of the boxes to its middle.
  symbols <- lapply(names(rows), function(sex) ggplot2::annotation_custom(msp_sex_text(c(Female = "\u2640", Male = "\u2642")[[sex]],
    grid::unit((at$left - at$box / 2 - 5.4) / SDP_PAGE[["width"]], "npc"),
    grid::unit(rows[[sex]] / SDP_PAGE[["height"]], "npc") - grid::unit(.358 * 7, "bigpts"),
    symbols = c(female = colours[["Female"]], male = colours[["Male"]]))))
  p + text(data = title, ggplot2::aes(x, y, label = label), size = head$size, hjust = 0, vjust = 0, fontface = "bold") +
    symbols +
    ggplot2::coord_fixed(xlim = c(0, SDP_PAGE[["width"]]), ylim = c(0, SDP_PAGE[["height"]]), expand = FALSE, clip = "off") +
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
# marker detection alongside its hepatocyte markers (Figure S18E: Ptprc .08, Adgre1 .07, Clec4g .16, Reln .17), it sits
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
    msp_page_mm(SDP_PAGE[["width"]]), msp_page_mm(SDP_PAGE[["height"]]))
  print(groups)
}
sdp_run()
