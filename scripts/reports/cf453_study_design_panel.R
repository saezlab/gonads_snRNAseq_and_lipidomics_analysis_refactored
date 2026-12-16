# Diet-by-sex grid for the Figure 6A study-design cartoon. The assay icons below it are artwork.
#
#   Rscript scripts/reports/cf453_study_design_panel.R --output=FRESH_DIRECTORY
#
# Colour shows sex only. Diet is shown by the livers and by the open (SD) and filled (WD) circles of 6G to 6K, because
# light and dark red and blue already mean periportal and pericentral. Two liver features follow the mouse data:
#   size      length scales with the cube root of the mean liver weight, so drawn volume scales with weight
#   droplets  number scales with the mean macrovesicular steatosis score (0 on SD in both sexes)
# Droplet positions are random and carry no information. The liver outline is redrawn from the icon in Figure 1A.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

sdp_droplets_per_point <- 16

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

sdp_plot <- function(g) {
  colours <- stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("Female", "Male"))
  shade <- function(colour) grDevices::colorRampPalette(c(colour, "black"))(100L)[18L]
  # Positions in mm: two columns and two rows of boxes.
  left <- 5.5; box <- 14.6; high <- 12.4; gap <- .8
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
  heads$name <- ifelse(heads$diet == "SD", "Standard\ndiet", "Western\ndiet")
  heads$fill <- ifelse(heads$diet == "SD", "white", "black")
  p + text(data = heads, ggplot2::aes(cx, top + 5.7, label = name), size = 7, fontface = "bold", vjust = .5) +
    ggplot2::geom_point(data = heads, ggplot2::aes(cx - 1.9, top + 1.8, fill = fill), shape = 21, size = 1.3, stroke = .35) +
    text(data = heads, ggplot2::aes(cx - .6, top + 1.8, label = diet), size = 6.5, hjust = 0) +
    text(data = rows, ggplot2::aes(left - 1.9, y, label = sex, colour = sex), size = 7, angle = 90, fontface = "bold") +
    ggplot2::annotate("segment", x = left, xend = left + 2 * box + gap, y = top + 9.2, yend = top + 9.2, linewidth = .25) +
    text(data = data.frame(x = left + box + gap / 2, y = top + 10.9), ggplot2::aes(x, y, label = "32 weeks on diet"), size = 7) +
    text(data = data.frame(x = left + box + gap / 2, y = -1.9), ggplot2::aes(x, y, label = "n = 7 mice per group"), size = 6.5) +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::coord_fixed(xlim = c(1, 37), ylim = c(-3.5, top + 12.5), expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = manuscript_panel_font)
}

sdp_run <- function(args = commandArgs(TRUE)) {
  if (length(args) != 1L || !startsWith(args, "--output=")) stop("Supply --output=FRESH_DIRECTORY.", call. = FALSE)
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory.", call. = FALSE)
  dir.create(output, recursive = TRUE)
  groups <- sdp_groups("data/cohorts/cf453/Mouse_phenotypes.csv")
  utils::write.csv(groups, file.path(output, "groups.csv"), row.names = FALSE)
  manuscript_panel_graphics(sdp_plot(groups), file.path(output, "Figure6A_diet_by_sex"), 36, 41.6)
  print(groups)
}
sdp_run()
