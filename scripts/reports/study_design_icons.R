# The study-design icons of the paper: the mouse liver, the LC-MS instrument and the Xenium analyser.
#
# These outlines were written for Figure 6A (scripts/reports/cf453_study_design_panel.R, 20 December
# 2026), which redrew the liver and the instrument of Figure 1A from the bitmap icons placed
# there in the artwork. On 24 December 2026 Figures 1A, old 2A and 2A stopped being hand-made panels, so the same two
# icons are now wanted in three scripts and they live here, defined once. Figure 6A keeps its own
# droplets and its own layout; only the shapes and the instrument moved.
#
# Two kinds of thing are in this file, and the difference matters for the paper's rule that a panel is
# drawn from scripts and data in this repository:
#   * the icons are DRAWINGS. Nothing in the data says what a liver looks like. They are cartoons,
#     written out as corner lists here rather than placed as bitmaps, so that a script can draw them
#     and the panel can be a link rather than embedded artwork.
#   * what the panels do with them - how many livers, what colour, where they sit - comes from the
#     rosters, and is asserted in the panel scripts.
#
# sdp_* names are Figure 6A's own and are kept so that it reads unchanged; sdi_* are the page helpers
# the artboard panels use, which place an icon in absolute points with y running DOWN the page, as
# msp_artboard_panel() does.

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

# 10x Xenium analyser. Corners in a 1000 x 598 box, y downwards, the proportions of the icon in
# FCGL_Fig2.ai (ink 39.12 x 23.40 pt, measured 24 December 2026). Like sdp_instrument() this is a
# drawing and nothing else: no file in this repository says what the machine looks like. It is written
# out here so that Figure 2A can be a link instead of embedded artwork.
sdi_xenium <- function() {
  shape <- function(fill, ...) list(fill = fill, xy = matrix(c(...), ncol = 2L, byrow = TRUE))
  box <- function(fill, x0, y0, x1, y1) shape(fill, x0, y0, x1, y0, x1, y1, x0, y1)
  body <- "#E1E2E5"; pale <- "#F2F3F6"; edge <- "#9EA2A5"; screen <- "#2E2E2E"; door <- "#363636"
  list(
    box(pale, 128, 0, 650, 46),                            # the lid handle on top
    box(edge, 128, 36, 650, 46),
    box(body, 0, 21, 1000, 568),                           # the body
    box(pale, 0, 21, 46, 568), box(edge, 968, 21, 1000, 568),
    box(door, 82, 34, 598, 455),                           # the sample door, upper and lower halves
    box(screen, 97, 95, 583, 448),
    box(screen, 650, 34, 977, 212),                        # the touchscreen, top right
    box(edge, 650, 206, 977, 212),
    box(pale, 650, 455, 977, 540),                         # the output tray, bottom right
    box("#1F4E79", 790, 495, 918, 538),                    # the two blue markings
    box("#1F4E79", 268, 468, 414, 509),
    box(edge, 0, 540, 1000, 568),                          # the plinth and its two feet
    box("#4A4D50", 66, 560, 110, 598), box("#4A4D50", 906, 560, 950, 598))
}

## ---- placing an icon on an artboard page, in points with y down --------------

# A liver, centred on (x, y), its ink `width` points across. The outline is 1.505 times as wide as it
# is tall, which is the proportion of the bitmap livers in FCGL_Fig1.ai and FCGL_Fig2.ai.
SDI_LIVER_ASPECT <- 1.505

sdi_liver <- function(x, y, width, fill, shapes = lapply(sdp_shapes, sdp_smooth)) {
  shade <- grDevices::colorRampPalette(c(fill, "black"))(100L)[18L]
  place <- function(s) data.frame(x = x + width * s$x, y = y - width * s$y)
  c(list(ggplot2::geom_polygon(data = place(shapes$whole), ggplot2::aes(x, y), fill = shade)),
    lapply(shapes[-1L], function(l)
      ggplot2::geom_polygon(data = place(l), ggplot2::aes(x, y), fill = fill)))
}

# An icon made of filled corner lists (sdp_instrument(), sdi_xenium()), scaled so that its ink is
# `width` points across and centred on (x, y). `extent` is the ink box of the parts, in their own
# units; it is computed rather than assumed, so a part added to an icon cannot shift it silently.
sdi_icon <- function(parts, x, y, width, colour = identity) {
  xs <- unlist(lapply(parts, function(p) p$xy[, 1L]))
  ys <- unlist(lapply(parts, function(p) p$xy[, 2L]))
  scale <- width / diff(range(xs))
  cx <- mean(range(xs)); cy <- mean(range(ys))
  lapply(parts, function(part)
    ggplot2::geom_polygon(data = data.frame(x = x + (part$xy[, 1L] - cx) * scale,
      y = y + (part$xy[, 2L] - cy) * scale), ggplot2::aes(x, y), fill = colour(part$fill)))
}

sdi_icon_height <- function(parts, width) {
  xs <- unlist(lapply(parts, function(p) p$xy[, 1L]))
  ys <- unlist(lapply(parts, function(p) p$xy[, 2L]))
  width * diff(range(ys)) / diff(range(xs))
}

# The de-emphasised arm of a design schematic. FCGL_Fig1.ai and FCGL_Fig2.ai each draw one assay in
# black and the other in the artwork's 33% grey, and they fade the two icons differently: the
# instrument of old Figure 2A is grey, and the nucleus thumbnail of Figure 1A keeps its colours and is
# only lightened. Both fades are here, each matching the artwork it comes from. SDI_GREY is the grey
# the artwork gives the faded label and arrow, measured in both files.
SDI_GREY <- "#a6a8ab"

# Grey: the colour's luminance, mixed most of the way to white. Shapes survive, colour does not.
sdi_fade <- function(colour, towards_white = .55) {
  rgb <- grDevices::col2rgb(colour) / 255
  grey <- as.vector(c(.2126, .7152, .0722) %*% rgb)
  level <- grey + (1 - grey) * towards_white
  grDevices::rgb(level, level, level)
}

# Pale: the colour itself, mixed towards white, so a cell-type key still reads as its own colour.
sdi_pale <- function(colour, towards_white = .55) {
  rgb <- as.vector(grDevices::col2rgb(colour)) / 255
  level <- rgb + (1 - rgb) * towards_white
  grDevices::rgb(level[1L], level[2L], level[3L])
}
