### Shared figure theme for fcgl_paper ###
#
# One place to set figure typography. The rule this file enforces:
#
#   A panel is drawn at the size it occupies on the assembled page, so a size
#   declared here is the size that prints.
#
# Before this, panels were drawn on 140-340 mm canvases with 15-25 pt type and
# then placed at 0.21-0.31 scale, printing at 4.1-6.9 pt. The first submission
# drew panels at 48-62 mm with 7-9 pt type and placed them near 1:1, printing
# at 6.1-8.4 pt. These values restore that.
#
# Usage:
#   source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
#   p <- ggplot(...) + ... + fcgl_theme()
#   fcgl_save(p, "Fig6B_direct_whole_liver_lipid_interaction.pdf", 60, 56)
#
# For geom_text/geom_label/annotate, which size type in mm, wrap the point size
# in pt(): annotate("text", ..., size = pt(FCG$annot)).

## ---- locate this script's own directory ------------------------------------
## Replaces the dead absolute path /home/j083d/scripts/fcgl_paper (2026-12-08).
## Works under `Rscript file.R` and under run_on_cluster.sh; override with
## FCGL_FIGDIR=/path when sourcing interactively.
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", "")
if (!nzchar(FCGL_FIGDIR)) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  FCGL_FIGDIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
}
source(file.path(FCGL_FIGDIR, "fcgl_paths.R"))  # repository paths (2026-12-12)
## ---------------------------------------------------------------------------

FCG <- list(
  axis_text    = 7,     # tick labels
  axis_title   = 8.5,   # axis titles
  legend_text  = 7,
  legend_title = 7.5,
  strip_text   = 7.5,   # facet strips
  plot_title   = 8.5,
  annot        = 7,     # in-panel labels (gene names, r values, n = ...)
  annot_small  = 6.5,   # dense in-panel labels (network nodes, tile values)
  annot_dense  = 6,     # last resort where a panel is crowded at 6.5 and cannot
                        # be given more width (journal floors are usually 5-6 pt)
  panel_label  = 9,     # bold A, B, C letters, drawn at assembly
  family       = "Arial"
)

fcgl_theme <- function(base = FCG$axis_title, family = FCG$family, grid = FALSE) {
  th <- ggplot2::theme_classic(base_size = base, base_family = family) +
    ggplot2::theme(
      text         = ggplot2::element_text(family = family, colour = "black"),
      axis.text    = ggplot2::element_text(size = FCG$axis_text, colour = "black"),
      axis.title   = ggplot2::element_text(size = FCG$axis_title, colour = "black"),
      axis.line    = ggplot2::element_line(linewidth = 0.3, colour = "black"),
      axis.ticks   = ggplot2::element_line(linewidth = 0.3, colour = "black"),
      legend.text  = ggplot2::element_text(size = FCG$legend_text),
      legend.title = ggplot2::element_text(size = FCG$legend_title),
      legend.key.size = grid::unit(3.2, "mm"),
      strip.text   = ggplot2::element_text(size = FCG$strip_text),
      strip.background = ggplot2::element_blank(),
      plot.title   = ggplot2::element_text(size = FCG$plot_title, hjust = 0.5),
      plot.margin  = ggplot2::margin(1, 1, 1, 1, "mm")
    )
  if (grid) {
    th <- th + ggplot2::theme(
      panel.grid.major = ggplot2::element_line(linewidth = 0.2, colour = "grey92"))
  }
  th
}

# ggplot2 sizes geom text in mm; convert a point size for geom_text/annotate.
pt <- function(x) x / ggplot2::.pt

# Wrap a label so it fits a panel of the given width, measured with real Arial
# metrics rather than a character count. Long axis titles are the main cause of
# clipped text once a panel is drawn at its page size: ggplot centres the title
# under the axis and the device simply cuts off whatever runs past the edge.
# axis_mm: width taken by the other axis's labels and title. An x-axis title is
# centred on the plotting area, not the panel, so wrapping it to the full panel
# width still overruns by however much the y axis occupies - about 11 mm for a
# y axis with a rotated title and 2-3 digit labels at these sizes.
fcgl_wrap <- function(text, width_mm, size = FCG$axis_title,
                      family = FCG$family, margin_mm = 2, axis_mm = 0) {
  width_mm <- width_mm - axis_mm
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = 4, height = 4)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  graphics::par(family = family, ps = size)
  avail <- (width_mm - margin_mm) / 25.4   # inches
  wrap_one <- function(s) {
    words <- strsplit(s, " ", fixed = TRUE)[[1]]
    lines <- character()
    cur <- ""
    for (w in words) {
      try1 <- if (nzchar(cur)) paste(cur, w) else w
      if (graphics::strwidth(try1, units = "inches") > avail && nzchar(cur)) {
        lines <- c(lines, cur)
        cur <- w
      } else {
        cur <- try1
      }
    }
    paste(c(lines, cur), collapse = "\n")
  }
  paste(vapply(strsplit(text, "\n", fixed = TRUE)[[1]], wrap_one, ""), collapse = "\n")
}

# Default output directory for panels.
fcgl_panel_dir <- fcgl_path("fcgl_paper/figure_panels")

# Supplementary panels are laid out by .assemble/assemble_supp_figures.py on a
# 6.27 in page with 3 mm margins, 5 mm of panel-letter gutter and 4 mm gaps, and
# are now placed at 100%. These are the widths that tile that content width, so
# a panel drawn at one of them needs no scaling at assembly.
SUPP <- list(
  full    = 148.26,  # one panel per row
  half    = 69.63,   # two
  third   = 43.42,   # three
  quarter = 30.31    # four
)
fcgl_supp_dir <- fcgl_path("fcgl_paper/supp_figures/.build/panels")

# Supplementary panels carry main-figure-length axis titles and annotations on
# panels a third to a half the width, so they run one step below the main
# figures. Still well clear of the 5 pt floor, and far above the 1.3-5 pt these
# printed at when the assembler was shrinking whole figures to fit.
# Every size here is FCG$axis_text (7 pt). It used to drop to annot_small (6.5)
# and annot_dense (6) for the denser elements; the 21 December type rule puts the
# floor for all panel text at 7 pt, so the supplementary theme no longer goes
# below it. The FCG size list is unchanged - other callers still use the smaller
# entries where they ask for them explicitly.
fcgl_theme_supp <- function(grid = FALSE) {
  fcgl_theme(grid = grid) +
    ggplot2::theme(
      axis.text    = ggplot2::element_text(size = FCG$axis_text, colour = "black"),
      axis.title   = ggplot2::element_text(size = FCG$axis_text, colour = "black"),
      legend.text  = ggplot2::element_text(size = FCG$axis_text),
      legend.title = ggplot2::element_text(size = FCG$axis_text),
      strip.text   = ggplot2::element_text(size = FCG$axis_text),
      plot.title   = ggplot2::element_text(size = FCG$axis_text, hjust = 0.5)
    )
}

# Save a supplementary panel at its final page size (mm), as fcgl_save().
fcgl_supp_save <- function(plot, file, width_mm, height_mm) {
  stopifnot(width_mm <= SUPP$full + 0.01)
  fcgl_save(plot, file, width_mm, height_mm, dir = fcgl_supp_dir)
}

# Save a panel at its final page size, in millimetres. width_mm is the width the
# panel occupies in the assembled figure: placing it at 100% then prints every
# size exactly as declared above.
fcgl_save <- function(plot, file, width_mm, height_mm, dir = fcgl_panel_dir) {
  ggplot2::ggsave(file.path(dir, file), plot,
                  width = width_mm / 25.4, height = height_mm / 25.4,
                  units = "in", device = grDevices::cairo_pdf)
  invisible(file.path(dir, file))
}
