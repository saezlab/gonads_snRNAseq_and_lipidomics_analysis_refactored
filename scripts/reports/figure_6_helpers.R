# The top row of Figure 6: B, D and E share one axis height and one foot, D and E one width. Points.
FIGURE6_ROW1 <- c(height = 136, top = 4, foot = 31)

# Places the rectangle of the axes at exact distances (pt) from the edges of the panel's page, through plot.margin.
figure6_fit_axes <- function(plot, left, right, top = FIGURE6_ROW1[["top"]], foot = FIGURE6_ROW1[["foot"]]) {
  file <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(file)   # Arial is measured on the device that draws the panel
  on.exit({ grDevices::dev.off(); unlink(file) })
  table <- ggplot2::ggplotGrob(plot + ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0, "pt")))
  axes <- table$layout[grepl("^panel", table$layout$name), ]
  wide <- function(k) sum(grid::convertWidth(table$widths[k], "bigpts", TRUE))
  high <- function(k) sum(grid::convertHeight(table$heights[k], "bigpts", TRUE))
  taken <- c(high(seq_len(min(axes$t) - 1)), wide(seq(max(axes$r) + 1, length(table$widths))),
    high(seq(max(axes$b) + 1, length(table$heights))), wide(seq_len(min(axes$l) - 1)))
  margins <- c(top, right, foot, left) - taken
  stopifnot("The axes need more room than the page gives them" = all(margins > -.01))
  plot + ggplot2::theme(plot.margin = do.call(ggplot2::margin, c(as.list(pmax(0, margins)), "bigpts")))
}
