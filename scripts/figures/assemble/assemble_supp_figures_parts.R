args <- commandArgs(TRUE); sp <- read.csv(args[1], header = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
library(grid)
for (i in seq_len(nrow(sp))) {
  if (startsWith(sp[i,1], "lab")) {
    pt <- as.numeric(sub("lab", "", sp[i,1]))
    cairo_pdf(sp[i,2], width = 5/25.4, height = 5/25.4, family = "Arial")
    grid.text(eval(parse(text = paste0('"', sp[i,3], '"'))), x = 0, y = 1, just = c("left","top"), gp = gpar(fontsize = pt, fontface = "bold"))
  } else {
    cairo_pdf(sp[i,2], width = 60/25.4, height = 40/25.4, family = "Arial")
    grid.rect(gp = gpar(col = "grey55", lty = "dashed", lwd = 0.6, fill = NA))
    grid.text(paste(strwrap(sp[i,3], 40), collapse = "\n"), gp = gpar(fontsize = 6, col = "grey40"))
  }
  invisible(dev.off())
}
