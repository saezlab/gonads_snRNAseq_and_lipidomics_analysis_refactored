### Figure S18 panels ###
#
# Zonation marker dot plot and Xenium segmentation.
#
# Sections in this file:
#   S18A
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S18B.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS18*.pdf, assembled into
# supp_figures/FigureS18.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S18 - Zonation marker dot plot (S18A) ###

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
## ---------------------------------------------------------------------------

library(Seurat)
library(purrr)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))  # FCG sizes, used below

# hepatocytes with the expanded-marker UCell zonation score (preprocessing_01_fcg_snrnaseq.R);
# only nuclei with a score call are used
fcg_heps <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/pcppheps_score.rds")
fcg_heps <- subset(fcg_heps, cells = colnames(fcg_heps)[!is.na(fcg_heps$zonation_type_score)])
fcg_heps$zonation_type <- as.character(fcg_heps$zonation_type_score)
zonation_genes <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/gene_lists/Zonation_Genes.csv")
pericentral_genes <- subset(zonation_genes, zonation_genes$Zonation.status == "Pericentral")
pericentral_genes <- pericentral_genes[, 1]
periportal_genes <- subset(zonation_genes, zonation_genes$Zonation.status == "Periportal")
periportal_genes <- periportal_genes[, 1]
zonation_genes_grouped <- list(
  "Pericentral" = pericentral_genes,
  "Periportal" = periportal_genes
)

#---------------------------
# 2. Average expression by zonation_type
#    (genes x zonation_type matrix)
#---------------------------
all_zonation_genes <- unique(unlist(zonation_genes_grouped))

avg_exp <- AverageExpression(
  fcg_heps,
  features = all_zonation_genes,
  group.by = "zonation_type",
  layer = "data" # log-normalized expression (Seurat v5: layer, not slot)
)[[1]]

# Make sure columns are in the expected order
# and that both Pericentral and Periportal exist
stopifnot(all(c("Pericentral", "Periportal") %in% colnames(avg_exp)))

#---------------------------
# 3. Pick top genes by zonation specificity
#    Using log2 fold-change between Pericentral and Periportal
#---------------------------
eps <- 1e-6 # small number to avoid division by zero

top10_zonation_specific <- map(
  names(zonation_genes_grouped),
  function(zone) {
    genes <- zonation_genes_grouped[[zone]]
    genes <- intersect(genes, rownames(avg_exp)) # keep only genes present

    if (length(genes) == 0) return(character(0))

    # Extract expression in both zones for these genes
    expr_pc <- avg_exp[genes, "Pericentral", drop = TRUE]
    expr_pp <- avg_exp[genes, "Periportal", drop = TRUE]

    # Define a zone-specific log2 fold-change
    specificity <- if (zone == "Pericentral") {
      log2((expr_pc + eps) / (expr_pp + eps)) # PC-specific
    } else {
      log2((expr_pp + eps) / (expr_pc + eps)) # PP-specific
    }

    # Order by specificity (most specific first)
    specificity <- sort(specificity, decreasing = TRUE)

    n_keep <- min(length(specificity), 10)
    names(specificity)[seq_len(n_keep)]
  }
)

names(top10_zonation_specific) <- names(zonation_genes_grouped)

#---------------------------
# 4. Dot plot using top specificity markers
#---------------------------
p <- SCpubr::do_DotPlot(
  sample             = fcg_heps,
  features           = top10_zonation_specific, # top specific markers
  flip               = TRUE,
  dot.scale          = 2.5,
  legend.length      = 10,
  use_viridis        = FALSE,
  group.by           = "zonation_type",
  sequential.palette = "Greys",
  dot.min            = 0
)
# SCpubr's font.type only accepts "sans"/"serif"/"mono" and sets the family on
# each theme element, so set Arial on every text element of the returned theme
# ...and its own point sizes, which are set for a much larger canvas
p$theme[] <- lapply(p$theme, function(e) {
  if (inherits(e, "element_text")) {
    e$family <- "Arial"
    e$size <- FCG$axis_text
  }
  e
})

# The size and colour guides sat side by side under a 70 mm panel and needed
# ~90 mm, so "Percent Expressed" and the first size key were cut off the left
# edge. Stacked, each guide gets the full panel width.
p <- p + ggplot2::theme(
  legend.box = "vertical",
  legend.box.just = "left",
  legend.margin = ggplot2::margin(0, 0, 0, 0),
  legend.box.margin = ggplot2::margin(1, 0, 0, 0),
  legend.box.spacing = ggplot2::unit(2, "mm"),
  legend.title = ggplot2::element_text(size = FCG$annot_dense),
  legend.text = ggplot2::element_text(size = FCG$annot_dense)
)

ggplot2::ggsave(
  filename = file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS18A_zonation_marker_dotplot.pdf"),
  plot     = p,
  # Was 43 x 195 mm: a thin ribbon down the whole page, ~9.8 mm per gene row,
  # with the legend cut off to "essed". Half width and content-sized height;
  # a little taller than before to take the now-stacked legend.
  width = SUPP$half,
  height = 100,
  units = "mm",
  device   = cairo_pdf
)


### Fig. S18 - Assemble full figure (supp_figures/FigureS18.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S18"))
