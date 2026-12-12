### Figure S4 panels ###
#
# sci-RNA-seq QC metrics and chromosomal sex assignment.
#
# Sections in this file:
#   S4A-D
#   S4E
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS4*.pdf, assembled into
# supp_figures/FigureS4.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S4 - QC metrics (S4A-D) ###

# release the previous section before loading this one, or the accumulated
# Seurat objects get the process killed partway through.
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

rm(list = ls()); invisible(gc())  # sections are self-contained (see header):

fcg <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/doubletless.rds")
# Drop scale.data before subsetting: it is a dense layer over all 466,412
# nuclei, subset() copies it, and the process is killed partway through. Only
# the counts and data layers are read below, so this changes nothing plotted.
fcg[["RNA"]]$scale.data <- NULL
fcg <- subset(x = fcg, group != "XYT-WT")

library(Seurat)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(patchwork)
library(scales)

# 1) Calculate percent mitochondrial
fcg[["percent.mt"]] <- PercentageFeatureSet(fcg, pattern = "^mt-")

# 2) Extract per-cell metadata
df <- FetchData(
  fcg,
  vars = c("nCount_RNA", "nFeature_RNA", "percent.mt", "sample_name")
)

# 3) Summarise to one value per sample
sample_qc <- df %>%
  group_by(sample_name) %>%
  summarise(
    median_nUMI = median(nCount_RNA, na.rm = TRUE),
    median_nGene = median(nFeature_RNA, na.rm = TRUE),
    median_pct_mt = median(percent.mt, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

# 4) Optional: order samples by nuclei count or another metric
sample_qc <- sample_qc %>%
  arrange(desc(n_cells))

# 5) Common theme
theme_qc <- fcgl_theme_supp() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = FCG$plot_title),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size = FCG$axis_title),
    axis.text.y = element_text(size = FCG$axis_text),
    legend.position = "none"
  )

# Helper function: single boxplot + jittered sample points
make_summary_plot <- function(data, yvar, title, ylab, log_scale = FALSE) {
  p <- ggplot(data, aes(x = "", y = .data[[yvar]])) +
    geom_boxplot(
      width = 0.3,
      outlier.shape = NA,
      linewidth = 0.25
    ) +
    geom_jitter(
      width = 0.08,
      height = 0,
      size = 1.2,
      alpha = 0.7
    ) +
    labs(
      title = title,
      x = NULL,
      y = ylab
    ) +
    theme_qc

  if (log_scale) {
    p <- p + scale_y_log10(labels = label_number(big.mark = ","))
  } else {
    p <- p + scale_y_continuous(labels = label_number(big.mark = ","))
  }

  p
}

# 6) Build plots
p1 <- make_summary_plot(
  sample_qc,
  yvar = "median_nUMI",
  title = "nUMIs",
  ylab = "Median UMIs per nucleus",
  log_scale = TRUE
)

p2 <- make_summary_plot(
  sample_qc,
  yvar = "median_nGene",
  title = "nGenes",
  ylab = "Median genes per nucleus",
  log_scale = TRUE
)

p3 <- make_summary_plot(
  sample_qc,
  yvar = "median_pct_mt",
  title = "% mitochondrial",
  ylab = "Median mitochondrial reads (%)",
  log_scale = FALSE
)

p4 <- make_summary_plot(
  sample_qc,
  yvar = "n_cells",
  title = "Nuclei per sample",
  ylab = "Number of nuclei",
  log_scale = FALSE
)

# 7) Combine
combined <- (p1 | p2 | p3 | p4) +
  plot_layout(widths = c(1, 1, 1, 1))

# 8) Save
ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS4A-D_QC_metrics.pdf"),
  plot = combined & theme(text = element_text(family = "Arial")),
  width = 5.8369,
  height = 2.6266,
  device = cairo_pdf
)

df %>%
  summarise(
    n_cells       = n(),
    median_nUMI   = median(nCount_RNA, na.rm = TRUE),
    median_nGene  = median(nFeature_RNA, na.rm = TRUE),
    median_pct_mt = median(percent.mt, na.rm = TRUE)
  )


### Fig. S4 - XX vs XY genotyping (S4E) ###

# release the previous section before loading this one, or the accumulated
# Seurat objects get the process killed partway through.
rm(list = ls()); invisible(gc())  # sections are self-contained (see header):

library(Seurat)
library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

# Same object as the QC section above (previously inherited from it)
fcg <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/doubletless.rds")
# Drop scale.data before subsetting: it is a dense layer over all 466,412
# nuclei, subset() copies it, and the process is killed partway through. Only
# the counts and data layers are read below, so this changes nothing plotted.
fcg[["RNA"]]$scale.data <- NULL
fcg <- subset(x = fcg, group != "XYT-WT")

# Define chrY genes.
genes_Y <- fcg[["RNA"]][[]] %>%
  dplyr::filter(gene_chr == "chrY", !gene_name %in% c("Sry", "Erdr1y")) %>%
  dplyr::pull(gene_name)
write.csv(genes_Y,
          file = file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper",
                           "figure_source_data", "genes_Y.csv"),
          row.names = FALSE)

# Summarize sample-wise expression.
sample_exprs <- tibble::tibble(
  sample = fcg$sample_name,
  group = fcg$group,
  "Σ(chrY)" = rowSums(Seurat::FetchData(fcg, vars = genes_Y, layer = "counts")),
  "Xist" = Seurat::FetchData(fcg, vars = "Xist", layer = "counts")[, 1],
  "Sry" = Seurat::FetchData(fcg, vars = "Sry", layer = "counts")[, 1]
) %>%
  dplyr::group_by(sample, group) %>%
  dplyr::summarize_all(.funs = sum) %>%
  dplyr::ungroup()

sample_exprs <- sample_exprs %>% filter(group != "XYT-WT")

# Final page size of this panel (mm). It was 148 x 148 - half a page for a
# scatter of 43 samples that occupy two corners of it.
W_S2E <- SUPP$half; H_S2E <- 55

# Fill = gonadal sex, shape = chromosome complement. Every group was drawn as
# shape 21 before, so the legend showed four entries in two colours and XXO
# could not be told apart from XYO.
color_palette <- c(
  "XXO" = "#ED6058",
  "XYO" = "#ED6058",
  "XYT" = "#6D98CB",
  "XXT" = "#6D98CB"
)
shape_palette <- c("XXO" = 21, "XXT" = 21, "XYO" = 24, "XYT" = 24)  # XX circle, XY triangle

x_vals <- sample_exprs$Xist
y_vals <- sample_exprs$`Σ(chrY)`

x_range <- range(x_vals)
y_range <- range(y_vals)

gap_x <- 0.025 * diff(x_range)
gap_y <- 0.025 * diff(y_range)

# Assigned, not auto-printed. A top-level ggplot is printed to the default
# pdf() device, which rejects a non-standard font family with "invalid font
# type" - fcgl_theme_supp() sets Arial, so auto-printing killed the script
# here. Assigning also stops the stray Rplots.pdf these sections used to leave.
p_s2e <- ggplot(
  sample_exprs,
  aes(
    x = Xist,
    y = `Σ(chrY)`,
    fill = group,
    shape = group, # map shape to group
    label = group
  )
) +
  geom_point(size = 2.1, colour = "black", stroke = 0.25) +
  scale_fill_manual(values = color_palette) +
  scale_shape_manual(values = shape_palette) +
  labs(
    x = "Xist expression",
    y = "Y-linked gene expression",
    fill = NULL,
    shape = NULL
  ) + # remove the “shape” legend title
  coord_cartesian(
    xlim = c(x_range[1] - gap_x, 110000),
    ylim = c(y_range[1] - gap_y, y_range[2] + gap_y)
  ) +
  # counts in thousands: "100000" is six digits of axis label on a 70 mm panel
  scale_x_continuous(breaks = c(0, 50000, 100000), labels = c("0", "50k", "100k")) +
  scale_y_continuous(breaks = c(0, 10000, 20000, 30000), labels = c("0", "10k", "20k", "30k")) +
  fcgl_theme_supp() +
  theme(
    legend.position = c(0.86, 0.76),
    legend.text     = element_text(size = FCG$legend_text),
    legend.key.size = unit(3.2, "mm"),
    legend.background = element_blank(),
    legend.spacing.y = unit(0, "mm"),
    axis.title      = element_text(size = FCG$axis_title),
    axis.text       = element_text(size = FCG$axis_text, colour = "black")
  )

ggsave(file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS4E_XX_vs_XY_genotyping.pdf"),
       plot = p_s2e + theme(text = element_text(family = "Arial")),
       width = W_S2E / 25.4, height = H_S2E / 25.4, device = cairo_pdf)


### Fig. S4 - Assemble full figure (supp_figures/FigureS4.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S4"))
