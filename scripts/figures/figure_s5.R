### Figure S5 panels ###
#
# Cell-type UMAP, pseudobulk PCA, marker dot plot.
#
# Sections in this file:
#   S5A
#   S5B
#   S5C
#
# S5C computes FindAllMarkers when its cached table is missing: run on the
# cluster (MEM=200G ./run_on_cluster.sh figure_s5.R).
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS5*.pdf, assembled into
# supp_figures/FigureS5.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S5 - Cell type UMAP (S5A) ###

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

library(Seurat)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

fcg <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/annotated.rds")
# as above: scale.data is dense over all nuclei and nothing here reads it
if ("scale.data" %in% SeuratObject::Layers(fcg[["RNA"]])) fcg[["RNA"]]$scale.data <- NULL
Idents(fcg) <- "cell_type"

# Was 148 x 148 mm with no legend and no labels: half a page of coloured blobs
# the reader could not name. Half width, with the cluster names on the plot.
W_S2F <- SUPP$half; H_S2F <- SUPP$half

p_s2f <- SCpubr::do_DimPlot(fcg, pt.size = 0.04, legend.position = "none",
                            label = TRUE, label.box = FALSE, repel = TRUE,
                            label.size = pt(FCG$annot_small))

# SCpubr sets its own font family on every theme element and on the label layer
# (as in the S2I bars below), so override both or the panel comes out Helvetica
p_s2f$theme[] <- lapply(p_s2f$theme, function(e) {
  if (inherits(e, "element_text")) e$family <- "Arial"
  e
})
for (i in seq_along(p_s2f$layers)) {
  if (!is.null(p_s2f$layers[[i]]$aes_params$family)) p_s2f$layers[[i]]$aes_params$family <- "Arial"
}

ggsave(file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS5A_celltype_UMAP.pdf"),
       plot = p_s2f + theme(text = element_text(family = "Arial")),
       width = W_S2F / 25.4, height = H_S2F / 25.4, device = cairo_pdf)


### Fig. S5 - PCA all cell types (S5B) ###

# release the previous section before loading this one, or the accumulated
# Seurat objects get the process killed partway through.
rm(list = ls()); invisible(gc())  # sections are self-contained (see header):

# PCA of all 215 pseudobulk samples (5 cell types x 43 FCG mice) on the shipped
# scaled pseudobulk matrix (complete genes, prcomp center = TRUE, no scaling),
# as in Aurelien's 01_data_preparation_qc.R (nicePCA -> qc/PCA_all_samples_by_celltype.pdf,
# PC1 14.25 %, PC2 10.86 %). Axis labels use the rounded percentages.

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

repo <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored"

rna <- Reduce(function(a, b) merge(a, b, by = "gene"),
              lapply(1:3, function(i) as.data.frame(readr::read_csv(file.path(repo, "data/RNA", paste0("scaled_RNA_", i, ".csv")), show_col_types = FALSE))))
rownames(rna) <- rna$gene
rna <- rna[, -1]
meta <- as.data.frame(readr::read_csv(file.path(repo, "data/RNA/meta_data_df.csv"), show_col_types = FALSE))

pca <- prcomp(t(rna[complete.cases(rna), ]), center = TRUE)
ev <- 100 * pca$sdev^2 / sum(pca$sdev^2)
cat("explained variance PC1-3 (%):", round(ev[1:3], 2), "\n")

cell_types <- c(Hepatocytes = "Hep", `Endothelial cells` = "End", `Immune cells` = "Imm",
                `Stellate cells` = "Ste", Cholangiocytes = "Cho")
ct_cols <- c(Hep = "#C51B5A", End = "#9C7A0C", Imm = "#159A48", Ste = "#1B9CC0", Cho = "#8E44AD")

d <- data.frame(sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2]) %>%
  inner_join(meta[, c("sample", "cell_type")], by = "sample") %>%
  mutate(ct = factor(cell_types[cell_type], levels = cell_types))
print(table(d$ct))

# cell-type labels: placed by hand next to each cluster (cluster centroids printed)
print(d %>% group_by(ct) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2)))
lab <- data.frame(ct = c("Hep", "Imm", "Cho", "End", "Ste"),
                  x  = c(-82, 62, -60, 64, -12),
                  y  = c(52, 90, -24, -22, -72))

p <- ggplot(d, aes(PC1, PC2, colour = ct)) +
  geom_point(size = 1.3, alpha = 0.6, stroke = 0) +
  geom_text(data = lab, aes(x, y, label = ct, colour = ct), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = ct_cols) +
  scale_x_continuous(breaks = c(-50, 0, 50), labels = c("−50", "0", "50")) +
  scale_y_continuous(breaks = c(-50, 0, 50), labels = c("−50", "0", "50")) +
  labs(x = sprintf("PC1 (%.0f%%)", ev[1]), y = sprintf("PC2 (%.0f%%)", ev[2])) +
  fcgl_theme_supp() +
  theme(legend.position = "none",
        axis.text = element_text(size = FCG$axis_text, colour = "black"),
        axis.title = element_text(size = FCG$axis_title),
        plot.margin = margin(4, 6, 4, 4))

# Was 43 x 41 mm - the quarter-width slot, too narrow for five labelled
# clusters and two axis titles. Half width, beside the UMAP.
ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS5B_PCA_all_celltypes.pdf",
       p, width = SUPP$half / 25.4, height = 60 / 25.4, device = cairo_pdf)


### Fig. S5 - Cluster markers dot plot (S5C) ###

# release the previous section before loading this one, or the accumulated
# Seurat objects get the process killed partway through.
rm(list = ls()); invisible(gc())  # sections are self-contained (see header):

library(Seurat)
library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

# Marker table: FindAllMarkers on the annotated cell types (Idents = cell_type),
# positive markers only, Wilcoxon test, at most 10,000 nuclei per cell type
# (max.cells.per.ident, random.seed = 1). Changed 2026-12-01: until then the
# panel was a placeholder, because FindAllMarkers over all 466,412 nuclei
# exhausted memory and the section only drew the panel from a cache in
# fcg_sci/ that never existed. The table is now computed here when missing and
# cached in figure_source_data/ (not in the cohort folder fcg_sci/). Heavy:
# run through run_on_cluster.sh (MEM=200G).
# Panel: top 5 markers per cell type by avg_log2FC among genes with avg_log2FC > 1
# detected in >= 50% of that cell type's nuclei (without the detection floor
# every adjusted p is 0 and the ranking picks rare genes such as ccdc198 at 14%);
# dot size = % expressing nuclei, shade = average scaled expression, over all
# nuclei. Landscape, full width (a 174 mm portrait column overflowed the page).
markers_cache <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/FigS5C_celltype_markers.csv"
fcg <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/annotated.rds")
# as above: scale.data is dense over all nuclei and nothing here reads it
if ("scale.data" %in% SeuratObject::Layers(fcg[["RNA"]])) fcg[["RNA"]]$scale.data <- NULL
Idents(fcg) <- "cell_type"
if (!file.exists(markers_cache)) {
  cluster_markers <- FindAllMarkers(fcg, only.pos = TRUE, max.cells.per.ident = 10000, random.seed = 1)
  write.csv(cluster_markers, markers_cache, row.names = FALSE)
}
cluster_markers <- read.csv(markers_cache)
print(table(cluster_markers$cluster))
cluster_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1, pct.1 >= 0.5) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 5) %>%
  ungroup() -> top5
print(as.data.frame(top5[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]))
# Dot plot data from Seurat::DotPlot (average scaled expression and % expressing
# per cell type), drawn in ggplot with the paper theme: SCpubr::do_DotPlot used
# ~14 pt text, which cut the facet strips and overlapped the gene names.
ct_s5c <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")
top5$cluster <- factor(top5$cluster, levels = ct_s5c)
top5 <- top5[order(top5$cluster), ]
dp_s5c <- Seurat::DotPlot(fcg, features = unique(top5$gene), group.by = "cell_type")$data
dp_s5c$marker_of <- factor(top5$cluster[match(dp_s5c$features.plot, top5$gene)], levels = ct_s5c)
dp_s5c$id <- factor(dp_s5c$id, levels = rev(ct_s5c))
dp_s5c$features.plot <- factor(dp_s5c$features.plot, levels = unique(top5$gene))
p_s5c <- ggplot(dp_s5c, aes(features.plot, id)) +
  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, stroke = 0.2, colour = "black") +
  facet_grid(. ~ marker_of, scales = "free_x", space = "free_x") +
  scale_size_area(max_size = 3, breaks = c(25, 50, 75), name = "% expressing") +
  scale_fill_gradient(low = "white", high = "black", name = "Scaled\nexpression") +
  labs(x = NULL, y = NULL) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.text.x = element_text(face = "italic", angle = 45, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.text = element_text(size = FCG$axis_text),
    strip.background = element_blank(),
    panel.spacing.x = unit(1.5, "mm"),
    legend.title = element_text(size = FCG$axis_text),
    legend.text = element_text(size = FCG$axis_text),
    legend.key.size = unit(3, "mm"),
    plot.margin = margin(2, 2, 2, 2)
  )
ggsave(file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS5C_cluster_markers_dotplot.pdf"),
       plot = p_s5c, width = SUPP$full / 25.4, height = 52 / 25.4, device = cairo_pdf)


### Fig. S5 - Assemble full figure (supp_figures/FigureS5.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S5"))
