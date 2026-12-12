### Figure S6 panels ###
#
# Cell-type proportions, pathway enrichment, hormone receptor expression by cell type.
#
# Sections in this file:
#   S6A
#   S6B
#   S6C (added 2026-12-01; writes Table S8)
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS6*.pdf, assembled into
# supp_figures/FigureS6.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S6 - Cell type proportions stacked bar plot (S6A) ###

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
library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggpubr)
library(patchwork)

# do_BarPlot reads only metadata, but holding the full 466,412-nucleus object
# while SCpubr copies it gets this script killed. Take the metadata, release
# the object, and hand SCpubr a metadata-only stand-in: same plot, ~1/100th the
# memory.
fcg <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/annotated.rds")
fcg$cell_type <- Seurat::Idents(fcg)
n_cells_s2i <- ncol(fcg)
# Keep every nucleus but only two features: do_BarPlot reads metadata only, and
# holding the full expression matrix while SCpubr copies the object gets this
# script killed. Feature subsetting leaves metadata and identities untouched.
fcg <- fcg[1:2, ]
invisible(gc())
stopifnot(ncol(fcg) == n_cells_s2i)

# Drawn directly rather than through SCpubr::do_BarPlot. do_BarPlot returned a
# patchwork with no legend and the raw column names as axis titles
# ("gonadal_type", "allosome_type"), and at 148 x 111 mm four bars filled a
# third of the page. Going through ggplot gives the legend, real axis titles
# and a panel that is 100 x 55 mm.
W_S2I <- 100; H_S2I <- 55

# same cell-type colours as the S2G PCA above
ct_cols_s2i <- c("Hepatocytes" = "#C51B5A", "Endothelial cells" = "#9C7A0C",
                 "Immune cells" = "#159A48", "Stellate cells" = "#1B9CC0",
                 "Cholangiocytes" = "#8E44AD")

meta_s2i <- fcg@meta.data %>%
  mutate(cell_type = factor(as.character(cell_type), levels = names(ct_cols_s2i)))
stopifnot(!anyNA(meta_s2i$cell_type), nrow(meta_s2i) == n_cells_s2i)

bars_s2i <- function(var, xlab, lab_map) {
  d <- meta_s2i %>%
    count(grp = .data[[var]], cell_type) %>%
    group_by(grp) %>%
    mutate(p = n / sum(n)) %>%
    ungroup()
  ggplot(d, aes(x = grp, y = p, fill = cell_type)) +
    geom_col(width = 0.72, colour = "black", linewidth = 0.2) +
    scale_fill_manual(values = ct_cols_s2i, name = NULL, drop = FALSE) +
    scale_x_discrete(labels = lab_map) +
    scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1),
                       labels = c("0", "", "0.5", "", "1"), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = xlab, y = "Proportion of nuclei") +
    fcgl_theme_supp() +
    theme(axis.text = element_text(size = FCG$axis_text, colour = "black"),
          axis.title = element_text(size = FCG$axis_title))
}

p_gonad <- bars_s2i("gonadal_type", "Gonadal sex",
                    c(Ovaries = "Gonadal\nfemale", Testes = "Gonadal\nmale"))
p_allosome <- bars_s2i("allosome_type", "Chromosomal sex", c(XX = "XX", XY = "XY"))

combined <- (p_gonad | p_allosome) +
  plot_layout(guides = "collect", axis_titles = "collect_y") &
  theme(text = element_text(family = "Arial"),
        legend.text = element_text(size = FCG$legend_text),
        legend.key.size = unit(3, "mm"))

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS6A_celltype_proportions_gonad_vs_allosome.pdf"),
  plot   = combined,
  width = W_S2I / 25.4,
  height = H_S2I / 25.4,
  # without cairo_pdf the default device cannot embed Arial and silently
  # substitutes Helvetica
  device = cairo_pdf
)

# -----------------------------------------
# Per-sample Immune proportions for testing
# -----------------------------------------
meta <- fcg@meta.data %>%
  select(sample_name, cell_type, gonadal_type, allosome_type)

# number of Immune cells and total cells per sample
immune_counts <- meta %>%
  group_by(sample_name) %>%
  summarise(
    immune_n = sum(cell_type == "Immune cells"),
    total_n = n(),
    prop_immune = immune_n / total_n,
    gonadal_type = first(gonadal_type),
    allosome_type = first(allosome_type),
    .groups = "drop"
  )

# -----------------------------------------
# Wilcoxon test: gonadal_type
# -----------------------------------------
p_immune_gonad <- ggplot(
  immune_counts,
  aes(x = gonadal_type, y = prop_immune, fill = gonadal_type)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.35, color = "black") +
  geom_jitter(aes(color = gonadal_type), width = 0.15, size = 3, alpha = 0.85) +
  ylab("Immune cell proportion per sample") +
  xlab(NULL) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = FCG$axis_text),
    axis.title = element_text(size = FCG$axis_title)
  ) +
  stat_compare_means(
    method  = "wilcox.test",
    label   = "p.format",
    hide.ns = FALSE
  )

# not printed: this is a diagnostic, and a top-level print in a batch run only
# writes a stray Rplots.pdf next to the working directory
invisible(p_immune_gonad)

immune_counts %>%
  group_by(gonadal_type) %>%
  summarise(median_prop = median(prop_immune)) %>%
  tidyr::pivot_wider(names_from = gonadal_type, values_from = median_prop) %>%
  mutate(
    diff_absolute = Ovaries - Testes,
    diff_percent = (Ovaries - Testes) / Testes * 100
  )


### Fig. S6 - Pathway enrichment heatmap (S6B) ###

# release the previous section before loading this one, or the accumulated
# Seurat objects get the process killed partway through.
rm(list = ls()); invisible(gc())  # sections are self-contained (see header):

# decoupleR ulm scores (GO gene sets, MSigDB m5 v2023.2, minsize = 5) on the
# per-cell-type limma t-values, contrast "Testes vs Ovaries" (positive = higher
# with testes), from Aurelien's pathway_scores_df_all.RData (02_fcg_pseudobulk_analysis.R,
# steps 6/7B). The five GO terms are those his step 7B picks (best |score| match
# of each pattern); pathway_enrichment_heatmap_focused.pdf uses the data range,
# here the fixed -20..20 colour range of the published panel.
#   ribosome                       = GOCC_RIBOSOMAL_SUBUNIT
#   immune response                = GOBP_REGULATION_OF_IMMUNE_RESPONSE
#   estrogen 2 hydroxylase         = GOMF_ESTROGEN_2_HYDROXYLASE_ACTIVITY
#   testosterone 16a hydroxylase   = GOMF_TESTOSTERONE_16_ALPHA_HYDROXYLASE_ACTIVITY
#   testosterone 16b hydroxylase   = GOMF_TESTOSTERONE_16_BETA_HYDROXYLASE_ACTIVITY

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/pathway_scores_df_all.RData")
pr <- as.data.frame(pathway_results)
pr <- pr[grepl("^Testes vs Ovaries_tval_", pr$condition), ]

terms <- c(GOCC_RIBOSOMAL_SUBUNIT = "ribosome",
           GOBP_REGULATION_OF_IMMUNE_RESPONSE = "immune response",
           GOMF_ESTROGEN_2_HYDROXYLASE_ACTIVITY = "estrogen 2 hydroxylase",
           GOMF_TESTOSTERONE_16_ALPHA_HYDROXYLASE_ACTIVITY = "testosterone 16α hydroxylase",
           GOMF_TESTOSTERONE_16_BETA_HYDROXYLASE_ACTIVITY = "testosterone 16β hydroxylase")
cell_types <- c(Hepatocytes = "Hep", `Endothelial cells` = "End", `Immune cells` = "Imm",
                `Stellate cells` = "Ste", Cholangiocytes = "Cho")

d <- pr[pr$source %in% names(terms), c("source", "condition", "score")]
d$pathway <- factor(terms[d$source], levels = rev(terms))
d$ct <- factor(cell_types[sub("^Testes vs Ovaries_tval_", "", d$condition)], levels = cell_types)
stopifnot(nrow(d) == 25)
print(round(xtabs(score ~ pathway + ct, d), 2))

# heatmap, row labels and colour bar drawn on one numeric canvas
# (cells 1 x 1; rows labelled on the right; bar +20 = Testes (top) to -20 = Ovaries (bottom))
d$x <- as.integer(d$ct)
d$y <- as.integer(d$pathway)
rows <- data.frame(y = seq_along(levels(d$pathway)), label = levels(d$pathway))
bx <- 15.3                                   # colour bar x centre
by <- function(v) 3 + v / 20 * 2.5          # score -> canvas y (bar spans rows 0.5..5.5)
bar <- data.frame(v = seq(-20, 20, length.out = 201))
bar$y <- by(bar$v)

p <- ggplot() +
  geom_tile(data = d, aes(x, y, fill = score), colour = "grey80", linewidth = 0.3) +
  geom_tile(data = bar, aes(bx, y, fill = v), width = 0.45, height = diff(bar$y[1:2]) * 1.01) +
  annotate("rect", xmin = bx - 0.225, xmax = bx + 0.225, ymin = 0.5, ymax = 5.5, fill = NA,
           colour = "black", linewidth = 0.3) +
  annotate("segment", x = bx + 0.225, xend = bx + 0.4, y = by(c(-20, 0, 20)), yend = by(c(-20, 0, 20)),
           linewidth = 0.3) +
  annotate("text", x = bx + 0.55, y = by(c(-20, 0, 20)), label = c("−20", "0", "20"), hjust = 0,
           family = "Arial", size = pt(FCG$annot_small)) +
  annotate("text", x = bx, y = c(6.1, -0.1), label = c("Gonadal male", "Gonadal female"), colour = c("royalblue3", "red"),
           family = "Arial", size = pt(FCG$annot_small)) +
  geom_text(data = rows, aes(5.65, y, label = label), hjust = 0, family = "Arial", size = pt(FCG$annot_small)) +
  geom_text(data = data.frame(x = seq_along(cell_types), label = cell_types), aes(x + 0.15, 0.3, label = label),
            angle = 45, hjust = 1, vjust = 1, family = "Arial", size = pt(FCG$annot_small)) +
  scale_fill_gradient2(low = "red", mid = "white", high = "royalblue3", midpoint = 0,
                       limits = c(-20, 20), oob = scales::squish) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  # x out to 18.4, not 16.6: the colour-bar end labels are centred on the bar at
  # x = 15.3, and "Gonadal female" ran off the right edge of the canvas
  coord_fixed(xlim = c(0.5, 18.4), ylim = c(-0.9, 6.5), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(legend.position = "none", plot.margin = margin(2, 4, 6, 4))

# coord_fixed, so the page must keep the 17.9 : 7.4 aspect of the canvas or the
# panel letterboxes inside it
W_S2J <- 80; H_S2J <- 40
ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS6B_pathway_enrichment_heatmap.pdf",
       p, width = W_S2J / 25.4, height = H_S2J / 25.4, device = cairo_pdf)


### Fig. S6 - Hormone receptor expression by liver cell type (S6C) ###
#
# Added 2026-12-01 for Reviewer 1 minor point 2 / Reviewer 2 point 2 (direct
# vs GH-mediated route; the binding overlap and GH-responsive TFs are
# S7E-F, this panel sits in S6 because S7 has no room). Expression of the growth hormone receptor (Ghr) and the
# sex steroid receptors (Esr1, Ar, Esr2, Gper1) in each liver cell type of the
# 43 FCG mice, from the raw-count AggregateExpression pseudobulks
# (fcg_sci/fcg_pseudobulks.rds, one pseudobulk per mouse and cell type). CPM per
# pseudobulk = counts / total counts of that pseudobulk x 1e6 (all genes, no
# filtering; filterByExpr + TMM changes hepatocyte values by < 1%). Points: mice;
# black line: mean; colour: gonadal sex (red Ovaries, blue Testes). y: log10 scale with
# CPM + 0.1, so zero counts sit at the bottom.
# Table: figure_source_data/TableS8_hormone_receptor_expression_by_celltype.csv
#   (mean, SD and n per cell type x gonadal sex, and all mice pooled).
# NOTE (numbers, computed): hepatocytes, all 43 mice, mean CPM: Ghr 7,433,
# Esr1 412, Ar 76, Esr2 0.2, Gper1 0.1 (Ovaries / Testes: Ghr 6,766 / 8,070;
# Esr1 628 / 206; Ar 91 / 62). Esr1 is highest in stellate cells relative to
# Ghr (506 CPM). Values of 9,068 / 506 / 93 CPM in a letter draft (2026-12-01)
# are not reproduced by this or any other FCG / GDX pseudobulk object.

rm(list = ls()); invisible(gc())  # sections are self-contained (see header)

library(Seurat)
library(edgeR)
library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

rec_s6c <- c("Ghr", "Esr1", "Ar", "Esr2", "Gper1")
ct_s6c <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")

pb_s6c <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_pseudobulks.rds")
md_s6c <- pb_s6c@meta.data
cnt_s6c <- SeuratObject::LayerData(pb_s6c, assay = "RNA", layer = "counts")
rm(pb_s6c)
stopifnot(all(rec_s6c %in% rownames(cnt_s6c)), setequal(unique(md_s6c$cell_type), ct_s6c),
          length(unique(md_s6c$sample_name)) == 43)
cpm_s6c <- as.matrix(cpm(cnt_s6c)[rec_s6c, ])
long_s6c <- data.frame(
  pseudobulk = rep(colnames(cpm_s6c), each = length(rec_s6c)),
  gene = rep(rec_s6c, ncol(cpm_s6c)),
  cpm = as.vector(cpm_s6c)
)
long_s6c <- cbind(long_s6c, md_s6c[long_s6c$pseudobulk, c("sample_name", "cell_type", "gonadal_type")])
long_s6c$gene <- factor(long_s6c$gene, levels = rec_s6c)
long_s6c$cell_type <- factor(long_s6c$cell_type, levels = ct_s6c)
long_s6c$gonadal_type <- factor(long_s6c$gonadal_type, levels = c("Ovaries", "Testes"))

## ---- table ----
summ_s6c <- function(d) d %>% summarise(n_mice = n(), mean_cpm = mean(cpm), sd_cpm = sd(cpm), median_cpm = median(cpm), .groups = "drop")
tab_s6c <- bind_rows(
  long_s6c %>% group_by(cell_type, gene) %>% summ_s6c() %>% mutate(gonadal_type = "All"),
  long_s6c %>% group_by(cell_type, gonadal_type, gene) %>% summ_s6c() %>% mutate(gonadal_type = as.character(gonadal_type))
) %>% select(cell_type, gonadal_type, gene, n_mice, mean_cpm, sd_cpm, median_cpm) %>%
  arrange(cell_type, factor(gonadal_type, levels = c("All", "Ovaries", "Testes")), gene) %>%
  mutate(across(c(mean_cpm, sd_cpm, median_cpm), ~ signif(.x, 4)))
print(as.data.frame(tab_s6c %>% filter(cell_type == "Hepatocytes")))
write.csv(tab_s6c, "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/TableS8_hormone_receptor_expression_by_celltype.csv",
          row.names = FALSE)

## ---- plot ----
mean_s6c <- long_s6c %>% group_by(cell_type, gonadal_type, gene) %>% summarise(cpm = mean(cpm), .groups = "drop")
dodge_s6c <- position_dodge(width = 0.75)
p_s6c <- ggplot(long_s6c, aes(gene, cpm + 0.1, colour = gonadal_type, fill = gonadal_type)) +
  # mean as a horizontal line, not a bar: on a log axis bars start at 1 and
  # values below 1 hang downwards
  geom_errorbar(data = mean_s6c, aes(ymin = cpm + 0.1, ymax = cpm + 0.1), position = dodge_s6c,
                width = 0.6, linewidth = 0.45, colour = "black") +
  geom_point(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.75, seed = 1),
             size = 0.35, stroke = 0, alpha = 0.8) +
  facet_grid(. ~ cell_type) +
  scale_colour_manual(values = c(Ovaries = "#e54141", Testes = "#4173d8"), name = NULL) +
  scale_fill_manual(values = c(Ovaries = "#e54141", Testes = "#4173d8"), name = NULL) +
  scale_y_log10(breaks = c(0.1, 1, 10, 100, 1000, 10000), labels = c("0", "1", "10", "100", "1,000", "10,000")) +
  coord_cartesian(ylim = c(0.1, 3e4), expand = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1)), fill = "none") +
  labs(x = NULL, y = "Counts per million") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.text.x = element_text(face = "italic", angle = 45, hjust = 1, vjust = 1),
    axis.title = element_text(size = FCG$axis_title),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.text = element_text(size = FCG$axis_text),
    strip.background = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = FCG$axis_text),
    legend.key.size = unit(2.5, "mm"),
    legend.margin = margin(0, 0, -4, 0),
    panel.spacing.x = unit(2, "mm"),
    plot.margin = margin(2, 4, 2, 2)
  )

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS6C_hormone_receptor_expression_by_celltype.pdf",
  plot = p_s6c,
  width = SUPP$full / 25.4,
  height = 52 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S6 - Assemble full figure (supp_figures/FigureS6.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S6"))
