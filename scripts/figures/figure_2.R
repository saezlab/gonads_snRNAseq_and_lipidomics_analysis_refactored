### Figure 2 panels ###
#
# Sections in this file:
#   Fig. 2 - PC1 ridgeline XX vs XY (2B)
#   Fig. 2 - Hepatocyte volcano XY vs XX (2B)
#   Fig. 2 - PC1 ridgeline Ovaries vs Testes (2C)
#   Fig. 2 - Hepatocyte volcano Testes vs Ovaries (2C)
#   Fig. 2 - FCG vs gonadectomy gonadal sex bias (2D)
#   Fig. 2 - Xenium hepatocyte sex DE, gdg genes (2F)
#   Fig. 2 - Human liver snRNA-seq comparison (2H-K)
#
# 2A/2E/2H are schematics and 2G microscopy (not plotted in R). 2B-2D use the
# shipped pseudobulk CSVs / saved limma results of the analysis repository
# (workflow 02); 2F uses the collaborator's Xenium DE table; 2I-K use the human
# cohorts from preprocessing_04_human_snrnaseq.R.
#
# Panel letters follow the manuscript Figure 2 legend (A-K) and the Results
# citation "Figure 2D, 2I-K". The human row was lettered I-L until 26 Nov 2026,
# which put it one letter ahead of the manuscript.
#
# Supplementary panels are in figure_s*.R. Each section loads its own libraries
# and data, so every section can be run on its own. There is no shared preamble.


### Fig. 2 - PC1 ridgeline XX vs XY (2B) ###

# PC1 of the per-cell-type pseudobulk PCA (one PCA per cell type, prcomp on the
# shipped scaled pseudobulk matrix, center = TRUE), as in Aurelien's
# 02_fcg_pseudobulk_analysis.R (step 2, joyplot_PC1_by_allosome_type.pdf).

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

library(dplyr)
library(ggplot2)
library(ggridges)
library(ggtext)

repo <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored"

# scaled pseudobulk matrix (split in three CSVs, merged by gene)
rna <- Reduce(function(a, b) merge(a, b, by = "gene"),
              lapply(1:3, function(i) as.data.frame(readr::read_csv(file.path(repo, "data/RNA", paste0("scaled_RNA_", i, ".csv")), show_col_types = FALSE))))
rownames(rna) <- rna$gene
rna <- rna[, -1]

# metadata: RNA sample sheet merged with the mouse overview (adds allosome_type)
overview <- as.data.frame(readxl::read_excel(file.path(repo, "data/Suppl_Table_1_OverviewData.xlsx")))[, -4]
meta <- as.data.frame(readr::read_csv(file.path(repo, "data/RNA/meta_data_df.csv"), show_col_types = FALSE))
meta$key <- gsub("-", "_", meta$sample_name)
overview$key <- gsub("-", "_", overview$sequencing_name)
meta <- merge(meta, overview, by = "key")

cell_types <- c(Hepatocytes = "Hep", `Endothelial cells` = "End", `Immune cells` = "Imm",
                `Stellate cells` = "Ste", Cholangiocytes = "Cho")
ct_cols <- c(Hep = "#C51B5A", End = "#9C7A0C", Imm = "#159A48", Ste = "#1B9CC0", Cho = "#8E44AD")

pc1 <- bind_rows(lapply(names(cell_types), function(ct) {
  tg <- meta[meta$cell_type == ct, ]
  m <- rna[, colnames(rna) %in% tg$sample]
  pca <- prcomp(t(m), center = TRUE)
  data.frame(sample = rownames(pca$x), PC1 = pca$x[, 1]) %>%
    inner_join(tg, by = "sample") %>%
    mutate(ct = cell_types[[ct]])
}))
pc1$ct <- factor(pc1$ct, levels = rev(cell_types))
print(table(pc1$ct, pc1$allosome_type))

p <- ggplot(pc1, aes(x = PC1, y = ct, fill = allosome_type)) +
  geom_density_ridges(scale = 0.9, alpha = 0.7, colour = NA) +
  scale_fill_manual(values = c(XX = "#e54141", XY = "#4173d8")) +
  scale_x_continuous(breaks = c(-100, 0, 100), labels = c("\u2212100", "0", "100")) +
  scale_y_discrete(labels = function(x) sprintf("<span style='color:%s'>%s</span>", ct_cols[x], x),
                   expand = expansion(add = c(0.25, 1.2))) +
  # x view as in the published panel (crops the Cho XX bump near PC1 = +170)
  coord_cartesian(xlim = c(-122, 132)) +
  annotate("text", x = -50, y = 6.0, label = "XX", colour = "#e54141", family = "Arial", size = 9 / .pt * 1.25) +
  annotate("text", x = 80, y = 6.0, label = "XY", colour = "#4173d8", family = "Arial", size = 9 / .pt * 1.25) +
  labs(x = "PC1 score", y = NULL) +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(legend.position = "none",
        panel.grid.major.y = element_line(colour = "black", linewidth = 0.4),
        axis.line.x = element_blank(),
        axis.text.x = element_text(size = 9, colour = "black"),
        axis.title.x = element_text(size = 10),
        axis.text.y = element_markdown(size = 9, family = "Arial", vjust = 0),
        axis.ticks = element_line(colour = "black"))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels/Fig2B_PC1_ridgeline_XX_vs_XY.pdf",
       p, width = 1.9, height = 2.1, device = cairo_pdf)


### Fig. 2 - Hepatocyte volcano XY vs XX (2B) ###

# limma pseudobulk DE (hepatocytes, XY vs XX) from Aurelien's regenerated
# ttop_full_list.RData (02_fcg_pseudobulk_analysis.R, step 3). Plotting follows his
# volcano_nice(): raw P.Value capped at -log10 = 25, asymptotic threshold curves
# y = |-log10(0.05) - 1 + x / (x -/+ vAss)| with vAss = ceiling(max|logFC|) / 10,
# points coloured only if above the curve.

library(ggplot2)

load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData")
tt <- ttop_full_list[["XY vs XX"]][["Hepatocytes"]]
tt <- tt[complete.cases(tt), ]
tt$P.Value <- ifelse(-log10(tt$P.Value) > 25, 10^-25, tt$P.Value)
tt$y <- -log10(tt$P.Value)

hAss <- -log10(0.05)
xlimAbs <- ceiling(max(abs(tt$logFC)))
vAss <- xlimAbs / 10
xneg <- function(x) abs(hAss - 1 + x / (x + vAss))
xpos <- function(x) abs(hAss - 1 + x / (x - vAss))
tt$col <- "ns"
tt$col[tt$logFC < -vAss & tt$y > xneg(tt$logFC)] <- "down"
tt$col[tt$logFC > vAss & tt$y > xpos(tt$logFC)] <- "up"
tt <- tt[order(tt$col != "ns"), ]
print(table(tt$col))

ymax <- 25 * 1.05
xs_neg <- seq(-xlimAbs, -vAss - 1e-4, length.out = 4000)
xs_pos <- seq(vAss + 1e-4, xlimAbs, length.out = 4000)
curves <- rbind(data.frame(x = xs_neg, y = xneg(xs_neg), side = "neg"),
                data.frame(x = xs_pos, y = xpos(xs_pos), side = "pos"))
curves <- curves[curves$y <= ymax, ]

# label positions placed by hand to match the assembled figure
lab <- data.frame(
  gene  = c("Xist", "Tsix", "Kdm6a", "Kdm5d", "Uty", "Ddx3y"),
  lx    = c(-2.55, -2.65, -1.6, 1.55, 2.4, 2.15),
  ly    = c(23.1, 18.3, 15.0, 25.6, 25.6, 23.0),
  hjust = c(0, 0, 0, 1, 0, 0),
  seg   = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)
)
lab <- merge(lab, data.frame(gene = tt$ID, px = tt$logFC, py = tt$y), by.x = "gene", by.y = "gene")
lab$col <- ifelse(lab$px < 0, "#e54141", "#4173d8")
lab$sx <- lab$lx + ifelse(lab$hjust == 1, 0.04, -0.04)

p <- ggplot(tt, aes(logFC, y)) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  geom_line(data = curves, aes(x, y, group = side), colour = "black", linewidth = 0.45) +
  geom_segment(data = lab[lab$seg, ], aes(x = px, y = py, xend = sx, yend = ly), colour = lab$col[lab$seg], linewidth = 0.3) +
  geom_text(data = lab, aes(x = lx, y = ly, label = gene, hjust = hjust), colour = lab$col,
            family = "Arial", fontface = "italic", size = 7.5 / .pt) +
  annotate("text", x = c(-xlimAbs, xlimAbs) * 0.92, y = -4.9, label = c("XX", "XY"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = 9 / .pt) +
  scale_colour_manual(values = c(ns = "grey65", down = "#e54141", up = "#4173d8")) +
  scale_x_continuous(breaks = c(-2, 0, 2), labels = c("−2", "0", "2")) +
  scale_y_continuous(breaks = seq(0, 25, 5), labels = c("0", "", "", "", "", "25")) +
  coord_cartesian(xlim = c(-xlimAbs, xlimAbs), ylim = c(0, 25), clip = "off") +
  labs(x = "log2FC", y = "-log10(p-value)") +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(legend.position = "none",
        axis.text = element_text(size = 9, colour = "black"),
        axis.title = element_text(size = 10),
        axis.title.x = element_text(margin = margin(t = 2)),
        plot.margin = margin(8, 6, 4, 4))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels/Fig2B_volcano_hepatocytes_XY_vs_XX.pdf",
       p, width = 2.0, height = 2.1, device = cairo_pdf)


### Fig. 2 - PC1 ridgeline Ovaries vs Testes (2C) ###

# PC1 of the per-cell-type pseudobulk PCA (one PCA per cell type, prcomp on the
# shipped scaled pseudobulk matrix, center = TRUE), as in Aurelien's
# 02_fcg_pseudobulk_analysis.R (step 2, joyplot_PC1_by_gonadal_type.pdf).

library(dplyr)
library(ggplot2)
library(ggridges)
library(ggtext)

repo <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored"

# scaled pseudobulk matrix (split in three CSVs, merged by gene)
rna <- Reduce(function(a, b) merge(a, b, by = "gene"),
              lapply(1:3, function(i) as.data.frame(readr::read_csv(file.path(repo, "data/RNA", paste0("scaled_RNA_", i, ".csv")), show_col_types = FALSE))))
rownames(rna) <- rna$gene
rna <- rna[, -1]

# metadata: RNA sample sheet merged with the mouse overview (as in load_metadata())
overview <- as.data.frame(readxl::read_excel(file.path(repo, "data/Suppl_Table_1_OverviewData.xlsx")))[, -4]
meta <- as.data.frame(readr::read_csv(file.path(repo, "data/RNA/meta_data_df.csv"), show_col_types = FALSE))
meta$key <- gsub("-", "_", meta$sample_name)
overview$key <- gsub("-", "_", overview$sequencing_name)
meta <- merge(meta, overview, by = "key")

cell_types <- c(Hepatocytes = "Hep", `Endothelial cells` = "End", `Immune cells` = "Imm",
                `Stellate cells` = "Ste", Cholangiocytes = "Cho")
ct_cols <- c(Hep = "#C51B5A", End = "#9C7A0C", Imm = "#159A48", Ste = "#1B9CC0", Cho = "#8E44AD")

pc1 <- bind_rows(lapply(names(cell_types), function(ct) {
  tg <- meta[meta$cell_type == ct, ]
  m <- rna[, colnames(rna) %in% tg$sample]
  pca <- prcomp(t(m), center = TRUE)
  data.frame(sample = rownames(pca$x), PC1 = pca$x[, 1]) %>%
    inner_join(tg, by = "sample") %>%
    mutate(ct = cell_types[[ct]])
}))
pc1$ct <- factor(pc1$ct, levels = rev(cell_types))
print(table(pc1$ct, pc1$gonadal_type))

p <- ggplot(pc1, aes(x = PC1, y = ct, fill = gonadal_type)) +
  geom_density_ridges(scale = 0.9, alpha = 0.7, colour = NA) +
  scale_fill_manual(values = c(Ovaries = "#e54141", Testes = "#4173d8")) +
  scale_x_continuous(breaks = c(-100, 0, 100), labels = c("\u2212100", "0", "100")) +
  scale_y_discrete(labels = function(x) sprintf("<span style='color:%s'>%s</span>", ct_cols[x], x),
                   expand = expansion(add = c(0.25, 1.2)),
                   sec.axis = dup_axis(name = "Density per cell type", labels = NULL, breaks = NULL)) +
  # x view as in the published panel (crops the Cho XX bump near PC1 = +170)
  coord_cartesian(xlim = c(-122, 132)) +
  # Anchored to the panel edges with hjust, not centred on a fixed x. These
  # coordinates were chosen for "Ovaries"/"Testes"; "Gonadal female" is twice
  # as wide and, centred at x = -78, overlapped its partner and ran off the
  # panel on a 53 mm canvas.
  annotate("text", x = -120, y = 6.0, hjust = 0, vjust = 1, label = "Gonadal\nfemale",
           lineheight = 0.9, colour = "#e54141", family = "Arial", size = 9 / .pt * 1.25) +
  annotate("text", x = 130, y = 6.0, hjust = 1, vjust = 1, label = "Gonadal\nmale",
           lineheight = 0.9, colour = "#4173d8", family = "Arial", size = 9 / .pt * 1.25) +
  labs(x = "PC1 score", y = NULL) +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(legend.position = "none",
        panel.grid.major.y = element_line(colour = "black", linewidth = 0.4),
        axis.line.x = element_blank(),
        axis.text.x = element_text(size = 9, colour = "black"),
        axis.title.x = element_text(size = 10),
        axis.text.y = element_markdown(size = 9, family = "Arial", vjust = 0),
        axis.title.y.right = element_text(size = 10, angle = -90),
        axis.line.y.right = element_blank(),
        axis.ticks = element_line(colour = "black"))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels/Fig2C_PC1_ridgeline_Ovaries_vs_Testes.pdf",
       p, width = 2.1, height = 2.1, device = cairo_pdf)


### Fig. 2 - Hepatocyte volcano Testes vs Ovaries (2C) ###

# limma pseudobulk DE (hepatocytes, Testes vs Ovaries) from Aurelien's regenerated
# ttop_full_list.RData (02_fcg_pseudobulk_analysis.R, step 3). Plotting follows his
# volcano_nice(): raw P.Value capped at -log10 = 25, asymptotic threshold curves
# y = |-log10(0.05) - 1 + x / (x -/+ vAss)| with vAss = ceiling(max|logFC|) / 10,
# points coloured only if above the curve.

library(ggplot2)

load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData")
tt <- ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
tt <- tt[complete.cases(tt), ]
tt$P.Value <- ifelse(-log10(tt$P.Value) > 25, 10^-25, tt$P.Value)
tt$y <- -log10(tt$P.Value)

hAss <- -log10(0.05)
xlimAbs <- ceiling(max(abs(tt$logFC)))
vAss <- xlimAbs / 10
xneg <- function(x) abs(hAss - 1 + x / (x + vAss))
xpos <- function(x) abs(hAss - 1 + x / (x - vAss))
tt$col <- "ns"
tt$col[tt$logFC < -vAss & tt$y > xneg(tt$logFC)] <- "down"
tt$col[tt$logFC > vAss & tt$y > xpos(tt$logFC)] <- "up"
tt <- tt[order(tt$col != "ns"), ]
print(table(tt$col))

ymax <- 25 * 1.05
xs_neg <- seq(-xlimAbs, -vAss - 1e-4, length.out = 4000)
xs_pos <- seq(vAss + 1e-4, xlimAbs, length.out = 4000)
curves <- rbind(data.frame(x = xs_neg, y = xneg(xs_neg), side = "neg"),
                data.frame(x = xs_pos, y = xpos(xs_pos), side = "pos"))
curves <- curves[curves$y <= ymax, ]

# label positions placed by hand to match the assembled figure
lab <- data.frame(
  gene  = c("Cyp2b13", "Cyp2b9", "Stambpl1", "Mup20", "Slco1a1", "Cyp2d9"),
  lx    = c(-4.3, -2.05, -2.95, 0.4, 0.45, 2.9),
  ly    = c(26.9, 26.9, 21.6, 26.9, 19.6, 22.2),
  hjust = 0,
  sx    = c(NA, -2.1, -0.8, 1.55, 2.5, 3.1),   # segment end at the label
  sy    = c(NA, 26.9, 22.0, 26.9, 20.5, 23.2)
)
lab <- merge(lab, data.frame(gene = tt$ID, px = tt$logFC, py = tt$y), by = "gene")
lab$col <- ifelse(lab$px < 0, "#e54141", "#4173d8")
lab$seg <- !is.na(lab$sx)

p <- ggplot(tt, aes(logFC, y)) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  geom_line(data = curves, aes(x, y, group = side), colour = "black", linewidth = 0.45) +
  geom_segment(data = lab[lab$seg, ], aes(x = px, y = py, xend = sx, yend = sy), colour = lab$col[lab$seg], linewidth = 0.3) +
  geom_text(data = lab, aes(x = lx, y = ly, label = gene, hjust = hjust), colour = lab$col,
            family = "Arial", fontface = "italic", size = 7.5 / .pt) +
  # Two lines, flanking the x title. These sit on the x-title line, and on one
  # line "Gonadal female" and "Gonadal male" are ~25 mm each: on a 53 mm panel
  # they overlapped each other and printed straight through "log2FC".
  # inset to +/-0.84 * xlim: flush to the panel edge, "Gonadal" sat on the same
  # line as the "-4" and "4" tick labels and just touched them. From +/-3.35 it
  # clears the ticks on the outside and "log2FC" on the inside.
  annotate("text", x = c(-xlimAbs, xlimAbs) * 0.84, y = -4.9, hjust = c(0, 1), vjust = 0.5,
           label = c("Gonadal\nfemale", "Gonadal\nmale"), lineheight = 0.9,
           colour = c("#e54141", "#4173d8"), family = "Arial", size = 9 / .pt) +
  scale_colour_manual(values = c(ns = "grey65", down = "#e54141", up = "#4173d8")) +
  scale_x_continuous(breaks = c(-4, 0, 4), labels = c("−4", "0", "4")) +
  scale_y_continuous(breaks = seq(0, 25, 5), labels = c("0", "", "", "", "", "25")) +
  coord_cartesian(xlim = c(-xlimAbs, xlimAbs), ylim = c(0, 25), clip = "off") +
  labs(x = "log2FC", y = "-log10(p-value)") +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(legend.position = "none",
        axis.text = element_text(size = 9, colour = "black"),
        axis.title = element_text(size = 10),
        # pushed down so "log2FC" clears the two-line "Gonadal female" /
        # "Gonadal male" labels beside it: all three share a 40 mm wide
        # plot area and were competing for the same line
        axis.title.x = element_text(margin = margin(t = 11)),
        plot.margin = margin(10, 14, 4, 4))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels/Fig2C_volcano_hepatocytes_Testes_vs_Ovaries.pdf",
       p, width = 2.15, height = 2.1, device = cairo_pdf)


### Fig. 2 - FCG vs gonadectomy gonadal sex bias (2D) ###

# Hepatocyte limma t-values: FCG "Testes vs Ovaries" (tval_full_df.csv) against
# gonadectomy "testes_gonadosectomy" (gdhxr_groups_tval_df.csv = Table S4), as in
# Aurelien's 02_fcg_pseudobulk_analysis.R step 7C. Pearson r on uncapped values;
# for plotting FCG t is capped at +-25 and GDX t at +-10, and the lm fit is drawn
# on the capped values (as in his gdx_validation_comparison.pdf).

library(ggplot2)
library(ggtext)

pb <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk"
gdx <- read.csv(file.path(pb, "gdxrh/gdhxr_groups_tval_df.csv"), check.names = FALSE)
fcg <- read.csv(file.path(pb, "tval_full_df.csv"), check.names = FALSE)
d <- merge(gdx[, c("ID", "testes_gonadosectomy")], fcg[, c("ID", "Testes vs Ovaries_tval_Hepatocytes")], by = "ID")
names(d) <- c("ID", "gdx", "fcg")
r <- cor(d$fcg, d$gdx, use = "complete.obs")
cat("genes:", nrow(d), " Pearson r =", round(r, 3), "\n")

d$col <- ifelse(d$fcg < 0, "female", "male")
d$fcg <- pmin(pmax(d$fcg, -25), 25)
d$gdx <- pmin(pmax(d$gdx, -10), 10)
fit <- coef(lm(gdx ~ fcg, data = d))

# label positions placed by hand to match the assembled figure
lab <- data.frame(
  gene  = c("Cyp2b9", "Cyp2b13", "Stambpl1", "Cyp2d9", "Slco1a1", "Mup20"),
  lx    = c(-20.5, -20.5, -27.5, 16.5, 3.5, 19.5),
  ly    = c(9.8, 8.4, 1.2, -1.4, -9.0, -8.9),
  sx    = c(-20.8, -20.8, -24.8, 24.8, 13.8, 24.0),   # segment end at the label
  sy    = c(9.8, 8.4, 1.8, -2.0, -8.6, -9.4)
)
lab <- merge(lab, d[, c("ID", "fcg", "gdx", "col")], by.x = "gene", by.y = "ID")
lab$colour <- ifelse(lab$col == "female", "#e54141", "#4173d8")

rx <- 13.8
p <- ggplot(d, aes(fcg, gdx)) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = "grey40",
              linewidth = 0.45) +
  geom_segment(data = lab, aes(x = fcg, y = gdx, xend = sx, yend = sy), colour = lab$colour, linewidth = 0.3) +
  geom_text(data = lab, aes(x = lx, y = ly, label = gene), colour = lab$colour, hjust = 0,
            family = "Arial", fontface = "italic", size = 8 / .pt) +
  annotate("segment", x = rx, y = fit[1] + fit[2] * rx, xend = 16.6, yend = 2.6, linewidth = 0.3) +
  annotate("text", x = 16, y = 3.7, hjust = 0, family = "Arial", size = 9 / .pt,
           label = paste0("italic(r)~'= ", sub("-", "−", sprintf("%.2f", r)), "'"), parse = TRUE) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8")) +
  scale_x_continuous(breaks = c(-20, 0, 20), labels = c("−20", "0", "20")) +
  scale_y_continuous(breaks = c(-10, 0, 10), labels = c("−10", "0", "10")) +
  coord_cartesian(xlim = c(-26, 26), ylim = c(-10.2, 10.2), clip = "off") +
  labs(x = "<b>Four Core Genotypes</b><br>gonadal sex bias (t−value)",
       y = "<b>Gonadectomy</b><br>gonadal sex bias (t−value)") +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(legend.position = "none",
        axis.text = element_text(size = 9, colour = "black"),
        axis.title.x = element_markdown(size = 10, family = "Arial", halign = 0.5, lineheight = 1.15),
        axis.title.y = element_markdown(size = 10, family = "Arial", halign = 0.5, lineheight = 1.15),
        plot.margin = margin(6, 8, 2, 2))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels/Fig2D_FCG_vs_GDX_gonadal_sex_bias.pdf",
       p, width = 2.45, height = 2.3, device = cairo_pdf)


### Fig. 2 - Xenium hepatocyte sex DE, gdg genes (2F) ###

# Collaborator's Xenium DE (all hepatocytes, male vs female; logfoldchanges > 0 =
# male-biased), restricted to the 81 panel genes with Reason == "gdg".
# p column: pvals_adj (as in the collaborator's fcgl_xenium_allheps_volcplot.pdf,
# "-log10padj"); pvals_adj = 0 is set to the 200 cap, -log10(padj) capped at 200.
# logFC is squished into [-5, 5] (only Cyp2b9, -7.9, is affected).
# Thresholds as in 4D: |logFC| > 0.5 (dashed lines) and padj < 0.05; genes passing
# both are coloured. The DE test is the collaborator's cell-level Wilcoxon
# (scanpy rank_genes_groups; workflows/10_xenium_analysis/03_DGE_analysis.py).
# Rotated layout: -log10(p) on a top x axis, logFC on a reversed y axis (female up).

library(ggplot2)

xen <- as.data.frame(readxl::read_excel("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/xenium/Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx",
                                        sheet = "All_Hepatocytes_Sex"))
panel <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/xenium/FCGL_Xenium_Panel.csv")
d <- xen[xen$names %in% panel$Gene[panel$Reason == "gdg"], ]
cat("gdg genes plotted:", nrow(d), "of", sum(panel$Reason == "gdg"), "\n")

pcap <- 200
d$p <- pmin(-log10(d$pvals_adj), pcap)
thr <- 0.5 # |logFC| threshold, as in 4D
d$col <- "ns"
d$col[d$logfoldchanges < -thr & d$pvals_adj < 0.05] <- "female"
d$col[d$logfoldchanges > thr & d$pvals_adj < 0.05] <- "male"
print(table(d$col))
d$fc <- pmin(pmax(d$logfoldchanges, -5), 5)
d <- d[order(d$col != "ns"), ]

# labels: five strongest female- and male-biased genes, stacked left of the capped column
fem <- d[d$col == "female", ]; fem <- fem[order(fem$logfoldchanges), ][1:5, ]
mal <- d[d$col == "male", ];   mal <- mal[order(-mal$logfoldchanges), ][1:5, ]
mal <- mal[order(mal$logfoldchanges), ]
lab <- rbind(data.frame(gene = fem$names, px = fem$p, py = fem$fc, ly = seq(-4.95, -2.75, length.out = 5), colour = "#e54141"),
             data.frame(gene = mal$names, px = mal$p, py = mal$fc, ly = seq(1.9, 4.0, length.out = 5), colour = "#4173d8"))
lab$face <- ifelse(lab$gene %in% c("Cyp2b9", "Nipal1", "C8a", "Slco1a1"), "bold.italic", "italic")
lab$lx <- 140
print(lab[, c("gene", "px", "py")])

p <- ggplot(d, aes(p, fc)) +
  geom_hline(yintercept = c(-thr, thr), linetype = "dashed", colour = "grey10", linewidth = 0.4) +
  geom_segment(data = lab, aes(x = lx + 2, y = ly, xend = px, yend = py), colour = lab$colour, linewidth = 0.3) +
  geom_point(aes(colour = col), size = 2, stroke = 0) +
  geom_text(data = lab, aes(x = lx, y = ly, label = gene), colour = lab$colour, fontface = lab$face,
            hjust = 1, family = "Arial", size = 8.5 / .pt) +
  annotate("text", x = -48, y = c(-3.0, 2.9), label = c("♀", "♂"), colour = c("#e54141", "#4173d8"),
           family = "Arial", size = 16 / .pt) +
  scale_colour_manual(values = c(ns = "grey65", female = "#e54141", male = "#4173d8")) +
  scale_x_continuous(position = "top", breaks = c(0, 50, 100, 150, 200), labels = c("0", "", "100", "", "200"),
                     expand = expansion(mult = c(0.03, 0.08))) +
  # full logFC range -5..5 (female up), as in the assembled panel
  scale_y_reverse(limits = c(5, -5), breaks = c(-5, -2.5, 0, 2.5, 5), labels = c("\u22125", "", "0", "", "5"),
                  expand = expansion(mult = 0.02)) +
  coord_cartesian(xlim = c(0, 200), clip = "off") +
  labs(x = "\u2212log10(adjusted p)", y = "logFC") + # values are pvals_adj
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(legend.position = "none",
        axis.text = element_text(size = 9, colour = "black"),
        axis.title = element_text(size = 10),
        axis.title.y = element_text(margin = margin(r = 4)),
        plot.margin = margin(2, 6, 4, 14))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels/Fig2F_Xenium_hepatocyte_sex_DE.pdf",
       p, width = 2.3, height = 3.1, device = cairo_pdf)


### Fig. 2 - Human liver snRNA-seq comparison (2H-K) ###
#
# Third row of Figure 2: does the mouse gonadal sex-biased hepatocyte
# programme appear in human liver, and does it weaken after menopause?
# Bulk hepatocyte contrasts only - the zonation-resolved human results are a
# supplementary figure to Figure 4, where zonation is introduced.
#
# Cohort: single-centre 10x snRNA-seq of 35 non-diseased human livers (Rahman
# et al. 2026, GSE210077), so sex is not confounded with protocol or study.
# Three donor cohorts from preprocessing_04_human_snrnaseq.R, each keeping a
# donor only when their whole banded age sits inside the range:
#   <= 50 y   9 women,  4 men
#   >  50 y  11 women, 11 men
#   all ages 20 women, 15 men
# Mouse and human genes matched through reciprocal one-to-one orthologues with
# sex-linked genes removed; mouse sex-biased genes are |t| > 5.4.
#
#   2H  cartoon of the comparison (schematic, drawn at assembly)
#   2I  fraction of mouse sex-biased genes keeping their direction in human
#   2J  correlation of human sex bias with the mouse gonadal vs chromosomal
#       contrast, in younger and older donors
#   2K  mouse gonadal bias against human sex bias, in younger and older donors
#
# NOTE ON THE COHORTS. These are age bands, not menopausal groups: each band
# holds men and women, and the contrast within it is male vs female. The
# deposit gives banded age only - menopausal status was never recorded - so
# "women over 50 are predominantly post-menopausal" is an inference drawn in
# the text, not a measured variable, and the panels are labelled by age.

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

panel_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels"
hdir2 <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman"

# Final page sizes (mm). The row is 159 mm wide and holds four panels: the 2H
# cartoon (25 mm, drawn at assembly) plus these three, lettered I-K to match the
# manuscript Figure 2 legend and the Results citation "Figure 2D, 2I-K".
# 4 letters x 3.5 mm + 3 gaps x 2 mm leaves 139 mm.
# 2K is the widest: at 38 mm its two scatter facets were only ~19 mm each. The
# row carries a fixed 139 mm of panel width, so widening 2K to 57 mm takes the
# space back from the cartoon and the two summary panels.
W2H_CARTOON <- 18
W2I <- 45; W2J <- 42; W2K <- 68; H2HUM <- 62
MOUSE_SIG_T2 <- 5.4

runs2 <- c("≤50 y" = "age_le50_min20", ">50 y" = "age_gt50_min20")
coh_cols <- c(`≤50 y` = "#e54141", `>50 y` = "#7a7a7a")

## ---- 2I: direction agreement in bulk hepatocytes ----
res2 <- do.call(rbind, lapply(names(runs2), function(r) {
  d <- read.csv(file.path(hdir2, sprintf("human_rahman_mousehuman_sex_overall_%s.csv", runs2[[r]])))
  k <- abs(d$mouse_t) > MOUSE_SIG_T2 & !is.na(d$human_t)
  a <- sum(sign(d$mouse_t[k]) == sign(d$human_t[k])); bt <- binom.test(a, sum(k), 0.5)
  data.frame(cohort = r, n = sum(k), agree = a / sum(k),
             lo = bt$conf.int[1], hi = bt$conf.int[2], p = bt$p.value)
}))
print(res2, digits = 4)

fmt_p2 <- function(p) {
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("italic(P) == '%.1f' %%*%% 10^'%s'", m, sub("-", "−", as.character(e)))
}
res2$plab <- vapply(res2$p, fmt_p2, "")
res2$cohort <- factor(res2$cohort, levels = names(runs2))

p2i <- ggplot(res2, aes(cohort, 100 * agree)) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi, colour = cohort),
                width = 0.16, linewidth = 0.4) +
  geom_point(aes(colour = cohort), size = 1.5) +
  geom_text(aes(y = 100 * hi + 1.2, label = plab), parse = TRUE, vjust = 0,
            family = "Arial", size = pt(FCG$annot_dense)) +
  scale_colour_manual(values = coh_cols, guide = "none") +
  scale_y_continuous(limits = c(48, 70), breaks = seq(50, 65, 5)) +
  labs(x = "Donor age", y = "Mouse sex-biased genes with<br>same direction in human (%)") +
  fcgl_theme() +
  theme(axis.title = element_text(size = FCG$annot_small),
        axis.title.y = ggtext::element_markdown(size = FCG$annot_small, lineheight = 1.1, halign = 0.5),
        axis.text.x = element_text(size = FCG$annot_small, lineheight = 1.0))

fcgl_save(p2i, "Fig2I_human_direction_agreement.pdf", W2I, H2HUM, dir = panel_dir)

## ---- mouse contrasts mapped to human (as the S4C section of figure_s4.R) ----
# The gonadal mapping is checked against the per-gene file that
# preprocessing_04_human_snrnaseq.R wrote, so the two routes cannot drift.
load(file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper",
               "gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current",
               "02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData"))
mt2 <- function(ct) { h <- ttop_full_list[[ct]]$Hepatocytes; setNames(h$t_Hepatocytes, h$ID) }
mouse2 <- list(gonadal = mt2("Testes vs Ovaries"), chromosomal = mt2("XY vs XX"))

X_ESCAPE2 <- c("KDM5C","ZFX","ZRSR2","PUDP","HDHD1","EDA","OPHN1","JPX","FTX",
               "KDM6A","EIF1AX","DDX3X","USP9X","STS","RPS4X","SMC1A","CA5B",
               "TXLNG","ARSD","ARSL","ARSE","PRKX","NLGN4X","TBL1X","ZBED1",
               "CD99","SHOX","ASMTL","P2RY8","AKAP17A","GTPBP6","PLCXD1","DHRSX",
               "ZFX-AS1","XIST","TSIX")
Y_GENES2  <- c("USP9Y","DDX3Y","UTY","KDM5D","EIF1AY","RPS4Y1","RPS4Y2","NLGN4Y",
               "PRKY","TBL1Y","ZFY","TXLNGY","PCDH11Y","TMSB4Y","AMELY","SRY")
is_sex_linked2 <- function(sym)
  grepl("Y$|^TTTY|^LINC00278$|^ZFY|^UTY$|^PRKY$|^TBL1Y$", sym) |
  sym %in% X_ESCAPE2 | sym %in% Y_GENES2

orth2 <- read.csv(file.path(hdir2, "human_rahman_orthologs_resolved.csv"), stringsAsFactors = FALSE)
o1s2 <- orth2[!is.na(orth2$human) & orth2$in_data & orth2$reciprocal, c("mouse", "human")]
o1s2 <- o1s2[!duplicated(o1s2$human) & !duplicated(o1s2$mouse), ]
o1s2 <- o1s2[!is_sex_linked2(o1s2$human), ]

pair2 <- function(run) {
  lim <- read.csv(file.path(hdir2, sprintf("human_rahman_limma_all_contrasts_%s.csv", run)))
  lim <- lim[lim$contrast == "sex_overall", ]
  d <- data.frame(mouse = o1s2$mouse, human = o1s2$human,
                  gonadal = unname(mouse2$gonadal[o1s2$mouse]),
                  chromosomal = unname(mouse2$chromosomal[o1s2$mouse]),
                  human_t = lim$t[match(o1s2$human, lim$gene)])
  d[complete.cases(d), ]
}
pairs2 <- lapply(runs2, pair2)
chk2 <- read.csv(file.path(hdir2, "human_rahman_mouse_human_sexbias_age_le50_min20.csv"))
d50 <- pairs2[[1]]
stopifnot(nrow(chk2) == nrow(d50), setequal(chk2$human, d50$human),
          max(abs(chk2$mouse_t - d50$gonadal[match(chk2$human, d50$human)])) < 1e-8)

## ---- 2J: gonadal vs chromosomal correlation, before and after menopause ----
rho2 <- do.call(rbind, lapply(names(runs2), function(r) {
  d <- pairs2[[r]]
  data.frame(cohort = r, n = nrow(d), contrast = c("Gonadal", "Chromosomal"),
             rho = c(cor(d$gonadal, d$human_t, method = "spearman"),
                     cor(d$chromosomal, d$human_t, method = "spearman")))
}))
print(rho2, digits = 4)
rho2$cohort <- factor(rho2$cohort, levels = names(runs2))
rho2$contrast <- factor(rho2$contrast, levels = c("Gonadal", "Chromosomal"))

p2j <- ggplot(rho2, aes(cohort, rho, fill = contrast)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(aes(label = sprintf("%.2f", rho)), position = position_dodge(width = 0.72),
            vjust = -0.45, family = "Arial", size = pt(FCG$annot_small)) +
  scale_fill_manual(values = c(Gonadal = "#333333", Chromosomal = "#bdbdbd"), name = NULL) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_y_continuous(limits = c(0, 0.19), breaks = seq(0, 0.15, 0.05), expand = c(0, 0)) +
  labs(x = "Donor age", y = "Spearman ρ with human sex t") +
  fcgl_theme() +
  theme(axis.title = element_text(size = FCG$annot_small),
        axis.text.x = element_text(size = FCG$annot_small, lineheight = 1.0),
        legend.position = "top", legend.key.size = unit(2.4, "mm"),
        legend.text = element_text(size = FCG$annot_dense),
        legend.margin = margin(0, 0, 0, 0))

fcgl_save(p2j, "Fig2J_human_gonadal_vs_chromosomal.pdf", W2J, H2HUM, dir = panel_dir)

## ---- 2K: mouse gonadal bias vs human sex bias, before and after menopause ----
sc2 <- do.call(rbind, lapply(names(runs2), function(r) {
  d <- pairs2[[r]]; d$cohort <- r
  d$bias <- ifelse(d$gonadal > MOUSE_SIG_T2, "male",
            ifelse(d$gonadal < -MOUSE_SIG_T2, "female", "ns"))
  d
}))
sc2$cohort <- factor(sc2$cohort, levels = names(runs2))
lab2k <- rho2 %>% filter(contrast == "Gonadal") %>%
  mutate(lab = sprintf("ρ = %.2f", rho))

p2k <- ggplot(sc2, aes(gonadal, human_t)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_point(aes(colour = bias), size = 0.35, stroke = 0, alpha = 0.55) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.4) +
  geom_text(data = lab2k, aes(x = -Inf, y = Inf, label = lab), hjust = -0.12, vjust = 1.4,
            inherit.aes = FALSE, family = "Arial", size = pt(FCG$annot_small)) +
  facet_wrap(~cohort, nrow = 1) +
  scale_colour_manual(values = c(ns = "grey78", female = "#e54141", male = "#4173d8"),
                      guide = "none") +
  scale_x_continuous(breaks = c(-20, 0, 20)) +
  coord_cartesian(ylim = c(-6, 6)) +
  labs(x = "Mouse gonadal bias (t)", y = "Human sex bias (t)") +
  fcgl_theme() +
  theme(axis.title = element_text(size = FCG$annot_small),
        strip.text = element_text(size = FCG$annot_small, lineheight = 1.0),
        panel.spacing.x = unit(1.6, "mm"))

fcgl_save(p2k, "Fig2K_human_gonadal_scatter.pdf", W2K, H2HUM, dir = panel_dir)
