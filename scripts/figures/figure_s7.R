### Figure S7 panels ###
#
# Proteomics, hepatocyte volcano, Xenium panel genes, gonad x chromosome model, AR/ERa binding, GH-responsive TFs.
#
# Sections in this file:
#   S7A
#   S7B
#   S7C
#   S7D
#   S7E
#   S7F
#   GSE36514 LERKO reanalysis (no panel; added 2026-12-01)
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS7*.pdf, assembled into
# supp_figures/FigureS7.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S7 - Proteomics vs FCG gonadal sex bias (S7A) ###

# Hepatocyte limma t-values, FCG "Testes vs Ovaries" (RNA) against bulk-liver
# proteomics limma t-values (WT male vs female, TMT; VSN-normalised), from Aurelien's
# proteomics_rna_concordance.csv (02_fcg_pseudobulk_analysis.R, step 10;
# proteo_validation_comparison.pdf). Pearson r on uncapped values; for plotting the
# RNA t is capped at +-25 and the protein t at +-30, and the lm fit is drawn on the
# capped values (as in his plot).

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

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

d <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv")
r <- cor.test(d$RNA, d$proteo)
cat("genes:", nrow(d), " Pearson r =", round(r$estimate, 3), " p =", format(r$p.value, digits = 3), "\n")

d$col <- ifelse(d$RNA < 0, "female", "male")
d$RNA <- pmin(pmax(d$RNA, -25), 25)
d$proteo <- pmin(pmax(d$proteo, -30), 30)

p <- ggplot(d, aes(RNA, proteo)) +
  geom_point(aes(colour = col), size = 0.9, stroke = 0, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = "grey40",
              linewidth = 0.45) +
  annotate("text", x = -24, y = 27, hjust = 0, family = "Arial", size = pt(FCG$annot_small),
           label = sprintf("Pearson r = %.2f", r$estimate)) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8")) +
  scale_x_continuous(breaks = c(-20, 0, 20), labels = c("−20", "0", "20")) +
  scale_y_continuous(breaks = c(-20, 0, 20), labels = c("−20", "0", "20")) +
  coord_cartesian(xlim = c(-25, 25), ylim = c(-30, 30)) +
  labs(x = fcgl_wrap("Four Core Genotypes gonad effect size (t−value)",
                     SUPP$third, size = FCG$axis_text, axis_mm = 11),
       y = "Protein effect size (t−value)") +
  fcgl_theme_supp() +
  theme(legend.position = "none",
        axis.text = element_text(size = FCG$axis_text, colour = "black"),
        axis.title = element_text(size = FCG$axis_title),
        plot.margin = margin(6, 8, 2, 2))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS7A_proteomics_vs_FCG_gonadal_sex_bias.pdf",
       p, width = 1.7094, height = 1.7094, device = cairo_pdf)


### Fig. S7 - Hepatocyte volcano XXT vs XXO (S7B) ###

# limma pseudobulk DE (hepatocytes, contrast named "XXT vs XXO") from Aurelien's
# ttop_full_list.RData (02_fcg_pseudobulk_analysis.R, step 3; volcano_XXT_vs_XXO_Hepatocytes.pdf).
# SIGN: since the 9 December 2026 contrast fix (contrasts named, not indexed), the
# stored logFC is XXT - XXO (Cyp2b9 -2.85, Cyp2d9 +2.87), so x = log2FC XXT vs XXO
# (positive = higher in XXT/testes, blue) without any flip.
# Plotting as volcano_nice(): raw P.Value capped at -log10 = 25, threshold curves
# y = |-log10(0.05) - 1 + x / (x -/+ vAss)| with vAss = ceiling(max|logFC|) / 10.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData")
tt <- ttop_full_list[["XXT vs XXO"]][["Hepatocytes"]]
tt <- tt[complete.cases(tt), ]
stopifnot(tt$logFC[tt$ID == "Cyp2b9"] < 0) # stored as XXT - XXO
tt$P.Value <- ifelse(-log10(tt$P.Value) > 25, 10^-25, tt$P.Value)
tt$y <- -log10(tt$P.Value)
print(tt[tt$ID %in% c("Cyp2b9", "Cyp2d9", "Mup20"), c("ID", "logFC", "P.Value")])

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

p <- ggplot(tt, aes(logFC, y)) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  geom_line(data = curves, aes(x, y, group = side), colour = "black", linewidth = 0.45) +
  annotate("text", x = c(-xlimAbs, xlimAbs) * 0.9, y = 23.5, label = c("XXO", "XXT"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(ns = "grey65", down = "#e54141", up = "#4173d8")) +
  scale_x_continuous(breaks = c(-4, -2, 0, 2, 4), labels = c("−4", "−2", "0", "2", "4")) +
  scale_y_continuous(breaks = seq(0, 25, 5), labels = c("0", "", "", "", "", "25")) +
  coord_cartesian(xlim = c(-xlimAbs, xlimAbs), ylim = c(0, 25), clip = "off") +
  labs(title = "Hepatocytes XXT vs XXO", x = "log2 fold change", y = "−log10(p−value)") +
  fcgl_theme_supp() +
  theme(legend.position = "none",
        plot.title = element_text(size = FCG$plot_title, hjust = 0.5),
        axis.text = element_text(size = FCG$axis_text, colour = "black"),
        axis.title = element_text(size = FCG$axis_title),
        axis.title.x = element_text(margin = margin(t = 2)),
        plot.margin = margin(4, 8, 4, 4))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS7B_volcano_hepatocytes_XXT_vs_XXO.pdf",
       p, width = 1.7094, height = 1.8322, device = cairo_pdf)


### Fig. S7 - Xenium panel genes in sci-RNA-seq (S7C) ###

# FCG sci-RNA-seq hepatocyte limma DE, contrast "Testes vs Ovaries" (positive logFC
# = higher with testes), restricted to the Xenium panel genes that are not cell type
# markers (80 gdg + 2 xci + Ar = 84; 81 present in the pseudobulk matrix), as in
# Aurelien's 02_fcg_pseudobulk_analysis.R step 7D (xenium_validation_volcano.pdf,
# volcano_nice_xenium + coord_flip). Raw P.Value, threshold curves as volcano_nice()
# (vAss = ceiling(max|logFC|) / 10 = 0.4); rotated: -log10(p) on x, logFC on y.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

repo <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored"
load(file.path(repo, "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData"))
panel <- read.csv(file.path(repo, "support/FCGL_Xenium_Panel.csv"))
genes <- panel$Gene[panel$Reason != "cell type marker"]
tt <- ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
d <- tt[tt$ID %in% genes, ]
d <- d[complete.cases(d), ]
cat("panel genes:", length(genes), " plotted:", nrow(d), " missing:", paste(setdiff(genes, d$ID), collapse = ", "), "\n")
d$y <- -log10(d$P.Value)

hAss <- -log10(0.05)
xlimAbs <- ceiling(max(abs(d$logFC)))
vAss <- xlimAbs / 10
xneg <- function(x) abs(hAss - 1 + x / (x + vAss))
xpos <- function(x) abs(hAss - 1 + x / (x - vAss))
d$col <- "ns"
d$col[d$logFC < -vAss & d$y > xneg(d$logFC)] <- "female"
d$col[d$logFC > vAss & d$y > xpos(d$logFC)] <- "male"
d <- d[order(d$col != "ns"), ]
print(table(d$col))

xmax <- 40
fs_neg <- seq(-xlimAbs, -vAss - 1e-4, length.out = 4000)
fs_pos <- seq(vAss + 1e-4, xlimAbs, length.out = 4000)
curves <- rbind(data.frame(fc = fs_neg, p = xneg(fs_neg), side = "neg"),
                data.frame(fc = fs_pos, p = xpos(fs_pos), side = "pos"))
curves <- curves[curves$p <= xmax, ]

# labels as in Aurelien's plot (Slco1a1, C8a, Nipal1, Cyp2b9); positions placed by hand
lab <- data.frame(gene = c("Slco1a1", "C8a", "Nipal1", "Cyp2b9"),
                  lx   = c(26, 26, 26, 32),
                  ly   = c(3.3, 1.5, -1.9, -3.6))
lab <- merge(lab, data.frame(gene = d$ID, px = d$y, py = d$logFC), by = "gene")
lab$colour <- ifelse(lab$py < 0, "#e54141", "#4173d8")
print(lab)

p <- ggplot(d, aes(y, logFC)) +
  geom_path(data = curves, aes(p, fc, group = side), colour = "black", linewidth = 0.45) +
  geom_point(aes(colour = col), size = 1.4, stroke = 0, alpha = 0.8) +
  geom_segment(data = lab, aes(x = px, y = py, xend = lx, yend = ly), colour = lab$colour, linewidth = 0.3) +
  geom_text(data = lab, aes(x = lx, y = ly, label = gene), colour = lab$colour, hjust = -0.05,
            vjust = ifelse(lab$py < 0, 1.1, -0.2), family = "Arial", fontface = "italic", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(ns = "grey65", female = "#e54141", male = "#4173d8")) +
  scale_x_continuous(breaks = seq(0, 40, 10)) +
  scale_y_continuous(breaks = c(-4, -2, 0, 2, 4), labels = c("−4", "−2", "0", "2", "4")) +
  coord_cartesian(xlim = c(0, xmax), ylim = c(-xlimAbs, xlimAbs), clip = "off") +
  labs(x = "−log10(p−value)", y = "logFC") +
  fcgl_theme_supp() +
  theme(legend.position = "none",
        axis.text = element_text(size = FCG$axis_text, colour = "black"),
        axis.title = element_text(size = FCG$axis_title),
        plot.margin = margin(4, 14, 4, 4))

ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS7C_Xenium_panel_genes_sciRNAseq.pdf",
       p, width = 1.7094, height = 1.7861, device = cairo_pdf)


### Fig. S7 - Gonad x chromosome interaction model for hepatocyte genes (S7D) ###
#
# Gene-expression analogue of the lipid interaction model (Fig. S2D; Table S4).
# Data as in Aurelien's 02_fcg_pseudobulk_analysis.R steps 1 and 3
# (load_rna_data() + load_metadata() + run_differential_analysis_multi_celltype()):
# the scaled hepatocyte pseudobulk matrix data/RNA/scaled_RNA_{1,2,3}.csv
# (20,123 genes; 43 FCG mice: 10 XXO, 11 XXT, 11 XYO, 11 XYT), limma on the
# scaled values with no further filtering. Instead of his two-group contrasts,
# limma is fitted with design ~ gonad * chromosome with SUM-TO-ZERO coding
# (contr.sum; Ovaries/XX = +1, Testes/XY = -1), so each main effect is averaged
# over the two levels of the other factor. Main-effect coefficients are
# multiplied by -2 (logFC = Testes - Ovaries and XY - XX; t signs flip only);
# the interaction coefficient is multiplied by 4, i.e. logFC =
# (XYT - XYO) - (XXT - XXO) (t sign unchanged; positive = testes effect larger
# in XY). No saved result for this model exists in the analysis repo; it is
# computed here. Per-gene results are written to figure_source_data/
# S3D_gonad_x_chromosome_hepatocytes.csv (source data for Table S17).
# x: gonad main-effect t; y: chromosome main-effect t (left, pseudo-log axis,
# because Xist and the Y genes reach |t| > 50) and gonad x chromosome
# interaction t (right, linear). Coloured: nominal p < 0.05 for the y term.
# Dashed lines: |t| at p = 0.05 (moderated t df).
# NOTE (numbers, computed): gonad 29.7% of genes p < 0.05 (5,976 / 20,123),
# 4,069 at FDR < 0.05, max |t| 51.7 (Cyp2b9); chromosome 4.3% (866), 30 at
# FDR < 0.05, max |t| 148.9 (Xist; then Uty, Eif2s3y, Kdm5d, Ddx3y); interaction
# 5.8% (1,164), 2 at FDR < 0.05 (Sult5a1, Zap70), max |t| 6.0 (Sult5a1).

library(dplyr)
library(readr)
library(readxl)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

repo_s3d <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored"

## ---- data (load_rna_data() + load_metadata() of workflow 02) ----
rna_s3d <- as.data.frame(read_csv(file.path(repo_s3d, "data/RNA/scaled_RNA_1.csv"), show_col_types = FALSE))
for (i in 2:3) {
  rna_s3d <- merge(rna_s3d, as.data.frame(read_csv(file.path(repo_s3d, sprintf("data/RNA/scaled_RNA_%d.csv", i)),
                                                   show_col_types = FALSE)), by = "gene")
}
rownames(rna_s3d) <- rna_s3d$gene
rna_s3d <- rna_s3d[, -1]
ov_s3d <- as.data.frame(read_excel(file.path(repo_s3d, "data/Suppl_Table_1_OverviewData.xlsx")))[, -4]
md_s3d <- as.data.frame(read_csv(file.path(repo_s3d, "data/RNA/meta_data_df.csv"), show_col_types = FALSE))
md_s3d$key <- gsub("-", "_", md_s3d$sample_name)
ov_s3d$key <- gsub("-", "_", ov_s3d$sequencing_name)
meta_s3d <- merge(md_s3d, ov_s3d, by = "key") %>% filter(cell_type == "Hepatocytes")
m_s3d <- as.matrix(rna_s3d[, meta_s3d$sample])
stopifnot(all(dim(m_s3d) == c(20123, 43)), all(is.finite(m_s3d)),
          length(unique(meta_s3d$sample_name)) == 43)
print(table(meta_s3d$group, meta_s3d$allosome_type))
rm(rna_s3d)

## ---- limma: ~ gonad * chromosome, sum-to-zero coding ----
gon_s3d <- factor(meta_s3d$gonadal_type, levels = c("Ovaries", "Testes"))
chr_s3d <- factor(meta_s3d$allosome_type, levels = c("XX", "XY"))
des_s3d <- model.matrix(~ gon_s3d * chr_s3d, contrasts.arg = list(gon_s3d = contr.sum, chr_s3d = contr.sum))
fit_s3d <- eBayes(lmFit(m_s3d, des_s3d))
terms_s3d <- c(gonad = "gon_s3d1", chromosome = "chr_s3d1", interaction = "gon_s3d1:chr_s3d1")
res_s3d <- data.frame(
  ID = rownames(m_s3d),
  AveExpr = fit_s3d$Amean,
  logFC_gonad = -2 * fit_s3d$coefficients[, terms_s3d["gonad"]],
  t_gonad = -fit_s3d$t[, terms_s3d["gonad"]],
  P_gonad = fit_s3d$p.value[, terms_s3d["gonad"]],
  logFC_chromosome = -2 * fit_s3d$coefficients[, terms_s3d["chromosome"]],
  t_chromosome = -fit_s3d$t[, terms_s3d["chromosome"]],
  P_chromosome = fit_s3d$p.value[, terms_s3d["chromosome"]],
  logFC_interaction = 4 * fit_s3d$coefficients[, terms_s3d["interaction"]],
  t_interaction = fit_s3d$t[, terms_s3d["interaction"]],
  P_interaction = fit_s3d$p.value[, terms_s3d["interaction"]]
)
res_s3d$FDR_gonad <- p.adjust(res_s3d$P_gonad, "BH")
res_s3d$FDR_chromosome <- p.adjust(res_s3d$P_chromosome, "BH")
res_s3d$FDR_interaction <- p.adjust(res_s3d$P_interaction, "BH")

# sign check: model logFC against cell-mean differences (exact for the 2x2 cell means)
cm_s3d <- sapply(c("XXO", "XXT", "XYO", "XYT"), function(g) rowMeans(m_s3d[, meta_s3d$group == g]))
stopifnot(
  isTRUE(all.equal(unname(res_s3d$logFC_gonad), unname(((cm_s3d[, "XXT"] - cm_s3d[, "XXO"]) + (cm_s3d[, "XYT"] - cm_s3d[, "XYO"])) / 2))),
  isTRUE(all.equal(unname(res_s3d$logFC_chromosome), unname(((cm_s3d[, "XYO"] - cm_s3d[, "XXO"]) + (cm_s3d[, "XYT"] - cm_s3d[, "XXT"])) / 2))),
  isTRUE(all.equal(unname(res_s3d$logFC_interaction), unname((cm_s3d[, "XYT"] - cm_s3d[, "XYO"]) - (cm_s3d[, "XXT"] - cm_s3d[, "XXO"])))),
  res_s3d$t_chromosome[res_s3d$ID == "Xist"] < 0, res_s3d$t_gonad[res_s3d$ID == "Cyp2b9"] < 0
)

summ_s3d <- data.frame(
  term = c("gonad", "chromosome", "interaction"),
  n_p05 = sapply(c("P_gonad", "P_chromosome", "P_interaction"), function(v) sum(res_s3d[[v]] < 0.05)),
  pct_p05 = sapply(c("P_gonad", "P_chromosome", "P_interaction"), function(v) 100 * mean(res_s3d[[v]] < 0.05)),
  n_fdr05 = sapply(c("FDR_gonad", "FDR_chromosome", "FDR_interaction"), function(v) sum(res_s3d[[v]] < 0.05)),
  pct_fdr05 = sapply(c("FDR_gonad", "FDR_chromosome", "FDR_interaction"), function(v) 100 * mean(res_s3d[[v]] < 0.05)),
  max_abs_t = sapply(c("t_gonad", "t_chromosome", "t_interaction"), function(v) max(abs(res_s3d[[v]]))),
  top_gene = sapply(c("t_gonad", "t_chromosome", "t_interaction"), function(v) res_s3d$ID[which.max(abs(res_s3d[[v]]))]),
  row.names = NULL
)
print(summ_s3d)
cat("Chromosome FDR < 0.05:", paste(res_s3d$ID[order(res_s3d$P_chromosome)][seq_len(summ_s3d$n_fdr05[2])], collapse = ", "), "\n")
cat("Interaction FDR < 0.05:", paste(res_s3d$ID[res_s3d$FDR_interaction < 0.05], collapse = ", "), "\n")

write.csv(res_s3d[order(res_s3d$P_interaction), ],
          "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/S3D_gonad_x_chromosome_hepatocytes.csv",
          row.names = FALSE)

tcrit_s3d <- qt(0.975, fit_s3d$df.total[1])
stopifnot(length(unique(round(fit_s3d$df.total, 6))) == 1)

minus_s3d <- function(v) gsub("-", "−", format(v, trim = TRUE, big.mark = ","))
fmt_s3d <- function(s) {
  sprintf("p < 0.05: %.1f%% (%s)\nFDR < 0.05: %.2f%% (%s)\nmax |t| = %.1f (%s)",
          s$pct_p05, format(s$n_p05, big.mark = ","), s$pct_fdr05, format(s$n_fdr05, big.mark = ","),
          s$max_abs_t, s$top_gene)
}
gon_txt_s3d <- sprintf("Gonad: p < 0.05 %.1f%%, FDR < 0.05 %.1f%% (%s), max |t| %.1f",
                       summ_s3d$pct_p05[1], summ_s3d$pct_fdr05[1], format(summ_s3d$n_fdr05[1], big.mark = ","),
                       summ_s3d$max_abs_t[1])

theme_s3d <- fcgl_theme_supp() +
  theme(
    plot.title = element_text(size = FCG$plot_title, hjust = 0.5, margin = margin(b = 4)),
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    plot.margin = margin(4, 8, 4, 4)
  )

pts_s3d <- function(y, p) {
  d <- data.frame(ID = res_s3d$ID, x = res_s3d$t_gonad, y = y,
                  col = ifelse(p >= 0.05, "ns", ifelse(y < 0, "neg", "pos")))
  d[order(d$col != "ns"), ]
}

# left: chromosome main effect, pseudo-log y axis
d_c_s3d <- pts_s3d(res_s3d$t_chromosome, res_s3d$P_chromosome)
lab_c_s3d <- d_c_s3d[d_c_s3d$ID %in% c("Xist", "Uty", "Eif2s3y", "Kdm5d", "Ddx3y"), ]
lab_c_s3d$lx <- c(Xist = 6, Uty = 12, Eif2s3y = 12, Kdm5d = -16, Ddx3y = -16)[lab_c_s3d$ID]
lab_c_s3d$colour <- ifelse(lab_c_s3d$y < 0, "#e54141", "#4173d8")
p_c_s3d <- ggplot(d_c_s3d, aes(x, y)) +
  geom_hline(yintercept = c(-tcrit_s3d, tcrit_s3d), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_point(aes(colour = col), size = 0.7, stroke = 0) +
  geom_segment(data = lab_c_s3d, aes(xend = lx, yend = y), colour = lab_c_s3d$colour, linewidth = 0.25) +
  geom_text(data = lab_c_s3d, aes(x = lx, label = ID), colour = lab_c_s3d$colour,
            hjust = ifelse(lab_c_s3d$lx > lab_c_s3d$x, -0.08, 1.08), family = "Arial", fontface = "italic",
            size = pt(FCG$annot_small)) +
  annotate("text", x = -56, y = 300, hjust = 0, vjust = 1, label = fmt_s3d(summ_s3d[2, ]), family = "Arial",
           size = pt(FCG$annot_small), lineheight = 0.95) +
  annotate("text", x = 31, y = c(-300, 300), hjust = 1, vjust = c(0, 1), label = c("XX", "XY"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(ns = "grey65", neg = "#e54141", pos = "#4173d8"), guide = "none") +
  scale_x_continuous(breaks = c(-40, -20, 0, 20), labels = minus_s3d) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(-100, -10, 0, 10, 100), labels = minus_s3d) +
  coord_cartesian(xlim = c(-56, 31), ylim = c(-300, 300), expand = FALSE) +
  labs(title = "Chromosome main effect", x = "t (gonadal male vs female)",
       y = "Chromosome t (XY vs XX), pseudo-log") +
  theme_s3d

# right: interaction, linear y axis
d_i_s3d <- pts_s3d(res_s3d$t_interaction, res_s3d$P_interaction)
p_i_s3d <- ggplot(d_i_s3d, aes(x, y)) +
  geom_hline(yintercept = c(-tcrit_s3d, tcrit_s3d), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_point(aes(colour = col), size = 0.7, stroke = 0) +
  annotate("text", x = -56, y = 8.6, hjust = 0, vjust = 1, label = fmt_s3d(summ_s3d[3, ]), family = "Arial",
           size = pt(FCG$annot_small), lineheight = 0.95) +
  annotate("text", x = 31, y = c(-8.6, 8.6), hjust = 1, vjust = c(0, 1), label = c("negative", "positive"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(ns = "grey65", neg = "#e54141", pos = "#4173d8"), guide = "none") +
  scale_x_continuous(breaks = c(-40, -20, 0, 20), labels = minus_s3d) +
  scale_y_continuous(breaks = c(-6, -3, 0, 3, 6), labels = minus_s3d) +
  coord_cartesian(xlim = c(-56, 31), ylim = c(-8.6, 8.6), expand = FALSE) +
  labs(title = "Gonad × chromosome", x = "t (gonadal male vs female)",
       y = "Interaction t (gonad × chromosome)") +
  theme_s3d

p_s3d <- (p_c_s3d + p_i_s3d) +
  plot_annotation(caption = gon_txt_s3d,
                  theme = theme(plot.caption = element_text(family = "Arial", size = FCG$annot_small, hjust = 0.5)))

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS7D_gonad_x_chromosome_hepatocytes.pdf",
  plot = p_s3d,
  width = 5.8369,
  height = 2.9760,
  units = "in",
  device = cairo_pdf
)


### Fig. S7 - AR and ERα binding at sex-biased genes (S7E) ###
#
# Liver AR and ERα ChIP-seq from Li et al. 2012 (Cell 148:72-83; ArrayExpress
# E-MTAB-805), the data set Zheng et al. 2018 (Mol Cell Endocrinol 471:33-41) used for
# their AR/ERα target genes. Peak files (GLITR, mm9) of the untreated wild-type
# (Foxa1/2 floxed, no Cre) controls: ERα = female liver "FER"
# (kkzl_183_1_rd_v_pool_p5_glitr.gz, FDR 0.5%), AR = male liver "MAR"
# (kkzl_183_3_rd_v_pool_1_glitr.gz, FDR 1%). Provenance and sha256:
# figure_source_data/published/E-MTAB-805/PROVENANCE.md.
# Peaks are lifted mm9 -> mm10 (UCSC mm9ToMm10.over.chain.gz) and assigned to
# genes with ONE fixed rule: a gene carries a site if any peak overlaps its locus
# (GENCODE vM23 gene start-end, all loci with that gene_name) extended by 10 kb on
# both sides. The gene table is cached once from the GTF
# (published/annotation/gencode_vM23_genes_mm10.tsv.gz; see PROVENANCE.md there).
# Gene universe: the 20,123 genes of the hepatocyte pseudobulk limma
# ("Testes vs Ovaries", ttop_full_list.RData); genes whose symbol is not a
# GENCODE vM23 gene_name are dropped ("matched"). Sex-biased = adj.P.Val < 0.05
# (male-biased logFC > 0 = higher with testes). Fisher exact test (two-sided):
# sex-biased (or male- / female-biased) vs all other matched expressed genes.
# Fold enrichment = % with site in the set / % in all matched expressed genes.
# Per-gene table: figure_source_data/TableS7_AR_ERa_binding_overlap.csv.
# NOTE (numbers, computed): 19,584 / 20,123 expressed genes matched; 4,042 / 4,103
# sex-biased (2,694 male, 1,348 female). AR: 22.1% of expressed vs 28.1% of
# sex-biased (1,137), 1.27-fold, p = 6.7e-24 (male 28.1%, female 28.1%). ERa: 46.7%
# vs 57.2% (2,314), 1.23-fold, p = 3.5e-51 (male 56.9%, female 58.0%).
# The manuscript text (3,955 matched; AR 866 = 21.9%, ERa 896 = 22.7%; background
# 19.6% / 20.2%; 1.12-fold; p = 2.6e-5 / 3.9e-6) is NOT reproduced: its rule/gene
# lists (presumably the Zheng et al. 2018 target gene lists, not published as files)
# are unknown. Alternative rules checked outside this script (not plotted):
# nearest TSS <= 50 kb AR 12.4% -> 15.9% (1.28x), ERa 31.4% -> 38.6% (1.23x);
# TSS +- 1 kb AR 1.9% -> 2.6% (1.35x), ERa 8.1% -> 11.1% (1.37x).

library(GenomicRanges)
library(rtracklayer)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

pub_s3e <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/published"
ann_s3e <- file.path(pub_s3e, "annotation")
flank_s3e <- 10000

## ---- gene table (GENCODE vM23, mm10), cached ----
genes_tsv_s3e <- file.path(ann_s3e, "gencode_vM23_genes_mm10.tsv.gz")
if (!file.exists(genes_tsv_s3e)) {
  gtf_s3e <- import(file.path(ann_s3e, "gencode.vM23.annotation.gtf.gz"), feature.type = "gene")
  gt_s3e <- data.frame(gene_id = gtf_s3e$gene_id, gene_name = gtf_s3e$gene_name, gene_type = gtf_s3e$gene_type,
                       chr = as.character(seqnames(gtf_s3e)), start = start(gtf_s3e), end = end(gtf_s3e),
                       strand = as.character(strand(gtf_s3e)))
  con_s3e <- gzfile(genes_tsv_s3e, "w")
  write.table(gt_s3e, con_s3e, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con_s3e)
  rm(gtf_s3e, gt_s3e)
}
gt_s3e <- read.delim(genes_tsv_s3e)
gr_s3e <- GRanges(gt_s3e$chr, IRanges(pmax(1, gt_s3e$start - flank_s3e), gt_s3e$end + flank_s3e),
                  gene_name = gt_s3e$gene_name)

## ---- peaks: mm9 GLITR BED -> mm10 ----
chf_s3e <- tempfile(fileext = ".chain") # import.chain() needs an uncompressed file
writeLines(readLines(gzfile(file.path(ann_s3e, "mm9ToMm10.over.chain.gz"))), chf_s3e)
chain_s3e <- import.chain(chf_s3e)
unlink(chf_s3e)
read_peaks_s3e <- function(f) {
  b <- read.delim(gzfile(f), header = FALSE, skip = 1)[, 1:3]
  # BED: 0-based start
  g <- GRanges(b$V1, IRanges(b$V2 + 1, b$V3))
  l <- liftOver(g, chain_s3e)
  cat(basename(f), ": ", length(g), " peaks (mm9); ", sum(lengths(l) > 0), " lifted to mm10\n", sep = "")
  reduce(unlist(l))
}
dir_s3e <- file.path(pub_s3e, "E-MTAB-805")
pk_s3e <- list(
  AR = read_peaks_s3e(file.path(dir_s3e, "kkzl_183_3_rd_v_pool_1_glitr.gz")),
  ERa = read_peaks_s3e(file.path(dir_s3e, "kkzl_183_1_rd_v_pool_p5_glitr.gz"))
)
site_s3e <- lapply(pk_s3e, function(p) unique(gr_s3e$gene_name[overlapsAny(gr_s3e, p)]))

## ---- expressed genes and sex bias ----
env_s3e <- new.env()
load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData",
     envir = env_s3e)
tt_s3e <- env_s3e$ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
rm(env_s3e)
stopifnot(nrow(tt_s3e) == 20123, sum(tt_s3e$adj.P.Val < 0.05) == 4103)
tab_s3e <- data.frame(
  gene = tt_s3e$ID, logFC_testes_vs_ovaries = tt_s3e$logFC, t = tt_s3e$t_Hepatocytes,
  adj_P = tt_s3e$adj.P.Val,
  bias = ifelse(tt_s3e$adj.P.Val >= 0.05, "none", ifelse(tt_s3e$logFC > 0, "male", "female")),
  matched = tt_s3e$ID %in% gt_s3e$gene_name
)
tab_s3e$AR_site <- ifelse(tab_s3e$matched, tab_s3e$gene %in% site_s3e$AR, NA)
tab_s3e$ERa_site <- ifelse(tab_s3e$matched, tab_s3e$gene %in% site_s3e$ERa, NA)
cat(sprintf("expressed genes: %d; matched to GENCODE vM23: %d; sex-biased: %d (matched %d; male %d, female %d)\n",
            nrow(tab_s3e), sum(tab_s3e$matched), sum(tab_s3e$bias != "none"),
            sum(tab_s3e$bias != "none" & tab_s3e$matched),
            sum(tab_s3e$bias == "male" & tab_s3e$matched), sum(tab_s3e$bias == "female" & tab_s3e$matched)))
write.csv(tab_s3e, "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/TableS7_AR_ERa_binding_overlap.csv",
          row.names = FALSE)

## ---- enrichment ----
m_s3e <- tab_s3e[tab_s3e$matched, ]
sets_s3e <- list(all = rep(TRUE, nrow(m_s3e)), male = m_s3e$bias == "male", female = m_s3e$bias == "female",
                 sexbiased = m_s3e$bias != "none")
st_s3e <- do.call(rbind, lapply(c("AR", "ERa"), function(r) {
  s <- m_s3e[[paste0(r, "_site")]]
  do.call(rbind, lapply(names(sets_s3e), function(k) {
    i <- sets_s3e[[k]]
    p <- if (k == "all") NA else fisher.test(table(factor(i, c(TRUE, FALSE)), factor(s, c(TRUE, FALSE))))$p.value
    data.frame(receptor = r, set = k, n = sum(i), n_site = sum(s[i]), pct = 100 * mean(s[i]),
               fold = mean(s[i]) / mean(s), fisher_p = p)
  }))
}))
print(st_s3e, digits = 4)

## ---- plot ----
fmt_p_s3e <- function(p) { # plotmath label
  e <- floor(log10(p))
  if (p >= 0.001) return(sprintf("italic(p) == '%.2g'", p))
  sprintf("italic(p) == '%.1f' %%*%% 10^%d", p / 10^e, e)
}
st_s3e$set <- factor(st_s3e$set, levels = c("all", "male", "female", "sexbiased"))
st_s3e$rec_lab <- factor(ifelse(st_s3e$receptor == "AR", "AR", "ERα"), levels = c("AR", "ERα"))
st_s3e$lab <- ifelse(st_s3e$set == "all", sprintf("%.1f%%", st_s3e$pct),
                     sprintf("%.1f%%\n%.2f×", st_s3e$pct, st_s3e$fold))
st_s3e$plab <- ifelse(st_s3e$set == "all", "''",
                      vapply(st_s3e$fisher_p, function(p) if (is.na(p)) "''" else fmt_p_s3e(p), ""))
xl_s3e <- c(all = "All\nexpr.", male = "Male-\nbiased", female = "Female-\nbiased", sexbiased = "All sex-\nbiased")

theme_s3e <- fcgl_theme_supp() +
  theme(
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text, face = "bold"),
    plot.margin = margin(4, 6, 4, 4)
  )

p_s3e <- ggplot(st_s3e, aes(set, pct, fill = set)) +
  geom_col(width = 0.68) +
  geom_hline(data = st_s3e[st_s3e$set == "all", ], aes(yintercept = pct),
             linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_text(aes(label = lab), vjust = -0.25, family = "Arial", size = pt(FCG$annot_small), lineheight = 0.85) +
  geom_text(aes(y = 2, label = plab), parse = TRUE, angle = 90, hjust = 0, colour = "white", family = "Arial",
            size = pt(FCG$annot_small)) +
  facet_wrap(~ rec_lab, nrow = 1) +
  scale_fill_manual(values = c(all = "grey60", male = "#4173d8", female = "#e54141", sexbiased = "grey30"),
                    guide = "none") +
  scale_x_discrete(labels = xl_s3e) +
  scale_y_continuous(breaks = seq(0, 60, 20)) +
  coord_cartesian(ylim = c(0, 70), expand = FALSE) +
  labs(x = NULL, y = "% genes with a binding site\n(gene ± 10 kb)") +
  theme_s3e +
  theme(axis.text.x = element_text(size = FCG$axis_text, lineheight = 0.85))

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS7E_AR_ERa_binding_overlap.pdf",
  plot = p_s3e,
  # Full width (was 69.5 x 39.7 mm). Eight bars across 69.5 mm left ~7 mm per
  # bar, so the two-line "28.1% / 1.27x" bar labels were wider than their bars
  # and ran into each other, the outer ones were cut at the panel edge, and the
  # rotated p-values inside the AR bars lost their exponents.
  width = SUPP$full / 25.4,
  height = 52 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S7 - GH-responsive transcription factors and gonadectomy reversal (S7F) ###
#
# Left: hepatocyte t-values of Cux2, Bcl6, Stat5a and Stat5b for FCG gonadal sex
# (Testes - Ovaries; positive = male-biased, blue; negative = female-biased, red)
# and for male gonadectomy (GDX m-g-v - sham m-s-v; dark grey). Stars: BH FDR
# (* < 0.05, ** < 0.01, *** < 0.001).
# Right: genome-wide reversal. Of the FCG sex-biased hepatocyte genes (FDR < 0.05,
# with a GDX t), the % whose male-gonadectomy t has the opposite sign to the
# sex-bias t; all genes, and the most strongly biased = top quartile of |sex t|.
#
# SOURCE: the manuscript numbers (Cux2 t = -9.60, Bcl6 +3.93, Stat5a/b -3.09/-3.14,
# 83.4% / 93.7%) are NOT reproduced by Aurelien's saved scaled-data limma results
# (ttop_full_list.RData "Testes vs Ovaries" Hepatocytes: Cux2 t = -5.85; GDX
# gdhxr_groups_tval_df.csv testes_gonadosectomy: Cux2 t = +3.62, FDR 0.19;
# reversal 85.0%). They are reproduced by limma-voom on the raw-count
# pseudobulks (fcg_sci/fcg_pseudobulks.rds and gdx_sci/gdx_pseudobulks.rds,
# AggregateExpression pseudobulks, hepatocytes; edgeR filterByExpr(group) +
# TMM, voom): FCG design ~ gonadal_type (43 FCG mice); GDX design ~ 0 + group
# (all 22 vehicle mice: f-g-v, f-s-v, m-g-v, m-s-v), contrast m-g-v - m-s-v.
# This is what is plotted. Both versions are printed below.
# NOTE (numbers, computed with this pipeline): Cux2 t = -9.62 (FDR 1.7e-10),
# Bcl6 +3.94 (2.1e-3), Stat5a -3.09 (0.016), Stat5b -3.13 (0.015); GDX Cux2
# t = +6.60 (FDR 6.4e-4); reversal 83.4% (3,279 / 3,932); top quartile of
# |sex t| (|t| >= 5.06) 93.7% (921 / 983). The text's GDX Cux2 "t = +6.69, FDR = 0.001" is
# not matched exactly by any variant tried (6.55-6.73, FDR 6-8e-4).

library(Seurat)
library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

tfs_s3f <- c("Cux2", "Bcl6", "Stat5a", "Stat5b")

voom_s3f <- function(counts, group, design) {
  y <- DGEList(counts)
  keep <- filterByExpr(y, group = group)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lmFit(voom(y, design), design)
}

## ---- FCG: Testes vs Ovaries, hepatocytes ----
pb_s3f <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_pseudobulks.rds")
md_s3f <- pb_s3f@meta.data[pb_s3f@meta.data$cell_type == "Hepatocytes", ]
cnt_s3f <- as.matrix(SeuratObject::LayerData(pb_s3f, assay = "RNA", layer = "counts"))[, rownames(md_s3f)]
rm(pb_s3f)
stopifnot(ncol(cnt_s3f) == 43, length(unique(md_s3f$sample_name)) == 43)
gon_s3f <- factor(md_s3f$gonadal_type, levels = c("Ovaries", "Testes"))
des_s3f <- model.matrix(~ gon_s3f)
fcg_s3f <- topTable(eBayes(voom_s3f(cnt_s3f, gon_s3f, des_s3f)), coef = "gon_s3fTestes", number = Inf)
print(table(gon_s3f))
cat("FCG genes tested:", nrow(fcg_s3f), " FDR < 0.05:", sum(fcg_s3f$adj.P.Val < 0.05), "\n")

## ---- GDX: male gonadectomy (m-g-v - m-s-v), hepatocytes ----
pg_s3f <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/gdx_pseudobulks.rds")
mg_s3f <- pg_s3f@meta.data[pg_s3f@meta.data$cell_type == "Hepatocytes", ]
cg_s3f <- as.matrix(SeuratObject::LayerData(pg_s3f, assay = "RNA", layer = "counts"))[, rownames(mg_s3f)]
rm(pg_s3f)
grp_s3f <- factor(gsub("-", "_", mg_s3f$group))
print(table(grp_s3f))
gdes_s3f <- model.matrix(~ 0 + grp_s3f)
colnames(gdes_s3f) <- levels(grp_s3f)
gfit_s3f <- voom_s3f(cg_s3f, grp_s3f, gdes_s3f)
gdx_s3f <- topTable(eBayes(contrasts.fit(gfit_s3f, makeContrasts(m_g_v - m_s_v, levels = gdes_s3f))),
                    coef = 1, number = Inf)
cat("GDX genes tested:", nrow(gdx_s3f), "\n")

## ---- TF table ----
tf_s3f <- data.frame(
  gene = tfs_s3f,
  fcg_t = fcg_s3f$t[match(tfs_s3f, rownames(fcg_s3f))], fcg_fdr = fcg_s3f$adj.P.Val[match(tfs_s3f, rownames(fcg_s3f))],
  gdx_t = gdx_s3f$t[match(tfs_s3f, rownames(gdx_s3f))], gdx_fdr = gdx_s3f$adj.P.Val[match(tfs_s3f, rownames(gdx_s3f))]
)
print(tf_s3f, digits = 3)

# for comparison: Aurelien's saved scaled-data limma results (not plotted)
pbdir_s3f <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk"
env_s3f <- new.env()
load(file.path(pbdir_s3f, "ttop_full_list.RData"), envir = env_s3f)
load(file.path(pbdir_s3f, "gdxrh/gdhxr_groups_ttop_list.RData"), envir = env_s3f)
a_s3f <- env_s3f$ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
b_s3f <- env_s3f$gdx_ttop_list[["Hepatocytes"]][["testes_gonadosectomy"]]
rm(env_s3f)
cat("Scaled-data limma (saved): FCG t", sprintf("%s %.2f", tfs_s3f, a_s3f$t_Hepatocytes[match(tfs_s3f, a_s3f$ID)]),
    "| GDX t", sprintf("%s %.2f", tfs_s3f, b_s3f$t[match(tfs_s3f, b_s3f$ID)]), "\n")
sb_s3f <- a_s3f[a_s3f$adj.P.Val < 0.05, ]
cat(sprintf("Scaled-data limma reversal: %.1f%% of %d\n", 100 * mean(sign(b_s3f$t[match(sb_s3f$ID, b_s3f$ID)]) != sign(sb_s3f$t_Hepatocytes)), nrow(sb_s3f)))

## ---- genome-wide reversal ----
sb_v_s3f <- fcg_s3f[fcg_s3f$adj.P.Val < 0.05, ]
sb_v_s3f$gdx_t <- gdx_s3f$t[match(rownames(sb_v_s3f), rownames(gdx_s3f))] # match(): [.data.frame row names partial-match
sb_v_s3f <- sb_v_s3f[!is.na(sb_v_s3f$gdx_t), ]
sb_v_s3f$rev <- sign(sb_v_s3f$gdx_t) != sign(sb_v_s3f$t)
top_s3f <- abs(sb_v_s3f$t) >= quantile(abs(sb_v_s3f$t), 0.75)
rv_s3f <- data.frame(
  set = factor(c("All", "Top 25%"), levels = c("All", "Top 25%")),
  n = c(nrow(sb_v_s3f), sum(top_s3f)),
  n_rev = c(sum(sb_v_s3f$rev), sum(sb_v_s3f$rev[top_s3f]))
)
rv_s3f$pct <- 100 * rv_s3f$n_rev / rv_s3f$n
print(rv_s3f)
cat(sprintf("top-quartile |t| threshold: %.2f\n", quantile(abs(sb_v_s3f$t), 0.75)))
for (th in c(4, 5, 6)) cat(sprintf("|sex t| > %d: %.1f%% (n = %d)\n", th, 100 * mean(sb_v_s3f$rev[abs(sb_v_s3f$t) > th]), sum(abs(sb_v_s3f$t) > th)))

## ---- plot ----
stars_s3f <- function(q) ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", "")))
minus_s3f <- function(v) gsub("-", "−", format(v, trim = TRUE))
d_s3f <- rbind(
  data.frame(gene = tf_s3f$gene, what = "sex", t = tf_s3f$fcg_t, q = tf_s3f$fcg_fdr),
  data.frame(gene = tf_s3f$gene, what = "gdx", t = tf_s3f$gdx_t, q = tf_s3f$gdx_fdr)
)
d_s3f$gene <- factor(d_s3f$gene, levels = tfs_s3f)
d_s3f$what <- factor(d_s3f$what, levels = c("sex", "gdx"))
d_s3f$fill <- ifelse(d_s3f$what == "gdx", "gdx", ifelse(d_s3f$t < 0, "female", "male"))
d_s3f$star <- stars_s3f(d_s3f$q)
d_s3f$sy <- d_s3f$t + ifelse(d_s3f$t < 0, -0.35, 0.35)
dodge_s3f <- position_dodge(width = 0.78)

theme_s3f <- fcgl_theme_supp() +
  theme(
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    plot.margin = margin(4, 6, 4, 4)
  )

p_tf_s3f <- ggplot(d_s3f, aes(gene, t, group = what)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(aes(fill = fill), position = dodge_s3f, width = 0.72) +
  geom_text(aes(y = sy, label = star, vjust = ifelse(t < 0, 0.75, 0.25)), position = dodge_s3f,
            family = "Arial", size = pt(FCG$annot_small)) +
  annotate("rect", xmin = 2.02, xmax = 2.22, ymin = c(7.05, 6.05), ymax = c(7.55, 6.55),
           fill = c("#e54141", "grey30")) +
  annotate("rect", xmin = 2.22, xmax = 2.42, ymin = 7.05, ymax = 7.55, fill = "#4173d8") +
  annotate("text", x = 2.5, y = c(7.3, 6.3), hjust = 0, family = "Arial", size = pt(FCG$annot_small),
           label = c("FCG gonadal sex bias", "Male gonadectomy")) +
  scale_fill_manual(values = c(female = "#e54141", male = "#4173d8", gdx = "grey30"), guide = "none") +
  scale_y_continuous(breaks = c(-10, -5, 0, 5), labels = minus_s3f) +
  coord_cartesian(ylim = c(-11.2, 8), expand = FALSE, clip = "off") +
  labs(x = NULL, y = "Hepatocyte t−value") +
  theme_s3f +
  theme(axis.text.x = element_text(face = "italic", size = FCG$axis_text), axis.ticks.x = element_blank())

p_rev_s3f <- ggplot(rv_s3f, aes(set, pct)) +
  geom_col(fill = "grey30", width = 0.65) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.4, family = "Arial", size = pt(FCG$annot_small)) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  coord_cartesian(ylim = c(0, 108), expand = FALSE) +
  # two lines, not three: "Top 25%\n|t|" plus "\nn = ..." gave a three-line tick
  # label whose last line ran into its neighbour
  scale_x_discrete(labels = sprintf("%s\nn = %s", c("All", "Top 25% |t|"), formatC(rv_s3f$n, big.mark = ",", format = "d"))) +
  labs(x = "Sex-biased\ngenes", y = "% reversed after\nmale gonadectomy") +
  theme_s3f +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_text(size = FCG$axis_text, lineheight = 0.9))

p_s3f <- p_tf_s3f + p_rev_s3f + plot_layout(widths = c(2.6, 1.05))

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS7F_GH_responsive_TFs_gonadectomy.pdf",
  plot = p_s3f,
  # Full width (was 69.5 x 38 mm). At half width the left sub-panel was only
  # ~45 mm across, so the hand-drawn legend at x = 2.02-2.5 needed more than the
  # 4-unit x range and, with clip = "off", printed over the right sub-panel's
  # y-axis title; the y title itself was cut to "Hepatocyte t-valu".
  width = SUPP$full / 25.4,
  height = 50 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S7 - Hepatocyte ERα knockout reanalysis, GSE36514 (no panel) ###
#
# Added 2026-12-01. Supports the Discussion sentence on livers lacking hepatic
# ESR1 and the letter (R1 minor 2; R2 Nikkanen paragraph). No panel.
# Data: GEO GSE36514 (Matic, Gao et al. 2013, PMID 23451233): liver-selective
# ERα knockout (LERKO) vs control, female C57BL/6J liver, 3 vs 3, Affymetrix
# Mouse Gene 1.1 ST (GPL11533), RMA log2 values from the GEO series matrix.
# NOTE: a MICROARRAY data set, not RNA-seq.
# Files are downloaded once from the GEO FTP into figure_source_data/GSE36514/
# and checked against the sha256 below (downloaded 2026-12-01).
# Genes: transcript clusters with exactly one gene symbol (GPL11533.annot);
# when several clusters share a symbol, the one with the highest mean expression.
# limma ~ genotype, eBayes, BH. Then the FCG gonadal hepatocyte programme
# (ttop_full_list.RData "Testes vs Ovaries", Hepatocytes, FDR < 0.05, as S7E)
# tested in LERKO: % nominally changed, direction of female- and male-biased
# genes, Spearman rho between the FCG sex t and the LERKO t.
# Writes figure_source_data/GSE36514_LERKO_limma.csv.
# NOTE (numbers, computed): 19,360 genes; none at FDR < 0.05 (min FDR 0.12).
# Esr1 log2FC -1.65, moderated p = 6.3e-6, FDR 0.12 (Welch t-test on Esr1
# alone: p = 0.0012, the source of "p = 0.001" in the 1 Dec 2026 letter draft).
# FCG programme: 16,471 genes matched, 3,587 sex-biased (1,187 female-biased);
# 6.7% of sex-biased vs 5.0% of other genes at nominal p < 0.05; female-biased
# genes median LERKO log2FC 0.002 (49.7% lower in LERKO); male-biased -0.012
# (46.0% higher); Spearman rho (sex t vs LERKO t) -0.08 among sex-biased genes.

library(limma)

dir_lerko <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/GSE36514"
files_lerko <- c(
  GSE36514_series_matrix.txt.gz = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36514/matrix/GSE36514_series_matrix.txt.gz",
  GPL11533.annot.gz = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL11nnn/GPL11533/annot/GPL11533.annot.gz"
)
sha_lerko <- c(GSE36514_series_matrix.txt.gz = "672e30012ad507d930b9729684336ddfea08c8e43e75aba84c323553ca73d494",
               GPL11533.annot.gz = "5a38e8d1fdd8a4e5ea345537713f24f1917b12f844b0b0378ac367ed3b97db6d")
dir.create(dir_lerko, showWarnings = FALSE)
for (f in names(files_lerko)) {
  p <- file.path(dir_lerko, f)
  if (!file.exists(p)) download.file(files_lerko[[f]], p, mode = "wb", quiet = TRUE)
  stopifnot(digest::digest(file = p, algo = "sha256") == sha_lerko[[f]])
}

## ---- expression matrix (RMA log2) and gene symbols ----
x_lerko <- read.delim(gzfile(file.path(dir_lerko, "GSE36514_series_matrix.txt.gz")), comment.char = "!", check.names = FALSE)
m_lerko <- as.matrix(x_lerko[, -1]); rownames(m_lerko) <- x_lerko$ID_REF
stopifnot(identical(colnames(m_lerko), paste0("GSM8960", 27:32)))
ann_lerko <- read.delim(gzfile(file.path(dir_lerko, "GPL11533.annot.gz")), skip = 27, check.names = FALSE, quote = "")
sym_lerko <- ann_lerko$`Gene symbol`[match(rownames(m_lerko), ann_lerko$ID)]
keep_lerko <- !is.na(sym_lerko) & sym_lerko != "" & !grepl("///", sym_lerko)
m_lerko <- m_lerko[keep_lerko, ]; sym_lerko <- sym_lerko[keep_lerko]
o_lerko <- order(rowMeans(m_lerko), decreasing = TRUE)
m_lerko <- m_lerko[o_lerko, ]; sym_lerko <- sym_lerko[o_lerko]
m_lerko <- m_lerko[!duplicated(sym_lerko), ]; rownames(m_lerko) <- sym_lerko[!duplicated(sym_lerko)]
cat("GSE36514 genes:", nrow(m_lerko), "\n")

## ---- limma: LERKO vs control (GSM896027-29 control, GSM896030-32 LERKO) ----
geno_lerko <- factor(rep(c("Control", "LERKO"), each = 3), levels = c("Control", "LERKO"))
des_lerko <- model.matrix(~ geno_lerko)
tt_lerko <- topTable(eBayes(lmFit(m_lerko, des_lerko)), coef = "geno_lerkoLERKO", number = Inf)
cat("FDR < 0.05:", sum(tt_lerko$adj.P.Val < 0.05), "; min FDR:", signif(min(tt_lerko$adj.P.Val), 3), "\n")
print(tt_lerko["Esr1", c("logFC", "t", "P.Value", "adj.P.Val")])
cat("Esr1 Welch t-test p (for comparison):",
    signif(t.test(m_lerko["Esr1", 4:6], m_lerko["Esr1", 1:3])$p.value, 3), "\n")
print(head(tt_lerko[, c("logFC", "t", "P.Value", "adj.P.Val")], 5))
write.csv(data.frame(gene = rownames(tt_lerko), tt_lerko),
          "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/GSE36514_LERKO_limma.csv",
          row.names = FALSE)

## ---- the FCG gonadal hepatocyte programme in LERKO liver ----
env_lerko <- new.env()
load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData",
     envir = env_lerko)
h_lerko <- env_lerko$ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
rm(env_lerko)
j_lerko <- merge(data.frame(gene = h_lerko$ID, sex_t = h_lerko$t_Hepatocytes, sex_fdr = h_lerko$adj.P.Val),
                 data.frame(gene = rownames(tt_lerko), lerko_t = tt_lerko$t, lerko_p = tt_lerko$P.Value,
                            lerko_fc = tt_lerko$logFC), by = "gene")
sb_lerko <- j_lerko$sex_fdr < 0.05
fb_lerko <- sb_lerko & j_lerko$sex_t < 0
mb_lerko <- sb_lerko & j_lerko$sex_t > 0
cat(sprintf("matched %d; sex-biased %d (female %d, male %d)\n", nrow(j_lerko), sum(sb_lerko), sum(fb_lerko), sum(mb_lerko)))
cat(sprintf("nominal p < 0.05 in LERKO: sex-biased %.1f%%, other %.1f%%\n",
            100 * mean(j_lerko$lerko_p[sb_lerko] < 0.05), 100 * mean(j_lerko$lerko_p[!sb_lerko] < 0.05)))
cat(sprintf("female-biased: median LERKO log2FC %.3f, %.1f%% lower; male-biased: median %.3f, %.1f%% higher\n",
            median(j_lerko$lerko_fc[fb_lerko]), 100 * mean(j_lerko$lerko_fc[fb_lerko] < 0),
            median(j_lerko$lerko_fc[mb_lerko]), 100 * mean(j_lerko$lerko_fc[mb_lerko] > 0)))
cat(sprintf("Spearman rho (FCG sex t vs LERKO t), sex-biased genes: %.3f\n",
            suppressWarnings(cor(j_lerko$sex_t[sb_lerko], j_lerko$lerko_t[sb_lerko], method = "spearman"))))


### Fig. S7 - Assemble full figure (supp_figures/FigureS7.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S7"))
