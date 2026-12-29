### Figure S1 panels ###
#
# FCG lipidomics: PCA, chromosomal-sex volcano, gonadectomy agreement, XXT vs XXO and XYT vs wild-type volcanoes, SM/BMP/PG structural regressions.
#
# Sections in this file:
#   S1A
#   S1B
#   S1C
#   S1D
#   S1E
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS1*.pdf, assembled into
# supp_figures/FigureS1.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S1 - Lipidomic PCA by chromosomal sex (S1A) ###
#
# Same PCA as the 1B section (copied so this section runs on its own): log2 of
# fcg_liver_csb126_matrix.csv, the 43 mice that also have snRNA-seq,
# prcomp(center = TRUE, scale. = FALSE) on all 1,069 lipids, as in Aurelien's
# workflow 03 (step 2, nicePCA; his pca/pca_lipidomic_chromosomal_sex.pdf).
# PC1 39.16%, PC2 15.69%. Colour = chromosomal sex: red = XX (21 mice:
# XXO + XXT), blue = XY (22 mice: XYO + XYT). All 43 mice drawn.
#
# 2026-12-23: every lipid-matrix read in this file was repointed from the
# superseded ../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv (1,254 features)
# to the canonical ../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv
# (1,069 features), the matrix the 22 December deduplication (Workflow 49) made
# canonical and that every saved result is now fitted on. The two files have the
# same layout, so only the path changed; every count in this file was
# re-measured on the new matrix. The PCA previously gave PC1 38.37%,
# PC2 15.84% on the 1,254 features.

## ---- locate this script's own directory ------------------------------------
## Replaces a dead absolute path outside the repository (2026-12-08).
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

library(dplyr)
library(readr)
library(readxl)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggtext)

repo_s1a <- FCGL_REPO

## ---- data (load_lipidomic_data() + load_metadata() of workflow 03) ----
lips1a <- as.data.frame(read_csv(file.path(repo_s1a, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(lips1a) <- lips1a[["Unnamed: 0"]]
lips1a <- log2(as.data.frame(t(lips1a[, -1])))
names(lips1a) <- gsub("-", "_", gsub("-0", "-", names(lips1a)))

metas1a <- as.data.frame(read_excel(file.path(repo_s1a, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(metas1a)[1] <- "sample"

# 48 lipidomic mice -> the 43 shared with the RNA cohort
rna_mice_s1a <- unique(gsub("-", "_", read.csv(file.path(repo_s1a, "data/RNA/meta_data_df.csv"))$sample_name))
lips1a <- lips1a[, colnames(lips1a) %in% rna_mice_s1a & colnames(lips1a) %in% metas1a$sample]
metas1a <- metas1a[match(colnames(lips1a), metas1a$sample), ]
stopifnot(ncol(lips1a) == 43, nrow(lips1a) == 1069, all(is.finite(as.matrix(lips1a))))

## ---- PCA (nicePCA: centred, not scaled) ----
pcas1a <- prcomp(t(lips1a[complete.cases(lips1a), ]), center = TRUE, scale. = FALSE)
expls1a <- 100 * pcas1a$sdev^2 / sum(pcas1a$sdev^2)
stopifnot(round(expls1a[1], 2) == 39.16, round(expls1a[2], 2) == 15.69)

ds1a <- data.frame(
  sample = colnames(lips1a),
  pc1 = pcas1a$x[, 1],
  pc2 = pcas1a$x[, 2],
  allosome = metas1a$allosome_type
)
stopifnot(sum(ds1a$allosome == "XX") == 21, sum(ds1a$allosome == "XY") == 22)

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))

ps1a <- ggplot(ds1a, aes(x = pc1, y = pc2, colour = allosome)) +
  geom_point(size = 1.9, shape = 16) +
  scale_colour_manual(values = c(XX = "#e54141", XY = "#4173d8"), guide = "none") +
  scale_x_continuous(breaks = seq(-20, 20, 20), labels = minus) +
  scale_y_continuous(breaks = seq(-20, 30, 10), labels = minus) +
  labs(
    x = sprintf("PC1 (%.0f%%)", expls1a[1]),
    y = sprintf("PC2 (%.0f%%)", expls1a[2]),
    title = "<span style='color:#e54141'>XX</span>&emsp;&emsp;<span style='color:#4173d8'>XY</span>"
  ) +
  fcgl_theme_supp() +
  theme(
    plot.title = element_markdown(size = FCG$plot_title, hjust = 0.5, family = "Arial", margin = margin(b = 8)),
    plot.title.position = "plot",
    axis.title = element_text(size = FCG$axis_title),
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black")
  )

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1A_lipid_pca_chromosomal_sex.pdf"),
  plot = ps1a,
  width = 1.7094,
  height = 1.6339,
  units = "in",
  device = cairo_pdf
)


### Fig. S1 - Lipid volcano XY vs XX (S1B) ###
#
# limma, chromosomal sex XY vs XX (43 mice, all 1,069 lipids), from Aurelien's
# ttop_full_list.RData (workflow 03, step 3), element "XY vs XX". Sign checked
# below on the raw data: logFC correlates positively with mean(XY) - mean(XX)
# (positive = higher in XY). No lipid reaches FDR < 0.05 (smallest FDR 0.739),
# so, as the legend describes, points are coloured by NOMINAL p < 0.05 (red:
# higher in XX, blue: higher in XY) and the y axis is -log10(nominal p); dashed
# line = p 0.05. 33 of 1,069 lipids (3.1%) are nominally significant, fewer
# than the 5% expected by chance. (Earlier version: y = -log10(FDR), all grey.)
# On the superseded 1,254-feature matrix this was 34 of 1,254 (2.7%), smallest
# FDR 0.857; the manuscript's "2.7%" is this number and now reads 3.1%.

library(dplyr)
library(readr)
library(readxl)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

repo_s1b <- FCGL_REPO

## ---- data ----
env_s1b <- new.env()
load(file.path(repo_s1b, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = env_s1b)
tts1b <- env_s1b$ttop_full_list[["XY vs XX"]][["XY vs XX"]]
rm(env_s1b)
tts1b <- tts1b[complete.cases(tts1b), ]
stopifnot(nrow(tts1b) == 1069, sum(tts1b$adj.P.Val < 0.05) == 0)

## ---- sign check against the raw data (same loading as workflow 03) ----
raw_s1b <- as.data.frame(read_csv(file.path(repo_s1b, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(raw_s1b) <- raw_s1b[["Unnamed: 0"]]
raw_s1b <- log2(as.data.frame(t(raw_s1b[, -1])))
names(raw_s1b) <- gsub("-", "_", gsub("-0", "-", names(raw_s1b)))
meta_s1b <- as.data.frame(read_excel(file.path(repo_s1b, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta_s1b)[1] <- "sample"
rna_s1b <- unique(gsub("-", "_", read.csv(file.path(repo_s1b, "data/RNA/meta_data_df.csv"))$sample_name))
meta_s1b <- meta_s1b %>% filter(sample %in% colnames(raw_s1b), sample %in% rna_s1b)
stopifnot(nrow(meta_s1b) == 43)
m_s1b <- as.matrix(raw_s1b[tts1b$ID, meta_s1b$sample])
diff_s1b <- rowMeans(m_s1b[, meta_s1b$allosome_type == "XY"]) - rowMeans(m_s1b[, meta_s1b$allosome_type == "XX"])
stopifnot(cor(tts1b$logFC, diff_s1b) > 0.99) # logFC = XY - XX
rm(raw_s1b, m_s1b)

tts1b$y <- -log10(tts1b$P.Value)
tts1b$col <- ifelse(tts1b$P.Value >= 0.05, "ns", ifelse(tts1b$logFC < 0, "XX", "XY"))
tts1b <- tts1b[order(tts1b$col != "ns"), ]
print(table(tts1b$col))
cat(sprintf("S1B: %d / %d lipids nominal p < 0.05 (%.1f%%); max |t| = %.2f\n",
            sum(tts1b$col != "ns"), nrow(tts1b), 100 * mean(tts1b$col != "ns"), max(abs(tts1b$t))))
stopifnot(sum(tts1b$col != "ns") == 33)

xlim_s1b <- ceiling(max(abs(tts1b$logFC))) # 3

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))

ps1b <- ggplot(tts1b, aes(logFC, y)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  annotate("text", x = c(-xlim_s1b, xlim_s1b) * 0.97, y = 4.1, hjust = c(0, 1), label = c("XX", "XY"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
  annotate("text", x = xlim_s1b * 0.97, y = -log10(0.05) + 0.15, hjust = 1, vjust = 0, label = "p = 0.05",
           colour = "grey40", family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(ns = "grey65", XX = "#e54141", XY = "#4173d8"), guide = "none") +
  scale_x_continuous(breaks = c(-2, 0, 2), labels = minus) +
  scale_y_continuous(breaks = 0:4) +
  coord_cartesian(xlim = c(-xlim_s1b, xlim_s1b), ylim = c(0, 4.2)) +
  labs(x = "log2FC (XY / XX)", y = "-log10(p)") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.title.x = element_text(margin = margin(t = 2)),
    plot.margin = margin(8, 6, 4, 4)
  )

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1B_lipid_volcano_XY_vs_XX.pdf"),
  plot = ps1b,
  width = 1.7094,
  height = 1.7094,
  units = "in",
  device = cairo_pdf
)


### Fig. S1 - FCG vs male and female gonadectomy lipid sex bias (S1C) ###
#
# x: FCG gonadal sex bias, limma t for Testes vs Ovaries (43 mice; positive =
#    testes-biased). y: limma t of the GDX experiment, operated minus intact:
#    left, castrated vs intact males (testes_gonadosectomy); right,
#    ovariectomized vs intact females (ova_gonadosectomy). GDX contrast
#    vectors c(3, -4) / c(1, -2) over the column order f_g_v, f_s_v, m_g_v,
#    m_s_v of lipidomics_gdxhr.csv (checked).
# Source: Aurelien's fcg_gdx_correlation_source.csv (workflow 03, step 4.5),
# the 730 lipids measured in both experiments; Pearson r and p must equal
# fcg_gdx_correlation_statistics.csv (male r = -0.718, female r = -0.026,
# p = 0.49). Colour = FCG direction (red: t < 0, ovaries; blue: t > 0,
# testes). Black line: least-squares fit with 95% confidence band. Same style
# as the 1C section, but the full x range is drawn (no capping at +/-20).

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggtext)
library(patchwork)

dir_s1c <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")

## ---- data ----
src_s1c <- read.csv(file.path(dir_s1c, "fcg_gdx_correlation_source.csv"))
stats_s1c <- read.csv(file.path(dir_s1c, "fcg_gdx_correlation_statistics.csv"))

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
cols_s1c <- c(Ovaries = "#e54141", Testes = "#4173d8")

panels_s1c <- data.frame(
  contrast = c("testes_gonadosectomy", "ova_gonadosectomy"),
  # Shortened: the two titles overprinted as "Male GDX: castraFtedmvasleinGtDacXt:".
  title = c("Male GDX", "Female GDX")
)

plots_s1c <- lapply(seq_len(nrow(panels_s1c)), function(i) {
  d <- src_s1c %>%
    filter(contrast == panels_s1c$contrast[i]) %>%
    transmute(ID, x = fcgl, y = gdx_t, direction = ifelse(color == "testes", "Testes", "Ovaries"))
  st <- stats_s1c %>% filter(contrast == panels_s1c$contrast[i])
  ct <- cor.test(d$x, d$y)
  stopifnot(
    nrow(d) == 699, !any(duplicated(d$ID)), st$n_lipids == 699,
    abs(ct$estimate - st$r) < 1e-12, abs(ct$p.value / st$p_value - 1) < 1e-6,
    all((d$x > 0) == (d$direction == "Testes"))
  )
  cat(panels_s1c$contrast[i], ": r =", round(ct$estimate, 3), " p =", signif(ct$p.value, 3), "\n")

  fit <- lm(y ~ x, data = d)
  line <- data.frame(x = seq(-28, 28, length.out = 200))
  line <- cbind(line, predict(fit, line, interval = "confidence"))

  # r and p text (plotmath; p in scientific notation when < 0.001)
  p_lab <- if (ct$p.value < 0.001) {
    e <- floor(log10(ct$p.value))
    sprintf("italic(p)~'= %s' %%*%% 10^'%s'", sprintf("%.1f", ct$p.value / 10^e), minus(e))
  } else {
    sprintf("italic(p)~'= %s'", sprintf("%.2f", ct$p.value))
  }
  r_lab <- sprintf("italic(r)~'= %s'", minus(sprintf("%.3f", ct$estimate)))

  ggplot(d, aes(x = x, y = y)) +
    geom_point(aes(colour = direction), size = 0.75, shape = 16) +
    geom_ribbon(data = line, aes(x = x, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = "grey50", alpha = 0.5) +
    geom_line(data = line, aes(x = x, y = fit), inherit.aes = FALSE, colour = "black", linewidth = 0.35) +
    # 1.3 y-units apart was ~3.2 mm on a 37 mm panel, less than the height of
    # the p label with its exponent, so the two lines overprinted each other
    # and the fit line. Wider spacing, and the panel is taller below.
    annotate("text", x = 27.5, y = 7.2, hjust = 1, vjust = 1, size = pt(FCG$annot_small), family = "Arial",
             label = r_lab, parse = TRUE) +
    annotate("text", x = 27.5, y = 4.6, hjust = 1, vjust = 1, size = pt(FCG$annot_small), family = "Arial",
             label = p_lab, parse = TRUE) +
    scale_colour_manual(values = cols_s1c, guide = "none") +
    scale_x_continuous(breaks = c(-20, 0, 20), labels = minus) +
    scale_y_continuous(breaks = c(-6, 0, 6), labels = minus) +
    coord_cartesian(xlim = c(-28, 28), ylim = c(-7.6, 7.4), expand = FALSE, clip = "off") +
    labs(
      title = panels_s1c$title[i],
      # Shortened: side by side these two x titles touched, and the rotated y
      # title was longer than the 37.4 mm panel height and lost its "(t-value)".
      x = "<b>FCG</b><br>gonadal sex bias (t)",
      y = "<b>Gonadectomy</b><br>vs intact (t)"
    ) +
    fcgl_theme_supp() +
    theme(
      plot.title = element_text(size = FCG$plot_title, hjust = 0.5, family = "Arial", margin = margin(b = 4)),
      axis.title.x = element_markdown(size = FCG$axis_title, family = "Arial", lineheight = 1.2, halign = 0.5),
      axis.title.y = element_markdown(size = FCG$axis_title, family = "Arial", lineheight = 1.2, halign = 0.5),
      axis.text = element_text(size = FCG$axis_text, colour = "black"),
      axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      plot.margin = margin(4, 8, 4, 4)
    )
})

ps1c <- plots_s1c[[1]] + (plots_s1c[[2]] + labs(y = NULL)) + plot_layout(ncol = 2)

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1C_fcg_vs_male_female_gdx_lipid_sex_bias.pdf"),
  plot = ps1c,
  # 48 mm, not 37.4: two scatters, two-line axis titles and a two-line stats
  # block do not fit in 37 mm without the text landing on the data
  width = SUPP$half / 25.4,
  height = 45 / 25.4,   # 48 -> 45 mm on 20 Dec 2026 to free page room for S1I
  units = "in",
  device = cairo_pdf
)


### Fig. S1 - Lipid volcano XX-Testes vs XX-Ovaries (S1D) ###
#
# limma, XX mice only contrast (11 XXT vs 10 XXO; model fitted on the four FCG
# groups, 43 mice), from Aurelien's ttop_full_list.RData, element "XXT vs XXO"
# (workflow 03, step 3).
# SIGN: since the 9 December 2026 contrast fix (contrasts named in
# scripts/config/contrasts.R, not indexed), the stored logFC is XXT - XXO:
# x = log2FC XXT / XXO (positive = higher in XX-Testes, blue; negative =
# higher in XX-Ovaries, red). Checked below against the raw group means and
# against Testes vs Ovaries (positive correlation).
# Plotting follows volcano_nice() (as in figure_2.R 2B/2C), on FDR:
# xlimAbs = ceiling(max|logFC|), vAss = xlimAbs / 10, threshold curves
# y = |-log10(0.05) - 1 + x / (x -/+ vAss)|; points coloured only if beyond the
# curve; labels = lipids beyond the curve among the 40 lowest FDRs (his
# nlabels = 40). Labels placed collision-free with place_labels() (copied from the 1C
# section; fixed seed): text never touches a point, the threshold curves or
# another label (leaders may cross points). Label directions are unrestricted
# (a left/right split by direction has no overlap-free arrangement).

library(dplyr)
library(readr)
library(readxl)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))


repo_s1d <- FCGL_REPO
dir_s1d <- file.path(repo_s1d, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")

## ---- data ----
env_s1d <- new.env()
load(file.path(dir_s1d, "ttop_full_list.RData"), envir = env_s1d)
tts1d <- env_s1d$ttop_full_list[["XXT vs XXO"]][["XXT vs XXO"]]
tto_s1d <- env_s1d$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_s1d)
tts1d <- tts1d[complete.cases(tts1d), ]
stopifnot(nrow(tts1d) == 1069)

## ---- sign check against the raw data (same loading as workflow 03) ----
raw_s1d <- as.data.frame(read_csv(file.path(repo_s1d, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(raw_s1d) <- raw_s1d[["Unnamed: 0"]]
raw_s1d <- log2(as.data.frame(t(raw_s1d[, -1])))
names(raw_s1d) <- gsub("-", "_", gsub("-0", "-", names(raw_s1d)))
meta_s1d <- as.data.frame(read_excel(file.path(repo_s1d, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta_s1d)[1] <- "sample"
rna_s1d <- unique(gsub("-", "_", read.csv(file.path(repo_s1d, "data/RNA/meta_data_df.csv"))$sample_name))
meta_s1d <- meta_s1d %>% filter(sample %in% colnames(raw_s1d), sample %in% rna_s1d)
stopifnot(identical(unique(meta_s1d$group), c("XXO", "XYT", "XYO", "XXT")))
m_s1d <- as.matrix(raw_s1d[tts1d$ID, ])
diff_s1d <- rowMeans(m_s1d[, meta_s1d$sample[meta_s1d$group == "XXT"]]) -
  rowMeans(m_s1d[, meta_s1d$sample[meta_s1d$group == "XXO"]])
stopifnot(
  max(abs(tts1d$logFC - diff_s1d)) < 1e-10, # stored logFC = XXT - XXO
  cor(tts1d$logFC, tto_s1d$logFC[match(tts1d$ID, tto_s1d$ID)]) > 0.9
)
rm(raw_s1d, m_s1d)

tts1d$y <- -log10(tts1d$adj.P.Val)

## ---- volcano_nice() thresholds ----
hAss_s1d <- -log10(0.05)
xlim_s1d <- ceiling(max(abs(tts1d$logFC)))
vAss_s1d <- xlim_s1d / 10
xneg_s1d <- function(x) abs(hAss_s1d - 1 + x / (x + vAss_s1d))
xpos_s1d <- function(x) abs(hAss_s1d - 1 + x / (x - vAss_s1d))
tts1d$col <- "ns"
tts1d$col[tts1d$logFC < -vAss_s1d & tts1d$y > xneg_s1d(tts1d$logFC)] <- "down"
tts1d$col[tts1d$logFC > vAss_s1d & tts1d$y > xpos_s1d(tts1d$logFC)] <- "up"
tts1d <- tts1d[order(tts1d$adj.P.Val), ]
# Top 8, not 40. Lipid species names are long ("SHexCer(34:2;O2)" is ~18 mm at
# 6.5 pt), so each label needs about a quarter of the panel width; 14 of them
# could only be placed by letting them touch. The full list of significant
# species is in Table S1.
tts1d$label <- ifelse(tts1d$col != "ns" & seq_len(nrow(tts1d)) <= 8, tts1d$ID, NA)
print(table(tts1d$col))
cat("labelled:", sum(!is.na(tts1d$label)), "\n")
tts1d <- tts1d[order(tts1d$col != "ns"), ]

ymax_s1d <- ceiling(max(tts1d$y))
xs_neg <- seq(-xlim_s1d, -vAss_s1d - 1e-4, length.out = 4000)
xs_pos <- seq(vAss_s1d + 1e-4, xlim_s1d, length.out = 4000)
curves_s1d <- rbind(
  data.frame(x = xs_neg, y = xneg_s1d(xs_neg), side = "neg"),
  data.frame(x = xs_pos, y = xpos_s1d(xs_pos), side = "pos")
)
curves_s1d <- curves_s1d[curves_s1d$y <= ymax_s1d, ]

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
# (Copied from figure_4.R 4C; one addition: angles = optional list giving, per
# label, the allowed leader directions in degrees, default every 10 degrees.)
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL, angles = NULL) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in (if (is.null(angles)) seq(0, 350, by = 10) else angles[[k]]) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
cols_s1d <- c(ns = "grey65", down = "#e54141", up = "#4173d8")
# ONE definition, used by both place_labels() and ggsave() below. These were
# 4.6 x 4.3 in against a 2.74 x 2.56 in save: place_labels solved the
# collisions on a canvas 1.68x larger than the one printed, and the result was
# then squeezed by that factor. No clearance setting can fix that, which is why
# this panel kept coming back overlapping after the label count was cut.
w_s1d <- SUPP$half / 25.4
h_s1d <- 45 / 25.4   # 65 -> 45 mm on 20 Dec 2026 to free page room for S1I

ps1d <- ggplot(tts1d, aes(logFC, y)) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  geom_line(data = curves_s1d, aes(x, y, group = side), colour = "black", linewidth = 0.45) +
  annotate("text", x = c(-xlim_s1d, xlim_s1d) * 0.97, y = 0.3, hjust = c(0, 1), vjust = 0,
           label = c("XX-Ovaries", "XX-Testes"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = cols_s1d) +
  scale_x_continuous(breaks = seq(-10, 10, 5), labels = minus) +
  scale_y_continuous(breaks = seq(0, ymax_s1d, 5)) +
  coord_cartesian(xlim = c(-xlim_s1d, xlim_s1d), ylim = c(0, ymax_s1d + 1.5), expand = TRUE, clip = "off") +
  labs(x = "log2FC (XX-Testes / XX-Ovaries)", y = "-log10(FDR)") +
  fcgl_theme_supp() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.title.x = element_text(margin = margin(t = 2)),
    plot.margin = margin(8, 6, 4, 4)
  )

# label text avoids all lipids and the threshold curves; leaders may cross points
lab_s1d <- tts1d %>% filter(!is.na(label))
lp_s1d <- place_labels(
  ps1d,
  rbind(data.frame(x = tts1d$logFC, y = tts1d$y), data.frame(x = curves_s1d$x, y = curves_s1d$y)),
  data.frame(x = lab_s1d$logFC, y = lab_s1d$y, label = lab_s1d$label),
  width = w_s1d, height = h_s1d, fontsize = 5.5,
  # Clearances restored: these were shrunk to ~0.15 mm to force 40 labels to
  # place at all, which let the placed labels touch. With the shorter list
  # there is room for real separation.
  r_in = 0.022, pad_in = 0.028, seg_pad_in = 0.010, n_orders = 200, max_cand = 1500,
  seg_pts = data.frame(x = 1e6, y = 1e6),
  angles = NULL
)
lp_s1d$col <- lab_s1d$col[match(lp_s1d$label, lab_s1d$label)]
ps1d <- ps1d +
  geom_segment(data = lp_s1d, aes(x = x, y = y, xend = sx, yend = ly, colour = col), linewidth = 0.25) +
  geom_text(
    data = lp_s1d, aes(x = lx, y = ly, label = label, hjust = hjust, colour = col),
    size = pt(FCG$annot_small), family = "Arial", vjust = 0.5
  )

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1D_lipid_volcano_XXT_vs_XXO.pdf"),
  plot = ps1d,
  width = w_s1d,
  height = h_s1d,
  units = "in",
  device = cairo_pdf
)


### Fig. S1 - Lipid volcano FCG XY-Testes vs wild-type males (S1E) ###
#
# limma, FCG XYT (11 mice) vs wild-type XY males (XYT-WT, 5 mice), from
# Aurelien's wild_type_validation/FigS1E_XYT_vs_XYT_WT_results.csv (1,069
# lipids). The script that wrote it is not in his repo; recomputing limma
# (log2 lipids, all 48 lipidomic mice, ~0 + group with the five groups,
# contrast XYT - XYT-WT) reproduces the saved t values (max difference 8e-14),
# and logFC = mean(XYT) - mean(XYT-WT) is checked below on the raw data:
# positive = higher in FCG XYT. 90 lipids have FDR < 0.05 (104 on the
# superseded 1,254-feature matrix).
# Plotting follows volcano_nice() on FDR, as for S1D: xlimAbs =
# ceiling(max|logFC|) = 7, vAss = 0.7, threshold curves
# y = |-log10(0.05) - 1 + x / (x -/+ vAss)|; points coloured (red: higher in
# WT, blue: higher in FCG XYT, as in his FigS1E_XYT_vs_XYT_WT.pdf) only if
# beyond the curve; labels = lipids beyond the curve among the 40 lowest FDRs.
# Labels placed collision-free with place_labels() (copied from the 1C
# section; fixed seed).

library(dplyr)
library(readr)
library(readxl)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

repo_s1e <- FCGL_REPO

## ---- data ----
tts1e <- read.csv(file.path(repo_s1e, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/wild_type_validation/FigS1E_XYT_vs_XYT_WT_results.csv"),
                  check.names = FALSE)
tts1e <- tts1e[complete.cases(tts1e), ]
stopifnot(nrow(tts1e) == 1069, !any(duplicated(tts1e$ID)), sum(tts1e$adj.P.Val < 0.05) == 90)

## ---- sign check against the raw data (same loading as workflow 03) ----
raw_s1e <- as.data.frame(read_csv(file.path(repo_s1e, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(raw_s1e) <- raw_s1e[["Unnamed: 0"]]
raw_s1e <- log2(as.data.frame(t(raw_s1e[, -1])))
names(raw_s1e) <- gsub("-", "_", gsub("-0", "-", names(raw_s1e)))
meta_s1e <- as.data.frame(read_excel(file.path(repo_s1e, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta_s1e)[1] <- "sample"
meta_s1e <- meta_s1e %>% filter(sample %in% colnames(raw_s1e))
stopifnot(sum(meta_s1e$group == "XYT") == 11, sum(meta_s1e$group == "XYT-WT") == 5)
m_s1e <- as.matrix(raw_s1e[tts1e$ID, ])
diff_s1e <- rowMeans(m_s1e[, meta_s1e$sample[meta_s1e$group == "XYT"]]) -
  rowMeans(m_s1e[, meta_s1e$sample[meta_s1e$group == "XYT-WT"]])
stopifnot(max(abs(tts1e$logFC - diff_s1e)) < 1e-10) # logFC = XYT - XYT-WT
rm(raw_s1e, m_s1e)

tts1e$y <- -log10(tts1e$adj.P.Val)

## ---- volcano_nice() thresholds ----
hAss_s1e <- -log10(0.05)
xlim_s1e <- ceiling(max(abs(tts1e$logFC)))
vAss_s1e <- xlim_s1e / 10
xneg_s1e <- function(x) abs(hAss_s1e - 1 + x / (x + vAss_s1e))
xpos_s1e <- function(x) abs(hAss_s1e - 1 + x / (x - vAss_s1e))
tts1e$col <- "ns"
tts1e$col[tts1e$logFC < -vAss_s1e & tts1e$y > xneg_s1e(tts1e$logFC)] <- "down"
tts1e$col[tts1e$logFC > vAss_s1e & tts1e$y > xpos_s1e(tts1e$logFC)] <- "up"
tts1e <- tts1e[order(tts1e$adj.P.Val), ]
# capped at 8, as for S1D: lipid species names are long relative to a 70 mm panel
tts1e$label <- ifelse(tts1e$col != "ns" & seq_len(nrow(tts1e)) <= 8, tts1e$ID, NA)
print(table(tts1e$col))
cat("labelled:", sum(!is.na(tts1e$label)), "\n")
tts1e <- tts1e[order(tts1e$col != "ns"), ]

ymax_s1e <- ceiling(max(tts1e$y))
xs_neg <- seq(-xlim_s1e, -vAss_s1e - 1e-4, length.out = 4000)
xs_pos <- seq(vAss_s1e + 1e-4, xlim_s1e, length.out = 4000)
curves_s1e <- rbind(
  data.frame(x = xs_neg, y = xneg_s1e(xs_neg), side = "neg"),
  data.frame(x = xs_pos, y = xpos_s1e(xs_pos), side = "pos")
)
curves_s1e <- curves_s1e[curves_s1e$y <= ymax_s1e + 0.5, ]

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
# (Copied from figure_4.R 4C; one addition: angles = optional list giving, per
# label, the allowed leader directions in degrees, default every 10 degrees.)
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL, angles = NULL) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in (if (is.null(angles)) seq(0, 350, by = 10) else angles[[k]]) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
cols_s1e <- c(ns = "grey65", down = "#e54141", up = "#4173d8")
# one definition for place_labels() and ggsave(), as for S1D above
# (was 3.4 x 3.2 in declared against a 2.74 x 2.58 in save)
w_s1e <- SUPP$half / 25.4
h_s1e <- 45 / 25.4   # 65 -> 45 mm on 20 Dec 2026 to free page room for S1I

ps1e <- ggplot(tts1e, aes(logFC, y)) +
  geom_point(aes(colour = col), size = 1.1, stroke = 0) +
  geom_line(data = curves_s1e, aes(x, y, group = side), colour = "black", linewidth = 0.45) +
  annotate("text", x = c(-xlim_s1e, xlim_s1e) * 0.97, y = 0.08, hjust = c(0, 1), vjust = 0,
           label = c("XYT-WT", "FCG XYT"),
           colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = cols_s1e) +
  scale_x_continuous(breaks = seq(-6, 6, 3), labels = minus) +
  scale_y_continuous(breaks = 0:ymax_s1e) +
  coord_cartesian(xlim = c(-xlim_s1e, xlim_s1e), ylim = c(0, ymax_s1e + 0.5), clip = "off") +
  labs(x = "log2FC (FCG XYT / XYT-WT)", y = "-log10(FDR)") +
  fcgl_theme_supp() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.title.x = element_text(margin = margin(t = 2)),
    plot.margin = margin(8, 6, 4, 4)
  )

# label text avoids all lipids and the threshold curves; leaders may cross points
lab_s1e <- tts1e %>% filter(!is.na(label))
lp_s1e <- place_labels(
  ps1e,
  rbind(data.frame(x = tts1e$logFC, y = tts1e$y), data.frame(x = curves_s1e$x, y = curves_s1e$y)),
  data.frame(x = lab_s1e$logFC, y = lab_s1e$y, label = lab_s1e$label),
  width = w_s1e, height = h_s1e, fontsize = 6,
  r_in = 0.012, pad_in = 0.006, seg_pad_in = 0.004,
  seg_pts = data.frame(x = 1e6, y = 1e6)
)
lp_s1e$col <- lab_s1e$col[match(lp_s1e$label, lab_s1e$label)]
ps1e <- ps1e +
  geom_segment(data = lp_s1e, aes(x = x, y = y, xend = sx, yend = ly, colour = col), linewidth = 0.25) +
  geom_text(
    data = lp_s1e, aes(x = lx, y = ly, label = label, hjust = hjust, colour = col),
    size = pt(FCG$annot_small), family = "Arial", vjust = 0.5
  )

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1E_lipid_volcano_XYT_vs_XYT_WT.pdf"),
  plot = ps1e,
  width = w_s1e,
  height = h_s1e,
  units = "in",
  device = cairo_pdf
)


### Fig. S1 - Lipid structural effects regression for SM, BMP and PG (S1F-S1H) ###
#
# Per lipid class, the FCG gonadal log2 fold change (limma, Testes vs Ovaries,
# 43 mice; positive = higher in testes) against total chain length (C) and
# against total double bonds (DB), as in Aurelien's workflow
# 06_structural_analysis.R (create_structural_plot(), panels 1 and 2; his
# structural_model/lipid_only_plots/<class>_structural_effects.pdf). Panel 3
# of his plots (C x DB squares coloured by logFC) is the main-figure 1E-1H
# tiles and is not repeated here.
# Source: structural_model/lipids_with_structure.csv. The multivariate model
# logfc ~ chain_length + db_position + chain_length:db_position is refitted
# per class and must equal lipid_only_class_coefficients.csv and
# lipid_only_class_summaries.csv (n, R^2, term p-values). Title: class, n, R^2;
# subtitle of each panel: the p-value of that term in the multivariate model
# (formatted as his format_pval()), green (#00BA38) when p < 0.05, else grey.
# Lines: bivariate lm fit with 95% band (geom_smooth(method = "lm")), drawn
# for visualisation only, coloured like the subtitle. Axis ranges are shared
# by the four classes (range over SM, BMP, PG, TG + 5% padding), as in his
# plots. Writes FigS1F (SM), FigS1G (BMP), FigS1H (PG), FigS1I (TG).

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

dir_s1fi <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model")

## ---- data ----
str_s1fi <- read.csv(file.path(dir_s1fi, "lipids_with_structure.csv"))
coef_s1fi <- read.csv(file.path(dir_s1fi, "lipid_only_class_coefficients.csv"))
summ_s1fi <- read.csv(file.path(dir_s1fi, "lipid_only_class_summaries.csv"))

# SPLIT NOTE: this section also produced the TG panel, which is published
# as S2A and is written by figure_s2.R. Both scripts fit all four classes
# so the shared axis ranges are identical; only the panels written differ.
emit_struct <- data.frame(class = c('SM', 'BMP', 'PG'),
                          panel = c('F', 'G', 'H'))   # S1F, S1G, S1H

# all four classes are fitted: the axis ranges below are shared across them
panels_s1fi <- data.frame(
  panel = c("F", "G", "H", "I"),
  class = c("SM", "BMP", "PG", "TG"),
  n = c(35, 22, 48, 164)
)

focus_s1fi <- str_s1fi %>%
  filter(lipid_class %in% panels_s1fi$class, !is.na(chain_length), !is.na(db_position), !is.na(logfc))
pad_range <- function(v) range(v) + c(-1, 1) * 0.05 * diff(range(v))
xlim_c_s1fi <- pad_range(focus_s1fi$chain_length)
xlim_db_s1fi <- pad_range(focus_s1fi$db_position)
ylim_s1fi <- pad_range(focus_s1fi$logfc)

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
# format_pval() of workflow 06, with a Unicode minus in the exponent
format_p_s1fi <- function(p) {
  if (p < 0.001) return(sub("e-0?", "e−", sprintf("%.2e", p)))
  if (p < 0.01) return(sprintf("%.3f", p))
  sprintf("%.2f", p)
}

for (i in which(panels_s1fi$class %in% emit_struct$class)) {
  cl <- panels_s1fi$class[i]
  d <- focus_s1fi %>% filter(lipid_class == cl)
  fit <- summary(lm(logfc ~ chain_length + db_position + chain_length:db_position, data = d))
  pv <- fit$coefficients[c("chain_length", "db_position", "chain_length:db_position"), "Pr(>|t|)"]
  ref_p <- coef_s1fi %>% filter(lipid_class == cl)
  ref_p <- setNames(ref_p$p_value, ref_p$term)[names(pv)]
  ref_s <- summ_s1fi %>% filter(lipid_class == cl)
  stopifnot(
    nrow(d) == panels_s1fi$n[i], ref_s$n_lipids == nrow(d),
    abs(fit$r.squared - ref_s$r_squared) < 1e-10, max(abs(pv - ref_p)) < 1e-10
  )
  cat(cl, ": n =", nrow(d), " R2 =", round(fit$r.squared, 3), " p(C) =", signif(pv[1], 3),
      " p(DB) =", signif(pv[2], 3), " p(CxDB) =", signif(pv[3], 3), "\n")

  sig_col <- function(p) if (p < 0.05) "#00BA38" else "grey50"
  col_c <- sig_col(pv[["chain_length"]])
  col_db <- sig_col(pv[["db_position"]])

  base_theme <- fcgl_theme_supp() +
    theme(
      plot.title = element_text(size = FCG$plot_title, face = "bold"),
      axis.text = element_text(size = FCG$axis_text, colour = "black"),
      axis.title = element_text(size = FCG$axis_title),
      axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3, colour = "black")
    )

  p_c <- ggplot(d, aes(x = chain_length, y = logfc)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_point(colour = "#2E86AB", alpha = 0.6, size = 1.2, shape = 15) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = col_c, linewidth = 0.6) +
    scale_y_continuous(labels = minus) +
    scale_x_continuous(labels = minus) +
    coord_cartesian(xlim = xlim_c_s1fi, ylim = ylim_s1fi) +
    labs(
      title = sprintf("%s (n = %d, R² = %.3f)", cl, nrow(d), fit$r.squared),
      subtitle = paste0("Chain length: p = ", format_p_s1fi(pv[["chain_length"]])),
      x = "Chain length (C)", y = "LogFC (gonadal male vs female)"
    ) +
    base_theme +
    theme(
      plot.subtitle = element_text(size = FCG$annot_small, colour = col_c, face = "bold"),
      axis.title.x = element_text(colour = col_c, face = if (pv[["chain_length"]] < 0.05) "bold" else "plain")
    )

  p_db <- ggplot(d, aes(x = db_position, y = logfc)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_point(colour = "#2E86AB", alpha = 0.6, size = 1.2, shape = 15) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = col_db, linewidth = 0.6) +
    scale_y_continuous(labels = minus) +
    scale_x_continuous(labels = minus) +
    coord_cartesian(xlim = xlim_db_s1fi, ylim = ylim_s1fi) +
    labs(
      title = " ",
      subtitle = paste0("Double bonds: p = ", format_p_s1fi(pv[["db_position"]])),
      x = "Double bonds (DB)", y = NULL
    ) +
    base_theme +
    theme(
      plot.subtitle = element_text(size = FCG$annot_small, colour = col_db, face = "bold"),
      axis.title.x = element_text(colour = col_db, face = if (pv[["db_position"]] < 0.05) "bold" else "plain")
    )

  ggsave(
    filename = sprintf(fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1%s_%s_structural_effects.pdf"),
                       emit_struct$panel[match(cl, emit_struct$class)], cl),
    plot = p_c + p_db + plot_layout(ncol = 2),
    width = 2.7413,
    height = 1.4337,
    units = "in",
    device = cairo_pdf
  )
}


### Fig. S1I - the lipid classes Figure 1D cannot show ###

# This panel has one producer, and it is not this script: it is
# scripts/reports/saved_panels_lipids.R::msp_sparse_lipid_classes, rendered by
# render_saved_manuscript_panels.R into results/figure_panels/FigureS1. Drawing it
# a second time here would give the supplement a version the repository does not
# make, so the committed panel is copied into the build tree instead. Re-render it
# there first if it has changed.
s1i_src <- file.path(repo_s1d, "results/figure_panels/FigureS1/FigureS1I.pdf")
stopifnot(file.exists(s1i_src))
stopifnot(file.copy(s1i_src,
  fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS1I_sparse_lipid_classes.pdf"),
  overwrite = TRUE))


### Fig. S1 - Assemble full figure (supp_figures/FigureS1.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S1"))
