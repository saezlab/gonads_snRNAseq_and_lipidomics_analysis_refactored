### Figure S2 panels ###
#
# TG structural regression, XX vs XO female liver lipidomics, published mouse liver
# lipidomes, gonad x chromosome model.
#
# Sections in this file:
#   S2A
#   S2B (added 2026-12-01; was tmp_xo_lipidomics.R; writes Table S5)
#   S2C (was S2B until 2026-12-01)
#   S2D (was S2C until 2026-12-01)
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS2*.pdf, assembled into
# supp_figures/FigureS2.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S2 - Lipid structural effects regression for TG (S2A) ###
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
# plots. Writes S1F (SM), S1G (BMP) and S1H (PG) from figure_s1.R, and S2A (TG)
# here.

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
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

dir_s1fi <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model")

## ---- data ----
str_s1fi <- read.csv(file.path(dir_s1fi, "lipids_with_structure.csv"))
coef_s1fi <- read.csv(file.path(dir_s1fi, "lipid_only_class_coefficients.csv"))
summ_s1fi <- read.csv(file.path(dir_s1fi, "lipid_only_class_summaries.csv"))

# SPLIT NOTE: the SM, BMP and PG panels of this analysis are published as
# S1F-S1H and are written by figure_s1.R. Both scripts fit all four classes
# so the shared axis ranges are identical; only the panels written differ.
emit_struct <- data.frame(class = 'TG', panel = 'A')   # S2A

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
    filename = sprintf(fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS2%s_%s_structural_effects.pdf"),
                       emit_struct$panel[match(cl, emit_struct$class)], cl),
    plot = p_c + p_db + plot_layout(ncol = 2),
    width = 2.7413,
    height = 1.4337,
    units = "in",
    device = cairo_pdf
  )
}


### Fig. S2 - XX vs XO female liver lipidomics (S2B) ###
#
# Added 2026-12-01 for Reviewer 1 point 13 (sex-chromosome effects on hepatic
# lipids). Was tmp_xo_lipidomics.R until 2026-12-01 (archived in
# archive/pre_cleanup_20261201/).
# Mice: 3-month-old females with ovaries, B6J.Cg-Y(IsXPAR;Y)Ei/EiJArnoMmucd;
# 14 XO and 10 XX, 9 pooled QCs, one batch, both ionisation modes (facility run
# 20260619). XO vs XX compares one X with two, with ovaries in both groups and
# no Y, so it does not depend on the X-derived duplication on the FCG Y(Sry-).
# Input: xo_lipidomics/20260619_Lipidomics_YS_XXvsXO_{neg,pos}.zip, MS-DIAL
# Normalized-TIC exports read in place with unz() (nothing extracted).
# Modes merged with one feature per full Metabolite name, keeping the feature
# with the highest mean QC intensity (as for the GDX hormone-arm lipidomics);
# internal standards dropped -> 942 lipids. limma on log2 values, ~ karyotype
# (XO vs XX), the pipeline of the FCG lipid tests (S2D, Fig. S1B); BMIS
# normalisation printed as a sensitivity check.
# Panel: XO - XX limma t against the FCG chromosomal t (XY vs XX, workflow 03
# two-group contrast, as Fig. S1B) for lipids matched by molecular species
# (MS-DIAL "Cer 34:1;O2|Cer 18:1;O2/16:0" -> FCG "Cer(18:1;O2/16:0)").
# Red/blue: nominal p < 0.05 in XO vs XX (higher in XX / XO). Text: Spearman rho
# over all matched lipids and after centring t within lipid class.
# Table: figure_source_data/TableS5_XO_vs_XX_lipidomics.csv (all 942 lipids).
# SUPERSEDED (25 Dec 2026): this section still merges the two facility exports itself, one row per
# name, so its 942 lipids and every number in the NOTE below are from before the 22 December 2026
# deduplication (Workflow 49). Figure S2B and Table S5 come from scripts/reports/cohort_panels_xo.R
# (Workflow 19, --cohort=xo) on 799 lipids, 609 of them matched to FCG. The file written here goes to
# FCGL_ROOT, not into the repository, and is not the released Table S5.
# NOTE (numbers, computed): TIC: 0 of 942 at FDR < 0.05 (min FDR 0.45), 99
# (10.5%) nominal p < 0.05, max |t| 3.21; BMIS: 0 at FDR < 0.05, 62 (6.6%).
# 698 lipids matched to FCG; Spearman rho 0.418 (p < 1e-15); class-centred
# rho 0.244 (p = 6.5e-11); 1 lipid nominal in both, same direction.

library(dplyr)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

xo_dir_s2b <- "fcgl_paper/xo_lipidomics"  # old-path key; files resolved by fcgl_path()
repo_s2b <- FCGL_REPO

## ---- read both modes (MS-DIAL export: 4 header rows; groups in the Class row) ----
read_xo_s2b <- function(mode, norm) {
  zipf <- fcgl_path(xo_dir_s2b, sprintf("20260619_Lipidomics_YS_XXvsXO_%s.zip", mode))
  inner <- sprintf("%s/%s_curated.txt", norm, sub("Normalized_", "Normalized-", norm))
  lines <- sub("\r$", "", readLines(unz(zipf, inner)))
  cls <- strsplit(lines[1], "\t")[[1]]
  x <- read.delim(text = lines[-(1:4)], check.names = FALSE, quote = "")
  cls <- c(cls, rep("", ncol(x) - length(cls)))
  samples <- data.frame(sample = names(x)[cls %in% c("XO", "XX", "QC")], karyotype = cls[cls %in% c("XO", "XX", "QC")])
  x$mode <- mode
  x$avg_qc <- rowMeans(x[, samples$sample[samples$karyotype == "QC"]])
  list(x = x, samples = samples)
}
merge_xo_s2b <- function(norm) {
  neg <- read_xo_s2b("neg", norm); pos <- read_xo_s2b("pos", norm)
  stopifnot(identical(neg$samples, pos$samples))
  common <- intersect(names(neg$x), names(pos$x))
  lip <- rbind(neg$x[, common], pos$x[, common])
  lip <- lip[!grepl("^IS", lip$Ontology) & !grepl("^IS:", lip$`Metabolite name`), ]
  lip <- lip %>% group_by(`Metabolite name`) %>% slice_max(avg_qc, n = 1, with_ties = FALSE) %>%
    ungroup() %>% as.data.frame()
  list(lip = lip, samples = neg$samples)
}
tic_s2b <- merge_xo_s2b("Normalized_TIC")
bmis_s2b <- merge_xo_s2b("Normalized_BMIS")
smp_s2b <- tic_s2b$samples[tic_s2b$samples$karyotype != "QC", ]
stopifnot(sum(smp_s2b$karyotype == "XO") == 14, sum(smp_s2b$karyotype == "XX") == 10, nrow(tic_s2b$lip) == 942)

## ---- limma XO vs XX ----
karyo_s2b <- factor(smp_s2b$karyotype, levels = c("XX", "XO"))
des_s2b <- model.matrix(~ karyo_s2b)
fit_xo_s2b <- function(lip) {
  m <- log2(as.matrix(lip[, smp_s2b$sample])); rownames(m) <- lip$`Metabolite name`
  stopifnot(all(is.finite(m)))
  topTable(eBayes(lmFit(m, des_s2b)), coef = "karyo_s2bXO", number = Inf, sort.by = "none")
}
tt_s2b <- fit_xo_s2b(tic_s2b$lip)
tb_s2b <- fit_xo_s2b(bmis_s2b$lip)
for (k in list(list("TIC", tt_s2b), list("BMIS", tb_s2b))) {
  cat(sprintf("%s: %d lipids, FDR < 0.05: %d (min FDR %.2f), nominal p < 0.05: %d (%.1f%%), max |t| %.2f\n",
              k[[1]], nrow(k[[2]]), sum(k[[2]]$adj.P.Val < 0.05), min(k[[2]]$adj.P.Val),
              sum(k[[2]]$P.Value < 0.05), 100 * mean(k[[2]]$P.Value < 0.05), max(abs(k[[2]]$t))))
}

## ---- match to the FCG chromosomal contrast (XY vs XX) ----
env_s2b <- new.env()
load(file.path(repo_s2b, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = env_s2b)
fcg_s2b <- env_s2b$ttop_full_list[["XY vs XX"]][["XY vs XX"]]
rm(env_s2b)
fcg_s2b$lipid_fcg <- if ("ID" %in% names(fcg_s2b)) fcg_s2b$ID else rownames(fcg_s2b)
to_fcg_s2b <- function(x) sub("^(\\S+) (.*)$", "\\1(\\2)", ifelse(grepl("\\|", x), sub("^.*\\|", "", x), x))
res_s2b <- data.frame(lipid = rownames(tt_s2b), class = tic_s2b$lip$Ontology, mode = tic_s2b$lip$mode,
                      logFC_XO_vs_XX = tt_s2b$logFC, t = tt_s2b$t, P.Value = tt_s2b$P.Value, adj.P.Val = tt_s2b$adj.P.Val,
                      t_BMIS = tb_s2b$t[match(rownames(tt_s2b), rownames(tb_s2b))],
                      P.Value_BMIS = tb_s2b$P.Value[match(rownames(tt_s2b), rownames(tb_s2b))])
res_s2b$lipid_fcg <- to_fcg_s2b(res_s2b$lipid)
mi_s2b <- match(res_s2b$lipid_fcg, fcg_s2b$lipid_fcg)
res_s2b$fcg_t_XY_vs_XX <- fcg_s2b$t[mi_s2b]
res_s2b$fcg_P_XY_vs_XX <- fcg_s2b$P.Value[mi_s2b]
cmp_s2b <- res_s2b[!is.na(res_s2b$fcg_t_XY_vs_XX), ]
cmp_s2b <- cmp_s2b[!duplicated(cmp_s2b$lipid_fcg), ]
rho_s2b <- cor.test(cmp_s2b$t, cmp_s2b$fcg_t_XY_vs_XX, method = "spearman", exact = FALSE)
cc_s2b <- function(v) ave(v, cmp_s2b$class, FUN = function(z) z - mean(z))
rhocc_s2b <- cor.test(cc_s2b(cmp_s2b$t), cc_s2b(cmp_s2b$fcg_t_XY_vs_XX), method = "spearman", exact = FALSE)
cat(sprintf("matched %d of %d; Spearman rho %.3f (p = %.2g); class-centred rho %.3f (p = %.2g); nominal in both: %d\n",
            nrow(cmp_s2b), nrow(res_s2b), rho_s2b$estimate, rho_s2b$p.value, rhocc_s2b$estimate, rhocc_s2b$p.value,
            sum(cmp_s2b$P.Value < 0.05 & cmp_s2b$fcg_P_XY_vs_XX < 0.05)))
write.csv(res_s2b[order(res_s2b$P.Value), ],
          fcgl_path("fcgl_paper/figure_source_data/TableS5_XO_vs_XX_lipidomics.csv"),
          row.names = FALSE)

## ---- plot ----
cmp_s2b$col <- ifelse(cmp_s2b$P.Value >= 0.05, "ns", ifelse(cmp_s2b$t > 0, "XO", "XX"))
cmp_s2b <- cmp_s2b[order(cmp_s2b$col != "ns"), ]
minus_s2b <- function(v) gsub("-", "−", format(v, trim = TRUE))
lab_s2b <- sprintf("ρ = %.2f (%d lipids)\nwithin class ρ = %.2f\nXO vs XX: 0 of %d at FDR < 0.05",
                   rho_s2b$estimate, nrow(cmp_s2b), rhocc_s2b$estimate, nrow(res_s2b))
p_s2b <- ggplot(cmp_s2b, aes(fcg_t_XY_vs_XX, t, colour = col)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_point(size = 0.5, stroke = 0) +
  annotate("text", x = 4.7, y = -3.95, label = lab_s2b, hjust = 1, vjust = 0, family = "Arial",
           size = pt(FCG$annot_small), lineheight = 0.9) +
  scale_colour_manual(values = c(ns = "grey70", XX = "#e54141", XO = "#4173d8"),
                      breaks = c("XX", "XO"), labels = c("Higher in XX", "Higher in XO"), name = NULL) +
  scale_x_continuous(breaks = seq(-4, 4, 2), labels = minus_s2b) +
  scale_y_continuous(breaks = seq(-4, 4, 2), labels = minus_s2b) +
  coord_cartesian(xlim = c(-4.8, 4.8), ylim = c(-4, 4)) +
  labs(x = "FCG chromosomal t (XY − XX)", y = "Female t (XO − XX)") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = FCG$axis_text),
    legend.key.size = unit(2.5, "mm"),
    legend.margin = margin(-4, 0, 0, 0),
    plot.margin = margin(4, 6, 2, 4)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 1.6)))

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS2B_XO_vs_XX_lipidomics.pdf"),
  plot = p_s2b,
  width = SUPP$half / 25.4,
  height = 58 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S2 - Comparison with published liver lipidomes (S2C) ###
#
# Gonadal sex-biased hepatic lipids (FCG, Testes vs Ovaries, 43 mice) compared
# with two published mouse liver lipidomes (downloaded 2026-11-22; files,
# URLs and sha256 in figure_source_data/published/*/PROVENANCE.md):
#  - Soares et al. 2017 NMR Biomed 30:e3761 (doi:10.1002/nbm.3761): C57BL/6
#    males vs females, 11 months, chow, LC-MS (HILIC). No numeric supplement
#    exists; values are the bar heights of Fig. 5 read from the vector drawing
#    of the publisher PDF (open copy on EPFL Infoscience), see
#    soares_2017/derived/soares2017_fig5_digitised.csv. Fig. 5A = class
#    "fold change in female relative to male" (F/M - 1; the text's "DAG in
#    females about one-half of males" matches -0.49), converted to
#    log2(M/F) = -log2(1 + value). Fig. 5B-F = % of class per species, male
#    and female means; effect = log2(%M / %F).
#  - Surma et al. 2021 Sci Rep 11:19364 (doi:10.1038/s41598-021-98702-5):
#    young adult C57BL/6 (inbred) and CD-1 (outbred) mice, 2 chow diets,
#    shotgun lipidomics; Supplementary Data 1 (MOESM1, sheet "Lipidomes")
#    gives pmol per lipid per animal. Liver: 23 animals (12 F, 11 M). mol% =
#    feature / animal total x 100; effect = sexm coefficient of
#    lm(log2 mol% ~ sex + diet + genetics) (= log2 M/F adjusted for diet and
#    strain). Species: detected in >= 6 animals of each sex.
# FCG effect: limma ~0 + gonadal_type, contrast Testes - Ovaries on log2 of
# fcg_liver_csb126_matrix.csv (as runLimma() in workflow 03; reproduces
# the stored "Testes vs Ovaries" logFC, checked below), applied to abundances
# summed per sum composition / class within each mouse. Positive = male
# (Testes), blue; negative = female (Ovaries), red.
#
# 2026-12-23: both lipid-matrix reads in this file (S2C here and S2D below) were
# repointed from the superseded ../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv
# (1,254 features) to the canonical
# ../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv (1,069 features)
# that the 22 December deduplication (Workflow 49) made canonical, and that every
# saved result is now fitted on. Same layout, so only the path changed; the counts
# in this file were re-measured on the new matrix.
# Matching rule (sum composition, LIPID MAPS shorthand): sum of chain carbons
# and double bonds over all acyl/alkyl chains; P-x:y -> O-x:(y+1); ether
# lipids form their own class ("PC O-", "PE O-"); sphingolipids carry the
# total oxygen count (;O2 base, +1 for a hydroxylated FA ";O" or "(2OH)");
# other oxidised species (";O") are kept apart and do not match. CE: the
# fatty acid only (Surma "CE 27:1;0-18:1;0" = CE 18:1). Class synonyms
# DAG = DG, TAG = TG, LBPA = BMP, GlcCer = HexCer, PtdCho = PC, PtdEt = PE,
# PtdIns = PI, PtdSer = PS. Soares classes are LC (HILIC) class totals, so
# PC = PC + PC O-, PE = PE + PE O- for that comparison; Soares SLBPA has no
# counterpart. Soares species are % of class, so the FCG effect for them is
# computed on the share of the species in the same class total (like for
# like); "1-alkyl,2-acyl" = PE O-, "monoacyl" = LPE (shown in their PE panel).
# Class level = log2FC of class totals in both datasets (classes detected in
# >= 6 Surma animals per sex; LPS is not).
# Several FCG molecular species / sum-only entries are summed into one sum
# composition (n_fcg_features in Table S3).

library(dplyr)
library(readr)
library(readxl)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggrepel)
library(patchwork)
library(tidyr)

repo_s1j <- FCGL_REPO
pub_s1j <- "fcgl_paper/figure_source_data/published"  # old-path key; files resolved by fcgl_path()

## ---- FCG data (load_lipidomic_data() + load_metadata() of workflow 03) ----
lip_s1j <- as.data.frame(read_csv(file.path(repo_s1j, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(lip_s1j) <- lip_s1j[["Unnamed: 0"]]
lip_s1j <- as.data.frame(t(lip_s1j[, -1]))
names(lip_s1j) <- gsub("-", "_", gsub("-0", "-", names(lip_s1j)))
meta_s1j <- as.data.frame(read_excel(file.path(repo_s1j, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta_s1j)[1] <- "sample"
rna_s1j <- unique(gsub("-", "_", read.csv(file.path(repo_s1j, "data/RNA/meta_data_df.csv"))$sample_name))
meta_s1j <- meta_s1j %>% filter(sample %in% colnames(lip_s1j), sample %in% rna_s1j)
raw_s1j <- as.matrix(lip_s1j[, meta_s1j$sample]) # relative abundance (not log)
stopifnot(all(dim(raw_s1j) == c(1069, 43)), all(raw_s1j > 0))
gon_s1j <- factor(meta_s1j$gonadal_type, levels = c("Ovaries", "Testes"))
stopifnot(sum(gon_s1j == "Testes") == 22, sum(gon_s1j == "Ovaries") == 21)

fcg_limma_s1j <- function(m) { # m: features x mice, positive values; returns Testes - Ovaries on log2
  des <- model.matrix(~ 0 + gon_s1j)
  colnames(des) <- levels(gon_s1j)
  fit <- eBayes(contrasts.fit(lmFit(log2(m), des), makeContrasts(Testes - Ovaries, levels = des)))
  data.frame(key = rownames(m), logFC = fit$coefficients[, 1], t = fit$t[, 1], P = fit$p.value[, 1])
}

# check: reproduces the stored workflow 03 result
env_s1j <- new.env()
load(file.path(repo_s1j, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = env_s1j)
tto_s1j <- env_s1j$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_s1j)
chk_s1j <- fcg_limma_s1j(raw_s1j)
stopifnot(max(abs(chk_s1j$logFC - tto_s1j$logFC[match(chk_s1j$key, tto_s1j$ID)])) < 1e-8)

## ---- nomenclature harmonisation (sum composition) ----
class_syn_s1j <- c(DAG = "DG", TAG = "TG")
sum_comp_s1j <- function(cls, body) {
  # cls: class token; body: chain part, e.g. "O-16:0_18:1", "18:1;O2/24:0(2OH)", "34:1;2"
  ether <- grepl("^[OP]-", body)
  plasm <- grepl("^P-", body)
  ch <- regmatches(body, gregexpr("[0-9]+:[0-9]+", body))[[1]]
  if (length(ch) == 0) return(NA_character_)
  cc <- sum(as.integer(sub(":.*", "", ch)))
  db <- sum(as.integer(sub(".*:", "", ch))) + plasm
  sphingo <- grepl(";O[0-9]", body)
  if (sphingo) {
    ox <- as.integer(sub(".*;O([0-9]).*", "\\1", regmatches(body, regexpr(";O[0-9]", body))))
    ox <- ox + grepl("/[0-9]+:[0-9]+;O($|[^0-9])", body) + grepl("\\(2OH\\)", body)
    return(sprintf("%s %d:%d;O%d", cls, cc, db, ox))
  }
  sprintf("%s %s%d:%d%s", cls, ifelse(ether, "O-", ""), cc, db, ifelse(grepl(";O", body), ";O", ""))
}
fcg_names_s1j <- data.frame(ID = rownames(raw_s1j)) %>%
  mutate(
    cls = sub("\\(.*", "", ID),
    body = sub("^[^(]*\\((.*)\\)$", "\\1", ID),
    cls = ifelse(grepl("^[OP]-", body), paste(cls, "O-"), cls),
    sum_comp = mapply(sum_comp_s1j, sub(" O-", "", cls), body)
  )
fcg_names_s1j$sum_comp <- sub("^(\\S+) O-", "\\1 O-", fcg_names_s1j$sum_comp)
# Plasmalogen spot-check: the P- prefix adds one double bond and the feature is
# reported as an ether (O-) sum composition. The old example, PE(P-16:0_20:4)
# -> "PE O-36:5", is no longer in the matrix (dropped by the 22 December
# deduplication, Workflow 49), so an example that survives is used instead.
stopifnot(fcg_names_s1j$sum_comp[fcg_names_s1j$ID == "PE(P-16:0_18:1)"] %in% c("PE O-34:2", NA),
          fcg_names_s1j$sum_comp[fcg_names_s1j$ID == "SM(18:1;O2/22:1)"] == "SM 40:2;O2")

agg_s1j <- function(m, groups) { # sum rows of m within groups
  g <- factor(groups)
  out <- rowsum(m, g, reorder = TRUE)
  out
}
ok_s1j <- !is.na(fcg_names_s1j$sum_comp)
fcg_sp_mat_s1j <- agg_s1j(raw_s1j[ok_s1j, ], fcg_names_s1j$sum_comp[ok_s1j])
fcg_sp_s1j <- fcg_limma_s1j(fcg_sp_mat_s1j) %>%
  mutate(n_fcg_features = as.integer(table(fcg_names_s1j$sum_comp[ok_s1j])[key]))
fcg_cls_mat_s1j <- agg_s1j(raw_s1j, fcg_names_s1j$cls)
fcg_cls_s1j <- fcg_limma_s1j(fcg_cls_mat_s1j)

## ---- Surma et al. 2021 (Supplementary Data 1, sheet "Lipidomes", liver) ----
sur_s1j <- fcgl_read_sheet(fcgl_path(pub_s1j, "surma_2021/41598_2021_98702_MOESM1_ESM.xlsx"), sheet = "Lipidomes") %>%
  filter(organ == "Liver") %>%
  transmute(animal, sex, genetics, diet = factor(diet), feature, pmol = `n (pmol)`) %>%
  group_by(animal) %>%
  mutate(molpct = 100 * pmol / sum(pmol)) %>%
  ungroup() %>%
  mutate(
    cls0 = sub("^([A-Za-z]+( O-)?) .*", "\\1", feature),
    cls = ifelse(sub(" O-", "", cls0) %in% names(class_syn_s1j),
                 paste0(class_syn_s1j[sub(" O-", "", cls0)], ifelse(grepl(" O-", cls0), " O-", "")), cls0),
    body = sub("^[A-Za-z]+( O-)? ", "", feature),
    body = ifelse(cls == "CE", sub("^27:1;0-", "", body), body), # CE: fatty acid only
    # Surma ";n" = hydroxyl count; sphingolipid ";2" = ;O2, glycerolipid ";0" = none
    body = ifelse(cls %in% c("Cer", "HexCer", "SM"), sub(";([0-9])", ";O\\1", body), gsub(";0", "", body)),
    body = ifelse(grepl(" O-", cls), paste0("O-", body), body),
    sum_comp = mapply(sum_comp_s1j, sub(" O-", "", cls), body)
  )
stopifnot(n_distinct(sur_s1j$animal) == 23, !anyNA(sur_s1j$sum_comp))
sur_animals_s1j <- distinct(sur_s1j, animal, sex, genetics, diet)
stopifnot(sum(sur_animals_s1j$sex == "f") == 12, sum(sur_animals_s1j$sex == "m") == 11)

sur_effect_s1j <- function(d, min_per_sex) { # d: animal, key, molpct (summed); lm per key
  d %>%
    inner_join(sur_animals_s1j, by = "animal") %>%
    group_by(key) %>%
    filter(sum(sex == "f") >= min_per_sex, sum(sex == "m") >= min_per_sex) %>%
    group_modify(~ {
      f <- summary(lm(log2(molpct) ~ sex + diet + genetics, data = .x))$coefficients
      data.frame(pub_effect = f["sexm", 1], pub_p = f["sexm", 4], pub_n_f = sum(.x$sex == "f"), pub_n_m = sum(.x$sex == "m"))
    }) %>%
    ungroup()
}
sur_sp_s1j <- sur_s1j %>% group_by(animal, key = sum_comp) %>% summarise(molpct = sum(molpct), n_pub = n(), .groups = "drop")
sur_nfeat_s1j <- sur_s1j %>% distinct(key = sum_comp, feature) %>% count(key, name = "n_pub_features")
sur_sp_s1j <- sur_effect_s1j(sur_sp_s1j, 6) %>% left_join(sur_nfeat_s1j, by = "key")
# ST excluded at class level: Surma ST = cholesterol (ST 27:1) only, FCG ST =
# sulfated sterols (ST(27:1;O;S) etc.) and ST(24:1;O4), i.e. different lipids
sur_cls_s1j <- sur_s1j %>% filter(cls != "ST") %>%
  group_by(animal, key = cls) %>% summarise(molpct = sum(molpct), .groups = "drop") %>%
  sur_effect_s1j(6)

## ---- Soares et al. 2017 (Fig. 5, digitised from the vector PDF) ----
soa_s1j <- read.csv(fcgl_path(pub_s1j, "soares_2017/derived/soares2017_fig5_digitised.csv"))
soa_cls_map_s1j <- c(DAG = "DG", TG = "TG", PG = "PG", LBPA = "BMP", PtdCho = "PC", PtdEt = "PE",
                     PtdSer = "PS", PtdIns = "PI", SM = "SM", Cer = "Cer", GlcCer = "HexCer") # SLBPA: none
soa_cls_s1j <- soa_s1j %>% filter(panel == "A", label %in% names(soa_cls_map_s1j)) %>%
  transmute(pub_name = label, key = soa_cls_map_s1j[label], pub_value = value, pub_effect = -log2(1 + value))
soa_sp_s1j <- soa_s1j %>% filter(panel != "A") %>%
  pivot_wider(id_cols = c(class, label), names_from = sex, values_from = value) %>%
  mutate(
    cls = c(TG = "TG", PtdCho = "PC", PtdEt = "PE", SM = "SM", PtdIns = "PI")[class],
    lab2 = sub("^(diacyl|monoacyl|1-alkyl,2-acyl)_", "", label),
    key = case_when(
      grepl("^monoacyl", label) ~ paste0("LPE ", lab2),
      grepl("^1-alkyl", label) ~ paste0("PE O-", lab2),
      cls == "SM" ~ paste0("SM ", lab2, ";O2"),
      TRUE ~ paste(cls, lab2)
    ),
    pub_effect = log2(M / F)
  )
# FCG like-for-like: share of each sum composition in the Soares class total
# (PC = PC + PC O-, PE = PE + PE O- + LPE as in their PE panel, TG, SM, PI)
soa_tot_cls_s1j <- list(TG = "TG", PC = c("PC", "PC O-"), PE = c("PE", "PE O-", "LPE"), SM = "SM", PI = "PI")
fcg_share_s1j <- bind_rows(lapply(names(soa_tot_cls_s1j), function(k) {
  keys <- soa_sp_s1j$key[soa_sp_s1j$cls == k]
  keys <- keys[keys %in% rownames(fcg_sp_mat_s1j)]
  in_cls <- fcg_names_s1j$cls %in% soa_tot_cls_s1j[[k]]
  tot <- colSums(raw_s1j[in_cls, , drop = FALSE])
  m <- sweep(fcg_sp_mat_s1j[keys, , drop = FALSE], 2, tot, "/")
  fcg_limma_s1j(m)
}))
# FCG class totals for the Soares classes
fcg_soa_cls_mat_s1j <- rbind(
  fcg_cls_mat_s1j[setdiff(unique(soa_cls_s1j$key), c("PC", "PE")), ],
  PC = colSums(fcg_cls_mat_s1j[c("PC", "PC O-"), ]),
  PE = colSums(fcg_cls_mat_s1j[c("PE", "PE O-"), ])
)
fcg_soa_cls_s1j <- fcg_limma_s1j(fcg_soa_cls_mat_s1j)

## ---- matched table (Table S3, file TableS3a) ----
mk_s1j <- function(pub, fcg, dataset, level, fcg_metric, pub_metric) {
  inner_join(pub, fcg, by = "key") %>%
    transmute(dataset, level, lipid = key, published_name = if ("pub_name" %in% names(.)) pub_name else key,
              fcg_log2FC = logFC, fcg_t = t, fcg_p = P,
              n_fcg_features = if ("n_fcg_features" %in% names(.)) n_fcg_features else NA_integer_,
              published_log2FC = pub_effect,
              published_p = if ("pub_p" %in% names(.)) pub_p else NA_real_,
              published_male = if ("M" %in% names(.)) M else NA_real_,
              published_female = if ("F" %in% names(.)) F else NA_real_,
              agree = sign(fcg_log2FC) == sign(published_log2FC),
              fcg_metric, published_metric = pub_metric)
}
nf_s1j <- fcg_sp_s1j %>% select(key, n_fcg_features)
tab_s1j <- bind_rows(
  mk_s1j(soa_sp_s1j %>% mutate(pub_name = paste(class, label)), fcg_share_s1j %>% left_join(nf_s1j, by = "key"),
         "Soares 2017", "species", "log2FC Testes/Ovaries of % of class (limma)",
         "log2(%M / %F) of % of class, Fig. 5B-F (digitised)"),
  mk_s1j(soa_cls_s1j, fcg_soa_cls_s1j, "Soares 2017", "class", "log2FC Testes/Ovaries of class total (limma)",
         "-log2(1 + F/M fold change), Fig. 5A (digitised)"),
  mk_s1j(sur_sp_s1j, fcg_sp_s1j, "Surma 2021", "species", "log2FC Testes/Ovaries of species total (limma)",
         "log2 M/F of mol%, lm(~ sex + diet + genetics), Suppl. Data 1"),
  mk_s1j(sur_cls_s1j, fcg_cls_s1j, "Surma 2021", "class", "log2FC Testes/Ovaries of class total (limma)",
         "log2 M/F of class mol%, lm(~ sex + diet + genetics), Suppl. Data 1")
)
write.csv(tab_s1j, fcgl_path("fcgl_paper/figure_source_data/TableS3a_published_lipidome_comparison.csv"),
          row.names = FALSE)

stats_s1j <- tab_s1j %>% group_by(dataset, level) %>%
  summarise(
    n = n(), agree_pct = 100 * mean(agree),
    r = cor(fcg_log2FC, published_log2FC), p_r = cor.test(fcg_log2FC, published_log2FC)$p.value,
    rho = cor(fcg_log2FC, published_log2FC, method = "spearman"),
    p_rho = suppressWarnings(cor.test(fcg_log2FC, published_log2FC, method = "spearman")$p.value),
    .groups = "drop")
print(as.data.frame(stats_s1j), digits = 3)
# species significant in both (FCG FDR-free nominal p < 0.05; published p < 0.05 where available)
print(tab_s1j %>% filter(level == "species", fcg_p < 0.05, is.na(published_p) | published_p < 0.05) %>%
        group_by(dataset) %>% summarise(n = n(), agree_pct = 100 * mean(agree)))

## ---- panel ----
minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
col_s1j <- c(male = "#4173d8", female = "#e54141", disagree = "grey65")
pd_s1j <- tab_s1j %>% mutate(col = ifelse(!agree, "disagree", ifelse(fcg_log2FC > 0, "male", "female")),
                             dataset = factor(dataset, levels = c("Soares 2017", "Surma 2021")))
fmt_p_s1j <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))
lab_s1j <- stats_s1j %>% mutate(
  dataset = factor(dataset, levels = levels(pd_s1j$dataset)),
  # Three lines: "n = 62, sign agreement 76%" overran the ~28 mm sub-panel.
  txt = sprintf("n = %d\nsign agreement %.0f%%\nr = %s, %s", n, agree_pct, sub("^-", "−", sprintf("%.2f", r)), fmt_p_s1j(p_r)))

theme_s1j <- fcgl_theme_supp() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text, face = "italic"),
    plot.title = element_text(size = FCG$plot_title, hjust = 0.5, margin = margin(b = 3)),
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.title = element_text(size = FCG$axis_title),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    panel.spacing = unit(6, "pt")
  )
# ann_x / ann_hjust: which top corner the n / agreement / r block sits in.
# ggrepel does not know the block is there, so on the class panels - where it
# has 11 and 18 labels to place and max.overlaps = Inf forces all of them out -
# the labels piled straight onto a top-left block. The class panels put it
# top-right, which their data leaves empty.
base_s1j <- function(d, l, ann_x = -Inf, ann_hjust = -0.04) {
  ggplot(d, aes(fcg_log2FC, published_log2FC)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.35) +
    geom_text(data = l, aes(y = Inf, label = txt), x = ann_x, inherit.aes = FALSE,
              hjust = ann_hjust, vjust = 1.1,
              family = "Arial", size = pt(FCG$annot_small), lineheight = 0.9) +
    scale_colour_manual(values = col_s1j, guide = "none") +
    scale_x_continuous(labels = minus, expand = expansion(mult = c(0.05, 0.08))) +
    scale_y_continuous(labels = minus, expand = expansion(mult = c(0.06, 0.28))) +
    facet_wrap(~ dataset, ncol = 1, scales = "free") +
    theme_s1j
}
p_sp_s1j <- base_s1j(filter(pd_s1j, level == "species"), filter(lab_s1j, level == "species")) +
  geom_point(aes(colour = col), size = 0.9, stroke = 0, alpha = 0.85) +
  labs(title = "Species", x = "FCG log2FC\n(gonadal male / female)", y = "Published log2FC (male / female)")
p_cl_s1j <- base_s1j(filter(pd_s1j, level == "class"), filter(lab_s1j, level == "class"),
                     ann_x = Inf, ann_hjust = 1.04) +
  geom_point(aes(colour = col), size = 1.3, stroke = 0) +
  geom_text_repel(aes(label = lipid, colour = col), family = "Arial", size = pt(FCG$annot_small), segment.size = 0.2,
                  min.segment.length = 0.2, box.padding = 0.25, point.padding = 0.15, force = 3, max.overlaps = Inf, seed = 1) +
  labs(title = "Class", x = "FCG log2FC\n(gonadal male / female)", y = NULL)
ps1j <- p_sp_s1j + p_cl_s1j + plot_layout(ncol = 2)

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS2C_published_lipidome_comparison.pdf"),
  plot = ps1j,
  # Full width: this is a 2x2 grid, so at 69.6 mm each sub-panel was ~32 mm and
  # the repelled class labels had nowhere to go. 85 mm tall, not 70: 18 class
  # labels in the Surma panel still had to overlap at 35 mm per sub-panel.
  width = SUPP$full / 25.4,
  height = 85 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S2 - Gonad x chromosome interaction model for lipid species (S2D) ###
#
# limma on the workflow 03 lipid matrix (log2 of fcg_liver_csb126_matrix.csv,
# 1,069 lipids, the 43 FCG mice shared with the snRNA-seq cohort), design
# ~ gonad * chromosome with SUM-TO-ZERO coding (contr.sum; Ovaries/XX = +1,
# Testes/XY = -1), so each main effect is averaged over the levels of the
# other factor. The coefficients are multiplied by -2 so that t and logFC read
# as Testes - Ovaries and XY - XX (t signs only flip). No saved result for this
# model exists in the analysis repo; it is computed here.
# x: gonadal main-effect t; y: chromosome main-effect t (left) and
# gonad x chromosome interaction t (right). Coloured: nominal p < 0.05 for the
# y term (red: higher in XX / negative interaction; blue: higher in XY /
# positive interaction). Dashed lines: |t| at p = 0.05 (moderated t df).
# NOTE (numbers, computed): in this factorial model 8.2% of lipids (88/1,069)
# have nominal p < 0.05 for chromosome, max |t| 4.84 (2 lipids at FDR < 0.05:
# PI(O-16:0_20:4), PS(16:0_18:2), both higher in XY),
# vs max |t| 27.4 for gonad; the interaction term has 0.7% (8), max |t| 2.71.
# (On the superseded 1,254-feature matrix: 7.4%, 93/1,254.)
# The manuscript's "2.7%, max |t| 3.5 vs 26.8" are the separate two-group
# contrasts XY vs XX and Testes vs Ovaries of workflow 03 (ttop_full_list.RData),
# not this model; both are printed below, and on the deduplicated matrix that
# 2.7% is now 3.1% (max |t| 3.48 vs 26.82).

library(dplyr)
library(readr)
library(readxl)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

repo_s1k <- FCGL_REPO

## ---- data (load_lipidomic_data() + load_metadata() of workflow 03) ----
lip_s1k <- as.data.frame(read_csv(file.path(repo_s1k, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(lip_s1k) <- lip_s1k[["Unnamed: 0"]]
lip_s1k <- log2(as.data.frame(t(lip_s1k[, -1])))
names(lip_s1k) <- gsub("-", "_", gsub("-0", "-", names(lip_s1k)))
meta_s1k <- as.data.frame(read_excel(file.path(repo_s1k, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta_s1k)[1] <- "sample"
rna_s1k <- unique(gsub("-", "_", read.csv(file.path(repo_s1k, "data/RNA/meta_data_df.csv"))$sample_name))
meta_s1k <- meta_s1k %>% filter(sample %in% colnames(lip_s1k), sample %in% rna_s1k)
m_s1k <- as.matrix(lip_s1k[, meta_s1k$sample])
stopifnot(all(dim(m_s1k) == c(1069, 43)), all(is.finite(m_s1k)))
print(table(meta_s1k$group))

## ---- limma: ~ gonad * chromosome, sum-to-zero coding ----
gon_s1k <- factor(meta_s1k$gonadal_type, levels = c("Ovaries", "Testes"))
chr_s1k <- factor(meta_s1k$allosome_type, levels = c("XX", "XY"))
des_s1k <- model.matrix(~ gon_s1k * chr_s1k, contrasts.arg = list(gon_s1k = contr.sum, chr_s1k = contr.sum))
fit_s1k <- eBayes(lmFit(m_s1k, des_s1k))
terms_s1k <- c(gonad = "gon_s1k1", chromosome = "chr_s1k1", interaction = "gon_s1k1:chr_s1k1")
res_s1k <- data.frame(
  ID = rownames(m_s1k),
  t_gonad = -fit_s1k$t[, terms_s1k["gonad"]],
  t_chrom = -fit_s1k$t[, terms_s1k["chromosome"]],
  t_int = fit_s1k$t[, terms_s1k["interaction"]], # (-1) * (-1): Testes x XY
  p_gonad = fit_s1k$p.value[, terms_s1k["gonad"]],
  p_chrom = fit_s1k$p.value[, terms_s1k["chromosome"]],
  p_int = fit_s1k$p.value[, terms_s1k["interaction"]]
)
# sign check: -2 x coefficient ~ marginal mean difference (unbalanced groups, so not exact)
gdiff_s1k <- rowMeans(m_s1k[, gon_s1k == "Testes"]) - rowMeans(m_s1k[, gon_s1k == "Ovaries"])
cdiff_s1k <- rowMeans(m_s1k[, chr_s1k == "XY"]) - rowMeans(m_s1k[, chr_s1k == "XX"])
stopifnot(
  cor(-2 * fit_s1k$coefficients[, terms_s1k["gonad"]], gdiff_s1k) > 0.99,
  cor(-2 * fit_s1k$coefficients[, terms_s1k["chromosome"]], cdiff_s1k) > 0.9,
  all(sign(-fit_s1k$coefficients[, terms_s1k["gonad"]]) == sign(res_s1k$t_gonad))
)
cat("sign check cor:", cor(-2 * fit_s1k$coefficients[, terms_s1k["gonad"]], gdiff_s1k),
    cor(-2 * fit_s1k$coefficients[, terms_s1k["chromosome"]], cdiff_s1k), "\n")

summ_s1k <- data.frame(
  term = c("gonad", "chromosome", "interaction"),
  n_p05 = c(sum(res_s1k$p_gonad < 0.05), sum(res_s1k$p_chrom < 0.05), sum(res_s1k$p_int < 0.05)),
  pct_p05 = 100 * c(mean(res_s1k$p_gonad < 0.05), mean(res_s1k$p_chrom < 0.05), mean(res_s1k$p_int < 0.05)),
  max_abs_t = c(max(abs(res_s1k$t_gonad)), max(abs(res_s1k$t_chrom)), max(abs(res_s1k$t_int))),
  n_fdr05 = c(sum(p.adjust(res_s1k$p_gonad, "BH") < 0.05), sum(p.adjust(res_s1k$p_chrom, "BH") < 0.05),
              sum(p.adjust(res_s1k$p_int, "BH") < 0.05))
)
print(summ_s1k)
stopifnot(summ_s1k$n_p05[2] == 88, summ_s1k$n_p05[3] == 8, summ_s1k$n_fdr05[2] == 2)
cat("Lowest-FDR chromosome lipids:\n")
print(head(res_s1k[order(res_s1k$p_chrom), c("ID", "t_chrom", "p_chrom")], 3))

# manuscript numbers: the two-group contrasts of workflow 03
env_s1k <- new.env()
load(file.path(repo_s1k, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = env_s1k)
xy_s1k <- env_s1k$ttop_full_list[["XY vs XX"]][["XY vs XX"]]
to_s1k <- env_s1k$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_s1k)
cat(sprintf("Workflow 03 two-group contrasts: XY vs XX %.1f%% p < 0.05, max |t| %.2f; Testes vs Ovaries max |t| %.2f\n",
            100 * mean(xy_s1k$P.Value < 0.05), max(abs(xy_s1k$t)), max(abs(to_s1k$t))))

tcrit_s1k <- qt(0.975, fit_s1k$df.total[1])
stopifnot(length(unique(round(fit_s1k$df.total, 6))) == 1)

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))

panel_s1k <- function(y, p, ylab, title, lab_neg, lab_pos, s) {
  d <- data.frame(x = res_s1k$t_gonad, y = y, col = ifelse(p >= 0.05, "ns", ifelse(y < 0, "neg", "pos")))
  d <- d[order(d$col != "ns"), ]
  txt <- sprintf("p < 0.05: %.1f%% (%d / %d)\nmax |t| = %.1f (gonad %.1f)", s$pct_p05, s$n_p05, nrow(d),
                 s$max_abs_t, summ_s1k$max_abs_t[1])
  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = c(-tcrit_s1k, tcrit_s1k), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_point(aes(colour = col), size = 0.8, stroke = 0) +
    annotate("text", x = -27, y = 6.2, hjust = 0, vjust = 1, label = txt, family = "Arial",
             size = pt(FCG$annot_small), lineheight = 0.95) +
    annotate("text", x = 27.5, y = c(-5.9, 5.0), hjust = 1, label = c(lab_neg, lab_pos),
             colour = c("#e54141", "#4173d8"), family = "Arial", size = pt(FCG$annot_small)) +
    scale_colour_manual(values = c(ns = "grey65", neg = "#e54141", pos = "#4173d8"), guide = "none") +
    scale_x_continuous(breaks = c(-20, 0, 20), labels = minus) +
    scale_y_continuous(breaks = c(-6, -3, 0, 3, 6), labels = minus) +
    coord_cartesian(xlim = c(-29, 29), ylim = c(-6.4, 6.4), expand = FALSE) +
    labs(title = title, x = "t (gonadal male vs female)", y = ylab) +
    fcgl_theme_supp() +
    theme(
      plot.title = element_text(size = FCG$plot_title, hjust = 0.5, margin = margin(b = 4)),
      axis.text = element_text(size = FCG$axis_text, colour = "black"),
      axis.title = element_text(size = FCG$axis_title),
      axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      plot.margin = margin(4, 8, 4, 4)
    )
}

ps1k <- panel_s1k(res_s1k$t_chrom, res_s1k$p_chrom, "Chromosome t (XY vs XX)", "Chromosome main effect",
                  "XX", "XY", summ_s1k[2, ]) +
  panel_s1k(res_s1k$t_int, res_s1k$p_int, "Interaction t (gonad × chromosome)", "Gonad × chromosome",
            "negative", "positive", summ_s1k[3, ]) +
  plot_layout(ncol = 2)

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS2D_lipid_gonad_x_chromosome_model.pdf"),
  plot = ps1k,
  width = 5.8369,
  height = 2.9185,
  units = "in",
  device = cairo_pdf
)


### Fig. S2 - Assemble full figure (supp_figures/FigureS2.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S2"))
