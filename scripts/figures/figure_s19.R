### Figure S19 panels ###
#
# Zonal assignment robustness, score vs two-marker, marker sex bias.
#
# Sections in this file:
#   S19A
#   S19B
#   S19C
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS19*.pdf, assembled into
# supp_figures/FigureS19.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S19 - Robustness of the zonal assignment (S19A) ###
#
# Per-mouse pericentral (PC) and periportal (PP) proportions under variants of
# the score-based assignment (preprocessing_01_fcg_snrnaseq.R, score section), and the
# gonadal-sex difference in the PC proportion under each variant. PC proportion
# = PC / (PC + PP) of the nuclei assigned under that variant, so the PP
# proportion is its complement (right axis). Variants:
#   1. reported rule: zonation_score > 0 (scorable nuclei);
#   2-3. cut shifted to -0.5 and +0.5 (single global cut);
#   4-5. ambiguous band excluded: PC if score > t, PP if score < -t, nuclei
#        with |score| <= t unassigned (t = 0.5, 1);
#   6. most abundant marker removed: the most widely detected retained marker
#      of each pole (Gsta3, PC; Cps1, PP; Alb was already excluded at >95%
#      detection) dropped and the nuclei re-scored with UCell exactly as in
#      preprocessing_01_fcg_snrnaseq.R (same maxRank, standardised over all nuclei,
#      scorable = >=1 detected marker at each pole, cut at 0);
#   7. >=2 detected markers required at each pole (reported score, cut at 0);
#   8-9. most deeply sequenced nuclei: top quartile of nCount_RNA over all
#      hepatocyte nuclei, and within each mouse (reported score, cut at 0).
# Female = ovaries, male = testes (gonadal sex); Wilcoxon rank-sum test,
# two-sided, 21 vs 22 mice. Writes the source data of Table S22 to
# figure_source_data/. Loads pcppheps_score.rds once (~15 GB in memory) for
# variant 6; the re-scoring of the full marker set reproduces the stored
# PC_UCell/PP_UCell exactly (checked on 3,000 random nuclei).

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
library(dplyr)
library(tidyr)
library(data.table)
library(Seurat)
library(UCell)
library(Matrix)

s8e_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci"
s8e_nuc <- data.table::fread(file.path(s8e_dir, "zonation_score_per_nucleus.csv.gz")) %>%
  as.data.frame() %>%
  dplyr::rename(cell = V1) %>%
  dplyr::filter(group != "XYT-WT")
stopifnot(
  nrow(s8e_nuc) == 280620,
  length(unique(s8e_nuc$sample_name)) == 43,
  all((s8e_nuc$zonation_score > 0) == (s8e_nuc$zonation_type_score == "Pericentral"), na.rm = TRUE)
)

# assignment rates quoted in Results (score vs two-marker Cyp2e1/Cyp2f2 rule)
pct_score <- 100 * mean(!is.na(s8e_nuc$zonation_type_score))
pct_binary <- 100 * mean(!is.na(s8e_nuc$zonation_type_binary) & s8e_nuc$zonation_type_binary != "")
message(sprintf("assigned: score %.1f%%, two-marker %.1f%% of %d nuclei",
                pct_score, pct_binary, nrow(s8e_nuc)))
stopifnot(round(pct_score, 1) == 84.9, round(pct_binary, 1) == 67.3)

## ---- variant 6: re-score without the most abundant marker of each pole ----
det <- read.csv(file.path(s8e_dir, "zonation_score_marker_detection.csv"), stringsAsFactors = FALSE)
pc_markers <- det$gene[det$zone == "Pericentral" & det$kept]
pp_markers <- det$gene[det$zone == "Periportal" & det$kept]
top_pc <- det$gene[det$zone == "Pericentral" & det$kept][which.max(det$detection[det$zone == "Pericentral" & det$kept])]
top_pp <- det$gene[det$zone == "Periportal" & det$kept][which.max(det$detection[det$zone == "Periportal" & det$kept])]
stopifnot(top_pc == "Gsta3", top_pp == "Cps1")
pc_red <- setdiff(pc_markers, top_pc)
pp_red <- setdiff(pp_markers, top_pp)

heps <- readRDS(file.path(s8e_dir, "pcppheps_score.rds"))
counts_mat <- GetAssayData(heps, assay = "RNA", layer = "counts")
rm(heps); invisible(gc())
stopifnot(all(s8e_nuc$cell %in% colnames(counts_mat)))
counts_mat <- counts_mat[, s8e_nuc$cell]

# same as preprocessing_01_fcg_snrnaseq.R: maxRank from the median genes detected
ucell_max_rank <- max(1000, round(stats::median(Matrix::colSums(counts_mat > 0))))
stopifnot(
  identical(as.numeric(Matrix::colSums(counts_mat[pc_markers, ] > 0)), as.numeric(s8e_nuc$n_pc_detected)),
  identical(as.numeric(Matrix::colSums(counts_mat[pp_markers, ] > 0)), as.numeric(s8e_nuc$n_pp_detected))
)
# ncores = 1: at ncores = 4 the BiocParallel reducer intermittently fails with
# "wrong args for environment subassignment" partway through. UCell is
# deterministic, so serial scoring gives identical values, just slower.
uc_red <- ScoreSignatures_UCell(counts_mat, features = list(PC = pc_red, PP = pp_red),
                                maxRank = ucell_max_rank, name = "_UCell", ncores = 1)
n_pc_red <- Matrix::colSums(counts_mat[pc_red, , drop = FALSE] > 0)
n_pp_red <- Matrix::colSums(counts_mat[pp_red, , drop = FALSE] > 0)
rm(counts_mat); invisible(gc())
standardise <- function(x) (x - mean(x)) / stats::sd(x) # over all nuclei, as published
score_red <- standardise(uc_red[s8e_nuc$cell, "PC_UCell"]) - standardise(uc_red[s8e_nuc$cell, "PP_UCell"])
score_red[!(n_pc_red > 0 & n_pp_red > 0)] <- NA_real_

## ---- zone calls under each variant (NA = not assigned) ----------------------
call_cut <- function(score, cut) ifelse(is.na(score), NA, ifelse(score > cut, "PC", "PP"))
call_band <- function(score, t) ifelse(is.na(score) | abs(score) <= t, NA, ifelse(score > t, "PC", "PP"))
sc <- s8e_nuc$zonation_score
deep <- s8e_nuc$nCount_RNA >= stats::quantile(s8e_nuc$nCount_RNA, 0.75)
# per-mouse top quartile, so that differences in sequencing depth between mice
# do not decide which mice contribute
deep_mouse <- stats::ave(s8e_nuc$nCount_RNA, s8e_nuc$sample_name,
                         FUN = function(x) x >= stats::quantile(x, 0.75)) == 1
variants <- list(
  "Reported (score > 0)"                 = call_cut(sc, 0),
  "Cut at −0.5"                          = call_cut(sc, -0.5),
  "Cut at +0.5"                          = call_cut(sc, 0.5),
  "|score| ≤ 0.5 unassigned"             = call_band(sc, 0.5),
  "|score| ≤ 1 unassigned"               = call_band(sc, 1),
  "Top marker removed\n(Gsta3, Cps1)"    = call_cut(score_red, 0),
  "≥2 markers at each pole"              = ifelse(s8e_nuc$n_pc_detected >= 2 & s8e_nuc$n_pp_detected >= 2, call_cut(sc, 0), NA),
  "Top 25% nCount_RNA\n(all nuclei)"     = ifelse(deep, call_cut(sc, 0), NA),
  "Top 25% nCount_RNA\n(within mouse)"   = ifelse(deep_mouse, call_cut(sc, 0), NA)
)
stopifnot(identical(variants[[1]] == "PC", s8e_nuc$zonation_type_score == "Pericentral"))

s8e_mouse <- dplyr::bind_rows(lapply(names(variants), function(v) {
  data.frame(variant = v, sample_name = s8e_nuc$sample_name,
             gonadal_type = s8e_nuc$gonadal_type, call = variants[[v]]) %>%
    dplyr::group_by(variant, sample_name, gonadal_type) %>%
    dplyr::summarise(n_nuclei = dplyr::n(), n_pc = sum(call == "PC", na.rm = TRUE),
                     n_pp = sum(call == "PP", na.rm = TRUE), .groups = "drop")
})) %>%
  dplyr::mutate(
    n_assigned = n_pc + n_pp,
    prop_pc = n_pc / n_assigned,
    prop_pp = n_pp / n_assigned,
    variant = factor(variant, levels = names(variants))
  )
stopifnot(all(s8e_mouse$n_assigned >= 100)) # every mouse keeps nuclei under every variant

s8e_summary <- s8e_mouse %>%
  dplyr::group_by(variant) %>%
  dplyr::summarise(
    pct_nuclei_assigned = 100 * sum(n_assigned) / sum(n_nuclei),
    n_female = sum(gonadal_type == "Ovaries"),
    n_male = sum(gonadal_type == "Testes"),
    median_pc_female = median(prop_pc[gonadal_type == "Ovaries"]),
    median_pc_male = median(prop_pc[gonadal_type == "Testes"]),
    diff_median_pc = median_pc_female - median_pc_male,
    p_wilcox = wilcox.test(prop_pc[gonadal_type == "Ovaries"], prop_pc[gonadal_type == "Testes"])$p.value,
    .groups = "drop"
  )
print(as.data.frame(s8e_summary), digits = 3)
stopifnot(all(s8e_summary$n_female == 21), all(s8e_summary$n_male == 22))

src_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data"
write.csv(dplyr::mutate(s8e_mouse, variant = gsub("\n", " ", variant)),
          file.path(src_dir, "TableS22_zonation_assignment_robustness_per_mouse.csv"), row.names = FALSE)
write.csv(dplyr::mutate(s8e_summary, variant = gsub("\n", " ", variant)),
          file.path(src_dir, "TableS22_zonation_assignment_robustness_summary.csv"), row.names = FALSE)

## ---- plot -----------------------------------------------------------------
# p as plotmath: a x 10^b below 0.001, otherwise three decimals
fmt_p <- function(p) {
  ifelse(p < 0.001,
         sprintf("italic(p)~'='~%s%%*%%10^%d",
                 formatC(p / 10^floor(log10(p)), format = "f", digits = 1), as.integer(floor(log10(p)))),
         sprintf("italic(p)~'='~'%s'", formatC(p, format = "f", digits = 3)))
}
s8e_ann <- s8e_summary %>%
  dplyr::mutate(
    lab_assigned = sprintf("%.1f%%", pct_nuclei_assigned),
    lab_diff = paste0("Δ = ", sub("-", "−", sprintf("%.3f", diff_median_pc))),
    lab_p = fmt_p(p_wilcox)
  )

s8e_mouse$gonad <- factor(s8e_mouse$gonadal_type, levels = c("Ovaries", "Testes"),
                          labels = c("Gonadal female", "Gonadal male"))
sex_cols_s8e <- c("Female (ovaries)" = "#D54D48", "Male (testes)" = "#526FB1")

p_s8e <- ggplot(s8e_mouse, aes(x = variant, y = prop_pc)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  geom_boxplot(aes(fill = gonad), width = 0.65, outlier.shape = NA, linewidth = 0.25,
               position = position_dodge(width = 0.75), alpha = 0.8) +
  geom_point(aes(group = gonad), size = 0.4, shape = 16,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75, seed = 1)) +
  geom_text(data = s8e_ann, aes(x = variant, y = 0.845, label = lab_assigned), inherit.aes = FALSE,
            size = pt(FCG$annot_small), family = "Arial") +
  geom_text(data = s8e_ann, aes(x = variant, y = 0.815, label = lab_diff), inherit.aes = FALSE,
            size = pt(FCG$annot_small), family = "Arial") +
  geom_text(data = s8e_ann, aes(x = variant, y = 0.785, label = lab_p), inherit.aes = FALSE,
            parse = TRUE, size = pt(FCG$annot_small), family = "Arial") +
  scale_fill_manual(values = sex_cols_s8e, name = NULL) +
  scale_y_continuous(
    limits = c(0.25, 0.86), breaks = seq(0.3, 0.8, 0.1),
    name = "Pericentral proportion of assigned nuclei",
    sec.axis = sec_axis(~ 1 - ., name = "Periportal proportion", breaks = seq(0.2, 0.7, 0.1))
  ) +
  # x labels as plotmath so the marker gene names are italic
  scale_x_discrete(labels = do.call(expression, lapply(levels(s8e_mouse$variant), function(v) {
    if (grepl("^Top marker removed", v)) {
      quote(atop("Top marker removed", "(" * italic("Gsta3") * ", " * italic("Cps1") * ")"))
    } else if (grepl("\n", v)) {
      parts <- strsplit(v, "\n")[[1]]
      bquote(atop(.(parts[1]), .(parts[2])))
    } else {
      v
    }
  }))) +
  labs(x = NULL,
       caption = paste0("Above each variant: % of hepatocyte nuclei assigned; Δ = female − male median ",
                        "pericentral proportion; two-sided Wilcoxon p (21 vs 22 mice)")) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(angle = 35, hjust = 1, lineheight = 0.9),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    legend.position = "top",
    plot.caption = element_text(size = FCG$annot_small, hjust = 0),
    plot.caption.position = "plot",
    legend.key.size = unit(0.3, "cm")
  )

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS19A_zonation_assignment_robustness.pdf"),
  p_s8e,
  width = 5.8369, height = 3.1949, units = "in", device = cairo_pdf
)


### Fig. S19 - Score-based vs two-marker zonal assignment per gene (S19B) ###
#
# Per-gene limma t-statistics computed on donor x zone pseudobulks built from
# the two-marker (Cyp2e1/Cyp2f2) assignment (x) and from the score-based
# assignment (y), for the zonation contrast (PP vs PC, positive = periportal)
# and the gonadal-sex contrasts (testes vs ovaries, positive = male-biased) in
# hepatocyte pseudobulk and within each zone. Results of the assignment
# comparison in fcg_sci/zonation_assignment_comparison/ (B1_per_gene_tstats:
# t_original = two-marker, t_alternate = score). Pearson r over the 12,838
# genes tested under both; sign agreement over all genes and over genes with
# FDR < 0.05 under either assignment. Writes the source data of Table S23 to
# figure_source_data/.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(data.table)

s8f_all <- data.table::fread(
  "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/zonation_assignment_comparison/B1_per_gene_tstats.csv.gz"
) %>% as.data.frame()
stopifnot(!anyNA(s8f_all$t_original), !anyNA(s8f_all$t_alternate))

s8f_stats <- s8f_all %>%
  dplyr::group_by(contrast) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    r_t = cor(t_original, t_alternate),
    sign_agreement_all = mean(sign(t_original) == sign(t_alternate)),
    n_sig_either = sum(fdr_original < 0.05 | fdr_alternate < 0.05),
    sign_agreement_sig = mean((sign(t_original) == sign(t_alternate))[fdr_original < 0.05 | fdr_alternate < 0.05]),
    n_sig_two_marker = sum(fdr_original < 0.05),
    n_sig_score = sum(fdr_alternate < 0.05),
    n_sig_both = sum(fdr_original < 0.05 & fdr_alternate < 0.05),
    .groups = "drop"
  )
print(as.data.frame(s8f_stats), digits = 3)

# cross-check against the summary written by the comparison workflow
b1 <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/zonation_assignment_comparison/B1_contrast_comparison.csv")
chk <- dplyr::inner_join(b1, s8f_stats, by = "contrast")
stopifnot(nrow(chk) == 7, all(abs(chk$r_t.x - chk$r_t.y) < 0.001),
          all(abs(chk$sign_agreement - chk$sign_agreement_all) < 0.001))

src_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data"
write.csv(s8f_all, gzfile(file.path(src_dir, "TableS23_score_vs_two_marker_per_gene_t.csv.gz")), row.names = FALSE)
write.csv(s8f_stats, file.path(src_dir, "TableS23_score_vs_two_marker_summary.csv"), row.names = FALSE)

# Two lines each: at four facets across 148 mm a strip is ~34 mm wide, and
# "Sex, hepatocyte pseudobulk" on one line was cut to "ex, hepatocyte pseudobu"
s8f_lev <- c(
  "zonation"                = "Zonation\n(PP vs PC)",
  "Testes_vs_Ovaries"       = "Sex, hepatocyte\npseudobulk",
  "Testes_vs_Ovaries_in_PC" = "Sex, within\npericentral",
  "Testes_vs_Ovaries_in_PP" = "Sex, within\nperiportal"
)
s8f <- s8f_all %>%
  dplyr::filter(contrast %in% names(s8f_lev)) %>%
  dplyr::mutate(contrast = factor(s8f_lev[contrast], levels = s8f_lev))
s8f_ann <- s8f_stats %>%
  dplyr::filter(contrast %in% names(s8f_lev)) %>%
  dplyr::mutate(
    contrast = factor(s8f_lev[contrast], levels = s8f_lev),
    # four short lines, not three long ones: "99.6% (FDR < 0.05, n = 8,462)"
    # ran past the right edge of its facet and was cut mid-number
    label = sprintf("r = %.3f\n%.1f%% sign agreement\n%.1f%% at FDR < 0.05\n(n = %s)",
                    r_t, 100 * sign_agreement_all, 100 * sign_agreement_sig,
                    format(n_sig_either, big.mark = ","))
  )
minus_lab <- function(x) sub("-", "−", x)
# equal x and y range within each facet (so the identity line is the diagonal),
# with headroom at the top for the annotation
s8f_lim <- s8f %>%
  dplyr::group_by(contrast) %>%
  dplyr::summarise(lo = min(t_original, t_alternate), hi = max(t_original, t_alternate), .groups = "drop") %>%
  dplyr::mutate(top = hi + 0.45 * (hi - lo))   # 0.45, not 0.3: the annotation is four lines now
s8f_blank <- rbind(
  data.frame(contrast = s8f_lim$contrast, t_original = s8f_lim$lo, t_alternate = s8f_lim$lo),
  data.frame(contrast = s8f_lim$contrast, t_original = s8f_lim$hi, t_alternate = s8f_lim$top)
)
s8f_ann <- dplyr::left_join(s8f_ann, s8f_lim, by = "contrast")

p_s8f <- ggplot(s8f, aes(x = t_original, y = t_alternate)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey40") +
  geom_point(size = 0.15, alpha = 0.3, shape = 16, colour = "black") +
  geom_blank(data = s8f_blank) +
  geom_text(data = s8f_ann, aes(x = lo, y = top, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = pt(FCG$annot_small), family = "Arial", lineheight = 0.9) +
  facet_wrap(~contrast, nrow = 1, scales = "free") +
  scale_x_continuous(labels = minus_lab) +
  scale_y_continuous(labels = minus_lab) +
  labs(
    x = expression(italic(t) * ", two-marker assignment (" * italic("Cyp2e1") * "/" * italic("Cyp2f2") * ")"),
    y = expression(italic(t) * ", score-based assignment")
  ) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text)
  )

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS19B_score_vs_two_marker_per_gene.pdf"),
  p_s8f,
  # a little taller (was 47 mm) for the two-line strips and four-line annotations
  width = SUPP$full, height = 56, units = "mm", device = cairo_pdf
)


### Fig. S19 - Gonadal sex bias of published zonation markers (S19C) ###
#
# Gonadal-sex t-statistic (testes vs ovaries; negative = female-biased, red;
# positive = male-biased, blue) of the published pericentral and periportal
# markers (james_misc/gene_lists/Zonation_Genes.csv; midlobular markers not
# shown) in three contexts:
#   hepatocyte pseudobulk: FCG hepatocyte pseudobulk, Testes vs Ovaries
#     (Table S3, column "Testes vs Ovaries_tval_Hepatocytes"; FDR from
#     02_.../pseudobulk/ttop_full_long.csv);
#   within pericentral / within periportal: score-based donor x zone
#     pseudobulks (Table S10, contrasts centraltestes_vs_centralova and
#     portaltestes_vs_portalova, with their FDR).
# All markers of the list are shown, including those dropped from the score
# for detection outside 5-95%. Numbers are t; * FDR < 0.05. Colour scale
# capped at |t| = 8.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(tidyr)
library(data.table)

res_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current"
s8g_markers <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/gene_lists/Zonation_Genes.csv",
                        stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
names(s8g_markers)[1:2] <- c("gene", "zone")
s8g_markers <- dplyr::filter(s8g_markers, zone %in% c("Pericentral", "Periportal"))
stopifnot(nrow(s8g_markers) == 35, !anyDuplicated(s8g_markers$gene))

pb_t <- data.table::fread(file.path(res_dir, "02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv"),
                          select = c("ID", "Testes vs Ovaries_tval_Hepatocytes")) %>%
  as.data.frame() %>%
  dplyr::transmute(gene = ID, context = "Hepatocyte\npseudobulk", t = `Testes vs Ovaries_tval_Hepatocytes`)
pb_fdr <- data.table::fread(file.path(res_dir, "02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv")) %>%
  as.data.frame() %>%
  dplyr::filter(contrast == "Testes vs Ovaries", cell_type == "Hepatocytes") %>%
  dplyr::transmute(gene, fdr = adj.P.Val)
pb <- dplyr::left_join(pb_t, pb_fdr, by = "gene")

zone_ctx <- c("centraltestes_vs_centralova" = "Within\npericentral",
              "portaltestes_vs_portalova" = "Within\nperiportal")
zn <- data.table::fread(file.path(res_dir, "04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_differential_results.csv")) %>%
  as.data.frame() %>%
  dplyr::filter(contrast %in% names(zone_ctx)) %>%
  dplyr::transmute(gene, context = zone_ctx[contrast], t, fdr = adj.P.Val)

s8g <- dplyr::bind_rows(pb, zn) %>%
  dplyr::inner_join(s8g_markers[, c("gene", "zone")], by = "gene")
stopifnot(nrow(s8g) == 3 * 35, !anyNA(s8g$t))
# the FDR table should hold the same t as Table S3 for the pseudobulk (sign check)
s8g_check <- dplyr::filter(s8g, gene %in% c("Cyp2f2", "Cyp2e1"))
print(s8g_check)

# genes ordered within zone by pseudobulk t
ord <- s8g %>%
  dplyr::filter(context == "Hepatocyte\npseudobulk") %>%
  dplyr::arrange(zone, t) %>%
  dplyr::pull(gene)
s8g <- s8g %>%
  dplyr::mutate(
    gene = factor(gene, levels = rev(ord)),
    context = factor(context, levels = c("Hepatocyte\npseudobulk", "Within\npericentral", "Within\nperiportal")),
    zone = factor(zone, levels = c("Pericentral", "Periportal"), labels = c("Pericentral markers", "Periportal markers")),
    label = paste0(sub("-", "−", sprintf("%.1f", t)), ifelse(!is.na(fdr) & fdr < 0.05, "*", "")),
    txt_col = ifelse(abs(t) > 5, "white", "black")
  )
write.csv(dplyr::mutate(s8g, context = gsub("\n", " ", context)),
          file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data", "FigS19C_zonation_marker_sex_t.csv"),
          row.names = FALSE)

p_s8g <- ggplot(s8g, aes(x = context, y = gene, fill = t)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = label, colour = txt_col), size = pt(FCG$annot_small), family = "Arial") +
  # Side by side, not stacked. Stacked, all 35 genes shared one 85 mm column at
  # ~2.4 mm per row, so the italic gene names and the tile values collided with
  # the rows above and below. Split across two facets the tallest column is
  # 19 rows (16 pericentral, 19 periportal), which fits at ~3.3 mm per row.
  facet_wrap(~ zone, scales = "free_y", nrow = 1) +
  scale_fill_gradient2(low = "#D54D48", mid = "white", high = "#526FB1", midpoint = 0,
                       limits = c(-8, 8), oob = scales::squish, breaks = c(-8, -4, 0, 4, 8),
                       labels = c("−8", "−4", "0", "4", "8"),
                       name = "Sex t\n(gonadal male vs female)") +
  scale_colour_identity() +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  fcgl_theme_supp(grid = TRUE) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.y = element_text(face = "italic"),
    panel.grid = element_blank(),
    strip.text = element_text(size = FCG$strip_text),
    panel.spacing.x = unit(4, "mm"),
    legend.title = element_text(size = FCG$legend_title),
    legend.text = element_text(size = FCG$legend_text),
    # Legend below, as for the matching heatmap in figure_s9.R: at 43 mm the
    # three two-line column headers overprinted into "HeWpiathtoinc ytoe".
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.width = unit(0.55, "cm"),
    legend.key.height = unit(0.22, "cm"),
    legend.margin = margin(0, 0, 0, 0)
  ) +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5))

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS19C_zonation_marker_sex_bias.pdf"),
  p_s8g,
  # full width now that the two marker sets sit side by side (was 69.5 x 85 mm).
  # 82, not 88: S18 carries S9E + S9F + S9G and the page caps at 246 mm.
  width = SUPP$full, height = 82, units = "mm", device = cairo_pdf
)


### Fig. S19 - Assemble full figure (supp_figures/FigureS19.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S19"))
