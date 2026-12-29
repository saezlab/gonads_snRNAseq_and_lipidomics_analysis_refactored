#!/usr/bin/env Rscript
# Workflow 53 - the lipid-enzyme sex bias in a SECOND, independent liver proteome.
#
# Workflow 52 showed, on one shared detection universe, that gonadal sex bias on the
# lipid-metabolic enzyme panel enriches among sex-biased PROTEINS (conditional odds ratio
# 3.25) and not among sex-biased TRANSCRIPTS (1.22), and that the contrast survives matching
# on protein abundance. All of it rests on ONE proteome: the twelve-channel fractionated TMT
# run P3225. This workflow adds the second liver proteome the repository holds - P4562, the
# Astral DIA-NN run of the CSB327 Cyp2c38 hetKO cohort - using its WILD-TYPE CONTROL ARM
# ALONE (8 female WT, 7 male WT), which is an intact male-versus-female liver contrast of
# exactly the kind P3225 is, on different animals, a different instrument and a different
# quantification method.
#
# Two questions, two main-figure panels (Figure 3G and Figure 3H):
#   1. ENRICHMENT. Does the panel's sex bias enrich among sex-biased proteins in P4562 too,
#      on a universe shared by all three layers, while the RNA arm still does not?
#   2. AGREEMENT. Do the two proteomes agree gene by gene on which panel enzymes are
#      sex-biased, and in which direction?
#
# NOTHING PUBLISHED IS RE-DERIVED. Every RNA and P3225 number is read from the committed
# tables Workflow 52 reads, and the Workflow 52 control (the published RNA odds ratio must
# reproduce from its own background) is re-run first and stops this script if it fails.
#
# THE ASYMMETRIES, recorded in confounds.csv rather than hidden:
#   - neither protein arm separates gonadal from chromosomal sex; both are intact male
#     against intact female, so a protein-side enrichment is SEX bias. The gonadal
#     attribution comes from the RNA arm, which is the Four Core Genotypes cross.
#   - both proteomes are WHOLE LIVER; the RNA arm is hepatocyte pseudobulk.
#   - P4562 is the smaller, label-free DIA arm, and its mice are the wild-type controls of a
#     knockout cohort rather than a dedicated sex experiment. It is a replication attempt and
#     is reported whichever way it comes out.
#
# THE JOIN. data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv is the only safe join:
# `Male_KO_REP4` in the matrix and `Male_KO_rep4` in the facility metadata are DIFFERENT MICE
# (see that folder's README). The facility filter and quantile normalisation are reused
# unchanged from scripts/core/cyp2c38_protein_pairing.R, which reproduces the delivered values.
#
# Usage
#   Rscript scripts/workflows/53_enzyme_protein_second_proteome.R \
#     [--output=results/revision_controls/enzyme_protein_second_proteome] \
#     [--source-data=results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data]
#
# Plan: docs/workflow_plans/53_enzyme_protein_second_proteome.md

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(stringsAsFactors = FALSE)

# ---------------------------------------------------------------- arguments --
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !all(grepl("^--(output|source-data)=.+$", args)))
  stop("Usage: [--output=PATH] [--source-data=PATH]", call. = FALSE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[[1L]]) else default
}
OUT_DEFAULT <- "results/revision_controls/enzyme_protein_second_proteome"
OUT <- opt("output", OUT_DEFAULT)
beside <- function(default, name) if (sub("/+$", "", OUT) == OUT_DEFAULT) default else file.path(OUT, name)
SRC <- opt("source-data", beside(
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data", "source_data"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SRC, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message("[53] ", ...)
w <- function(d, name) {
  utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
  msg("wrote ", file.path(OUT, name), " (", nrow(d), " rows)")
}

FDR <- 0.05  # one cut on every arm, as Workflows 26 and 52 use

suppressPackageStartupMessages(library(limma))

# ------------------------------------------------------------------- inputs --
P_BG <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/",
               "source_data/enzyme_sex_bias_by_group_background.csv")
P_GRP <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/",
                "source_data/enzyme_sex_bias_by_group.csv")
P_PR <- paste0("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/",
               "proteomics_differential_results.csv")
for (p in c(P_BG, P_GRP, P_PR)) if (!file.exists(p)) stop("Missing committed input: ", p, call. = FALSE)

bg <- utils::read.csv(P_BG)
grp <- utils::read.csv(P_GRP)
pr <- utils::read.csv(P_PR)
stopifnot("the committed RNA background is no longer the 13,827-gene table with 89 panel enzymes" =
            nrow(bg) == 13827L && sum(bg$in_panel) == 89L, nrow(grp) == 89L)
panel <- bg$gene[bg$in_panel]
pr$in_panel <- pr$ID %in% panel
pr$hit <- pr$adj.P.Val < FDR
bg$hit <- bg$bh_hit

# ------------------------------------------ the P4562 wild-type-only contrast --
# The facility filter and normalisation, unchanged, over all 32 columns: that is the
# delivered normalisation, so the WT arm is a SUBSET of the facility matrix rather than a
# re-processing of it.
source("scripts/core/cyp2c38_models.R")
source("scripts/core/cyp2c38_protein_pairing.R")
p4 <- wp1_pairing_protein()
key <- p4$key
wt <- key[key$genotype == "WT", , drop = FALSE]
stopifnot("the P4562 wild-type arm is no longer 8 female and 7 male control mice" =
            nrow(wt) == 15L && sum(wt$sex == "F") == 8L && sum(wt$sex == "M") == 7L,
          "a wild-type column of the P4562 key is missing from the normalised matrix" =
            all(wt$facility_matrix_column %in% colnames(p4$y)))
y <- p4$y[, wt$facility_matrix_column, drop = FALSE]
sex <- factor(wt$sex, levels = c("F", "M"))

# The facility's 75% rule again, now inside the WT arm: a protein is fitted if it is
# quantified in at least 75% of the females or at least 75% of the males. Without it, a
# protein seen in two mice would carry a moderated t.
ok_f <- rowMeans(!is.na(y[, sex == "F", drop = FALSE])) >= 0.75
ok_m <- rowMeans(!is.na(y[, sex == "M", drop = FALSE])) >= 0.75
keep <- ok_f | ok_m
msg(sprintf("P4562 WT arm: %d of %d facility-retained proteins pass the within-arm 75%% rule",
            sum(keep), nrow(y)))

design <- stats::model.matrix(~ sex)
colnames(design) <- c("Intercept", "sexM")   # sexM = male - female, as P3225's logFC is
fit <- limma::eBayes(limma::lmFit(y[keep, , drop = FALSE], design))
p4t <- limma::topTable(fit, coef = "sexM", number = Inf, sort.by = "none")
p4t$ID <- rownames(p4t)
p4t <- p4t[!is.na(p4t$t), c("ID", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
p4t$in_panel <- p4t$ID %in% panel
p4t$hit <- p4t$adj.P.Val < FDR
rownames(p4t) <- NULL
# A sanity check that the sign is male-relative and the fit is not noise: the canonical
# male-biased liver enzymes must come out positive and the canonical female-biased negative.
# Cyp4a12a is deliberately NOT one of them: it is one of the sixteen proteins limma leaves a
# partial NA coefficient for, because it is quantified in the males only, which is itself the
# strongest form of male bias there is and the reason it carries no t.
sign_of <- function(g) { i <- match(g, p4t$ID); if (is.na(i)) NA_real_ else sign(p4t$t[i]) }
stopifnot("the P4562 WT contrast is not signed male minus female" =
            isTRUE(sign_of("Hsd3b5") > 0) && isTRUE(sign_of("Cyp7b1") > 0) &&
            isTRUE(sign_of("Cyp2b9") < 0) && isTRUE(sign_of("Fmo3") < 0))
w(p4t, "p4562_wt_differential.csv")
msg(sprintf("P4562 WT: %d proteins fitted, %d called at BH < %.2f (%.1f%%), %d of 89 panel enzymes",
            nrow(p4t), sum(p4t$hit), FDR, 100 * mean(p4t$hit), sum(p4t$in_panel)))

# ------------------------------------------------------- the 2x2 machinery --
# Identical to Workflow 52's, so the two scripts' rows are directly comparable.
STATS <- list()
tab2 <- function(in_panel, hit)
  table(factor(in_panel, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE)))
record <- function(id, arm, universe, in_panel, hit, note = "") {
  t <- tab2(in_panel, hit)
  f <- stats::fisher.test(t)
  a <- t[1, 1]; b <- t[1, 2]; cc <- t[2, 1]; d <- t[2, 2]
  STATS[[length(STATS) + 1L]] <<- data.frame(
    id = id, arm = arm, universe = universe, n_universe = sum(t),
    panel_hit = a, panel_total = a + b, panel_pct = 100 * a / (a + b),
    other_hit = cc, other_total = cc + d, other_pct = 100 * cc / (cc + d),
    or_conditional = unname(f$estimate), or_sample = (a * d) / (b * cc),
    ci_low = f$conf.int[[1L]], ci_high = f$conf.int[[2L]], p = f$p.value,
    note = note)
  msg(sprintf("%-32s %-14s OR %.3f  p %.3g  (%d/%d vs %d/%d)", id, arm,
              unname(f$estimate), f$p.value, a, a + b, cc, cc + d))
  invisible(t)
}

# ------------------------------------------- 1. the Workflow 52 control, again --
t_ctrl <- record("rna_full_background", "RNA", "RNA filterByExpr (13,827)",
                 bg$in_panel, bg$hit, "control: must reproduce the committed RNA odds ratio")
ctrl_or <- (t_ctrl[1, 1] * t_ctrl[2, 2]) / (t_ctrl[1, 2] * t_ctrl[2, 1])
if (abs(ctrl_or - 1.0122) > 5e-3)
  stop("Control failed: the RNA odds ratio on its own background is ", signif(ctrl_or, 4),
       ", not the committed 1.012.", call. = FALSE)
msg("control passed: the committed RNA odds ratio reproduces from the background table")

# -------------------------------------- 2. each arm on its own detection universe --
record("protein_tmt_full", "protein (TMT)", sprintf("TMT detected (%s)", format(nrow(pr), big.mark = ",")),
       pr$in_panel, pr$hit, "P3225 on its own universe, as Workflow 52 reports it")
record("protein_astral_full", "protein (Astral)",
       sprintf("Astral WT detected (%s)", format(nrow(p4t), big.mark = ",")),
       p4t$in_panel, p4t$hit, "P4562 wild-type arm on its own universe")

# --------------------------------- 3. the three-layer shared universe: THE TEST --
shared <- Reduce(intersect, list(bg$gene, pr$ID, p4t$ID))
bg_s <- bg[bg$gene %in% shared, ]
pr_s <- pr[pr$ID %in% shared, ]
p4_s <- p4t[p4t$ID %in% shared, ]
stopifnot("the three arms no longer carry an identical panel on the shared universe" =
            sum(bg_s$in_panel) == sum(pr_s$in_panel) && sum(pr_s$in_panel) == sum(p4_s$in_panel))
u <- sprintf("detected in all three (%s)", format(length(shared), big.mark = ","))
msg(sprintf("three-layer shared universe: %d genes, %d panel enzymes", length(shared), sum(bg_s$in_panel)))
record("rna_shared", "RNA", u, bg_s$in_panel, bg_s$hit,
       "RNA enrichment on the three-layer universe")
record("protein_tmt_shared", "protein (TMT)", u, pr_s$in_panel, pr_s$hit,
       "P3225 on the three-layer universe")
record("protein_astral_shared", "protein (Astral)", u, p4_s$in_panel, p4_s$hit,
       "THE REPLICATION: P4562 wild-type arm on the three-layer universe")

# --------------------------- 4. the formal protein-versus-RNA test, per protein arm --
arm_frame <- function(gene, in_panel, hit, arm) data.frame(gene, in_panel, hit, arm)
rna_f <- arm_frame(bg_s$gene, bg_s$in_panel, bg_s$hit, "RNA")
interaction_vs_rna <- function(d, label, arm_label) {
  stk <- rbind(rna_f, d)
  stk$arm <- factor(stk$arm, c("RNA", unique(d$arm)))
  co <- summary(stats::glm(hit ~ in_panel * arm, binomial, stk))$coefficients
  ir <- grep("^in_panelTRUE:arm", rownames(co))
  stopifnot(length(ir) == 1L)
  STATS[[length(STATS) + 1L]] <<- data.frame(
    id = label, arm = arm_label, universe = u, n_universe = nrow(stk),
    panel_hit = NA_integer_, panel_total = NA_integer_, panel_pct = NA_real_,
    other_hit = NA_integer_, other_total = NA_integer_, other_pct = NA_real_,
    or_conditional = exp(co[ir, 1]), or_sample = exp(co[ir, 1]),
    ci_low = exp(co[ir, 1] - 1.96 * co[ir, 2]), ci_high = exp(co[ir, 1] + 1.96 * co[ir, 2]),
    p = co[ir, 4],
    note = "logistic hit ~ in_panel * arm on the stacked three-layer universe; ratio of the two odds ratios")
  msg(sprintf("%-32s %-14s OR-ratio %.3f  p %.3g", label, arm_label, exp(co[ir, 1]), co[ir, 4]))
}
interaction_vs_rna(arm_frame(pr_s$ID, pr_s$in_panel, pr_s$hit, "protein_tmt"),
                   "interaction_tmt_vs_rna", "both")
interaction_vs_rna(arm_frame(p4_s$ID, p4_s$in_panel, p4_s$hit, "protein_astral"),
                   "interaction_astral_vs_rna", "both")

# ------------------------------------------- 5. the abundance confound, all three arms --
# Deciles of the P3225 vsn AveExpr, applied to every arm, so one shared covariate adjusts all
# three. This is Workflow 52's control extended to the second proteome.
abund <- data.frame(gene = pr$ID, AveExpr = pr$AveExpr)
cuts <- stats::quantile(abund$AveExpr, 0:10 / 10)
mh <- function(gene, in_panel, hit, label, arm) {
  dec <- cut(abund$AveExpr[match(gene, abund$gene)], cuts, include.lowest = TRUE)
  arr <- table(factor(in_panel, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE)), dec)
  m <- stats::mantelhaen.test(arr)
  STATS[[length(STATS) + 1L]] <<- data.frame(
    id = label, arm = arm, universe = u, n_universe = length(gene),
    panel_hit = sum(in_panel & hit), panel_total = sum(in_panel),
    panel_pct = 100 * sum(in_panel & hit) / sum(in_panel),
    other_hit = sum(!in_panel & hit), other_total = sum(!in_panel),
    other_pct = 100 * sum(!in_panel & hit) / sum(!in_panel),
    or_conditional = unname(m$estimate), or_sample = unname(m$estimate),
    ci_low = m$conf.int[[1L]], ci_high = m$conf.int[[2L]], p = m$p.value,
    note = "Mantel-Haenszel common odds ratio across ten P3225 protein-abundance deciles")
  msg(sprintf("%-32s %-14s MH-OR %.3f  p %.3g", label, arm, unname(m$estimate), m$p.value))
}
mh(bg_s$gene, bg_s$in_panel, bg_s$hit, "rna_abundance_matched", "RNA")
mh(pr_s$ID, pr_s$in_panel, pr_s$hit, "protein_tmt_abundance_matched", "protein (TMT)")
mh(p4_s$ID, p4_s$in_panel, p4_s$hit, "protein_astral_abundance_matched", "protein (Astral)")

# ------------------------------------------ 6. per-enzyme agreement of the two proteomes --
# One row per panel enzyme quantified in BOTH proteomes. Both t statistics are male-relative,
# so a shared sign is the same direction of male bias.
both <- intersect(pr$ID[pr$in_panel], p4t$ID[p4t$in_panel])
gene_tab <- data.frame(gene = both)
gene_tab$group <- grp$group[match(gene_tab$gene, grp$gene)]
i_tmt <- match(gene_tab$gene, pr$ID); i_ast <- match(gene_tab$gene, p4t$ID)
gene_tab$tmt_t <- pr$t[i_tmt];          gene_tab$astral_t <- p4t$t[i_ast]
gene_tab$tmt_logFC <- pr$logFC[i_tmt];  gene_tab$astral_logFC <- p4t$logFC[i_ast]
gene_tab$tmt_FDR <- pr$adj.P.Val[i_tmt]; gene_tab$astral_FDR <- p4t$adj.P.Val[i_ast]
gene_tab$tmt_hit <- gene_tab$tmt_FDR < FDR
gene_tab$astral_hit <- gene_tab$astral_FDR < FDR
gene_tab$rna_t <- bg$sex_t[match(gene_tab$gene, bg$gene)]
gene_tab$same_direction <- sign(gene_tab$tmt_t) == sign(gene_tab$astral_t)
gene_tab$called_by <- with(gene_tab, ifelse(tmt_hit & astral_hit, "both",
  ifelse(tmt_hit, "TMT only", ifelse(astral_hit, "Astral only", "neither"))))
gene_tab <- gene_tab[order(pmin(gene_tab$tmt_FDR, gene_tab$astral_FDR)), ]
rownames(gene_tab) <- NULL
stopifnot("fewer than twenty panel enzymes are quantified in both proteomes" = nrow(gene_tab) >= 20L)
w(gene_tab, "panel_enzymes_two_proteomes.csv")

agree <- function(d, label, note) {
  pe <- stats::cor.test(d$tmt_t, d$astral_t, method = "pearson")
  sp <- suppressWarnings(stats::cor.test(d$tmt_t, d$astral_t, method = "spearman"))
  bt <- stats::binom.test(sum(d$same_direction), nrow(d), 0.5)
  STATS[[length(STATS) + 1L]] <<- data.frame(
    id = label, arm = "protein vs protein", universe = sprintf("%d panel enzymes", nrow(d)),
    n_universe = nrow(d),
    panel_hit = sum(d$same_direction), panel_total = nrow(d),
    panel_pct = 100 * mean(d$same_direction),
    other_hit = NA_integer_, other_total = NA_integer_, other_pct = unname(sp$estimate),
    or_conditional = unname(pe$estimate), or_sample = unname(pe$estimate),
    ci_low = pe$conf.int[[1L]], ci_high = pe$conf.int[[2L]], p = pe$p.value,
    note = sprintf("%s; or_conditional is PEARSON r of the two t statistics, other_pct is Spearman rho, panel_hit/panel_total the sign agreement (binomial p %.3g)",
                   note, bt$p.value))
  msg(sprintf("%-32s %-14s r %+.3f  p %.3g  sign agreement %d/%d", label, "prot vs prot",
              unname(pe$estimate), pe$p.value, sum(d$same_direction), nrow(d)))
  invisible(pe)
}
r_all <- agree(gene_tab, "panel_enzyme_agreement_all", "every panel enzyme quantified in both proteomes")
called <- gene_tab[gene_tab$tmt_hit | gene_tab$astral_hit, ]
if (nrow(called) >= 3L)
  agree(called, "panel_enzyme_agreement_called", "the enzymes either proteome calls at BH < 0.05")

st <- do.call(rbind, STATS)
w(st, "all_statistics.csv")

# ----------------------------------------------------------------- 7. confounds --
confounds <- data.frame(
  id = c("contrast", "compartment", "n_samples", "platform", "cohort",
         "global_call_rate", "detection_universe", "panel_coverage"),
  rna = c("FCG gonadal sex, Ovaries vs Testes (gonad decoupled from sex chromosomes)",
          "hepatocyte pseudobulk (snRNA-seq, Hepatocytes only)",
          "43 hepatocyte pseudobulk profiles",
          "10x snRNA-seq, limma-voom",
          "Four Core Genotypes cross",
          sprintf("%d of %d genes called (%.1f%%)", sum(bg$hit), nrow(bg), 100 * mean(bg$hit)),
          sprintf("%d genes passing filterByExpr", nrow(bg)),
          sprintf("%d of 89 expressed panel enzymes", sum(bg$in_panel))),
  protein_tmt = c("intact WT male vs intact WT female (gonadal and chromosomal sex confounded)",
                  "whole liver (bulk tissue)",
                  "12 TMT channels, 6 male and 6 female",
                  "fractionated TMT (P3225), limma on vsn intensities",
                  "intact wild-type males and females",
                  sprintf("%d of %d proteins called (%.1f%%)", sum(pr$hit), nrow(pr), 100 * mean(pr$hit)),
                  sprintf("%d proteins detected", nrow(pr)),
                  sprintf("%d of 89 expressed panel enzymes", sum(pr$in_panel))),
  protein_astral = c("intact WT male vs intact WT female (gonadal and chromosomal sex confounded)",
                     "whole liver (bulk tissue)",
                     "15 mice, 8 female WT and 7 male WT",
                     "Astral DIA-NN gene-level maxLFQ (P4562), quantile-normalised, limma",
                     "wild-type CONTROL arm of the CSB327 Cyp2c38 hetKO cohort",
                     sprintf("%d of %d proteins called (%.1f%%)", sum(p4t$hit), nrow(p4t), 100 * mean(p4t$hit)),
                     sprintf("%d proteins fitted", nrow(p4t)),
                     sprintf("%d of 89 expressed panel enzymes", sum(p4t$in_panel))),
  bearing = c(
    "NOT symmetric. NEITHER protein arm separates gonadal from chromosomal sex. A protein-side enrichment is sex bias; the gonadal attribution rests on the RNA arm. State it that way.",
    "NOT symmetric. Two whole-liver proteomes against a hepatocyte transcriptome: non-parenchymal cells contribute to the protein arms only.",
    "Favours RNA, not protein: the RNA arm has roughly three times the samples of either proteome.",
    "The two proteomes share no instrument, no labelling chemistry and no quantification method, which is what makes the second arm a replication rather than a re-analysis.",
    "The Astral mice are the controls of a knockout experiment, not a dedicated sex comparison. They are intact wild-type animals, so the contrast is valid; the cohort was simply not designed for it.",
    "Favours RNA over the TMT arm, which calls a smaller share of its universe. Read the Astral arm's own rate here before reading its odds ratio.",
    "Handled: every headline comparison is recomputed on the three-layer intersection.",
    "Handled: the shared universe carries the identical panel on all three arms."))
w(confounds, "confounds.csv")

# ------------------------------------------------------------- 8. panel sources --
# Figure 3G: nine odds ratios with their intervals - three arms x three universes.
g_src <- st[st$id %in% c("rna_full_background", "protein_tmt_full", "protein_astral_full",
                         "rna_shared", "protein_tmt_shared", "protein_astral_shared",
                         "rna_abundance_matched", "protein_tmt_abundance_matched",
                         "protein_astral_abundance_matched"), ]
g_src$layer <- c(rna_full_background = "RNA", protein_tmt_full = "Protein (TMT)",
                 protein_astral_full = "Protein (Astral)", rna_shared = "RNA",
                 protein_tmt_shared = "Protein (TMT)", protein_astral_shared = "Protein (Astral)",
                 rna_abundance_matched = "RNA", protein_tmt_abundance_matched = "Protein (TMT)",
                 protein_astral_abundance_matched = "Protein (Astral)")[g_src$id]
g_src$universe_label <- c(rna_full_background = "Own universe", protein_tmt_full = "Own universe",
                          protein_astral_full = "Own universe", rna_shared = "Shared universe",
                          protein_tmt_shared = "Shared universe", protein_astral_shared = "Shared universe",
                          rna_abundance_matched = "Abundance-matched",
                          protein_tmt_abundance_matched = "Abundance-matched",
                          protein_astral_abundance_matched = "Abundance-matched")[g_src$id]
rownames(g_src) <- NULL
utils::write.csv(g_src, file.path(SRC, "Figure3G_enzyme_enrichment_three_layers_source.csv"),
                 row.names = FALSE)
msg("wrote ", file.path(SRC, "Figure3G_enzyme_enrichment_three_layers_source.csv"))

utils::write.csv(gene_tab, file.path(SRC, "Figure3H_panel_enzyme_two_proteomes_source.csv"),
                 row.names = FALSE)
msg("wrote ", file.path(SRC, "Figure3H_panel_enzyme_two_proteomes_source.csv"))

# -------------------------------------------------------------- 9. the verdict --
ast <- st[st$id == "protein_astral_shared", ]
rna_sh <- st[st$id == "rna_shared", ]
tmt_sh <- st[st$id == "protein_tmt_shared", ]
replicated <- ast$or_conditional > 1 && ast$p < 0.05
agreed <- r_all$estimate > 0 && r_all$p.value < 0.05
decision <- data.frame(
  rule = c("P4562 replicates if its panel odds ratio on the three-layer universe exceeds 1 with Fisher p < 0.05",
           "the two proteomes agree per enzyme if their t statistics correlate positively with p < 0.05"),
  estimate = c(ast$or_conditional, unname(r_all$estimate)),
  ci_low = c(ast$ci_low, r_all$conf.int[[1L]]),
  ci_high = c(ast$ci_high, r_all$conf.int[[2L]]),
  p = c(ast$p, r_all$p.value),
  met = c(replicated, agreed),
  verdict = c(if (replicated)
    sprintf("REPLICATED: the enzyme panel's sex bias enriches among sex-biased proteins in P4562 as well (OR %.2f, p %.3g), where RNA on the same universe gives %.2f.",
            ast$or_conditional, ast$p, rna_sh$or_conditional) else
    sprintf("NOT REPLICATED at the stated rule: P4562 gives OR %.2f (p %.3g) on the three-layer universe, against the TMT arm's %.2f. Reported as it stands.",
            ast$or_conditional, ast$p, tmt_sh$or_conditional),
    if (agreed)
      sprintf("AGREED: the two proteomes' panel-enzyme t statistics correlate at r = %+.2f (p %.3g) over %d enzymes, with %d of %d sharing sign.",
              r_all$estimate, r_all$p.value, nrow(gene_tab), sum(gene_tab$same_direction), nrow(gene_tab)) else
      sprintf("NOT AGREED at the stated rule: r = %+.2f (p %.3g) over %d enzymes. Reported as it stands.",
              r_all$estimate, r_all$p.value, nrow(gene_tab))))
w(decision, "decision_rule.csv")
for (v in decision$verdict) msg(v)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
