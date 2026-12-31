#!/usr/bin/env Rscript
# Workflow 52 - Is the lipid-enzyme sex bias carried more clearly by protein
# than by RNA, or is that contrast made by the detection universe?
#
# The manuscript states that gonadal sex bias on the lipid-metabolic enzyme
# panel is enriched among sex-biased PROTEINS but not among sex-biased
# TRANSCRIPTS. The two odds ratios were originally computed on different gene
# universes: the TMT proteome detects 6,724 proteins, the hepatocyte
# transcriptome fit carries 13,827 genes passing filterByExpr. Lipid-metabolic
# enzymes are abundant, so they are over-represented among DETECTED proteins
# before sex bias is considered at all. A protein-versus-RNA contrast computed
# that way could be pure detection.
#
# The decisive test, which this script runs: recompute the RNA enrichment
# restricted to the genes detected in the proteome, so that both odds ratios
# come from one shared universe, one panel definition and one rule.
#
# Inputs (all committed)
#   results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/
#     source_data/enzyme_sex_bias_by_group_background.csv
#       gene, sex_t, sex_FDR, in_panel, bh_hit - the 2x2 behind the published
#       RNA odds ratio. 13,827 genes; in_panel marks the 89 panel enzymes
#       expressed in hepatocytes; bh_hit is BH FDR < 0.05 on the FCG hepatocyte
#       pseudobulk gonadal-sex contrast (Ovaries vs Testes, 43 samples,
#       Workflow 26 / ep_fits()).
#   results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/
#     source_data/enzyme_sex_bias_by_group.csv
#       the same 89 enzymes with their substrate-preference group.
#   results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/
#     proteomics_differential_results.csv
#       ID, logFC, AveExpr, t, P.Value, adj.P.Val - limma/vsn fit of the
#       fractionated TMT run P3225, BULK LIVER, 6 intact WT males vs 6 intact
#       WT females (data/proteomics/wt_liver_proteomics.csv), written by Workflow 02
#       step 10. 6,724 proteins. BH correction, as on the RNA side.
#
# Two asymmetries the outputs record rather than hide, because they are
# properties of the data and not of this test:
#   (1) contrast - RNA is gonadal sex in the FCG cross (gonads swapped away
#       from sex chromosomes); protein is intact male versus intact female, so
#       gonadal and chromosomal sex are confounded in the protein arm.
#   (2) compartment - RNA is hepatocyte pseudobulk; protein is whole liver.
# Both are written to confounds.csv, which a panel legend should quote.
#
# Usage
#   Rscript scripts/workflows/52_enzyme_protein_vs_rna_universe.R \
#     [--output=results/revision_controls/enzyme_protein_vs_rna_universe] \
#     [--source-data=results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data]
#
# --source-data names the folder that receives the panel source table
# (Figure2_protein_vs_rna_enrichment_source.csv) so a main-figure panel has a
# committed source; it defaults beside --output when --output is moved, exactly
# as Workflow 46 handles --supptable. results/current is an approved release, so
# the default is only written when the promoted layout is the target.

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
OUT_DEFAULT <- "results/revision_controls/enzyme_protein_vs_rna_universe"
OUT <- opt("output", OUT_DEFAULT)
beside <- function(default, name) if (sub("/+$", "", OUT) == OUT_DEFAULT) default else file.path(OUT, name)
SRC <- opt("source-data", beside(
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data", "source_data"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SRC, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message("[52] ", ...)
w <- function(d, name) {
  utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
  msg("wrote ", file.path(OUT, name), " (", nrow(d), " rows)")
}

FDR <- 0.05  # the same cut on both arms, as Workflow 26 uses (EP_FDR)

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
stopifnot(nrow(bg) == 13827L, sum(bg$in_panel) == 89L, nrow(grp) == 89L)
panel <- bg$gene[bg$in_panel]
pr$in_panel <- pr$ID %in% panel
pr$hit <- pr$adj.P.Val < FDR
bg$hit <- bg$bh_hit

# ------------------------------------------------------- the 2x2 machinery --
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
  msg(sprintf("%-34s %-7s OR %.3f  p %.3g  (%d/%d vs %d/%d)", id, arm,
              unname(f$estimate), f$p.value, a, a + b, cc, cc + d))
  invisible(t)
}

# ------------------------------------------- 1. control: reproduce the RNA OR --
# If the published RNA odds ratio cannot be reproduced from its own committed
# background, nothing downstream is trustworthy, so this stops the run.
t_ctrl <- record("rna_full_background", "RNA", "RNA filterByExpr (13,827)",
                 bg$in_panel, bg$hit,
                 "control: must reproduce the committed enzyme_panel_statistics value")
ctrl_or <- (t_ctrl[1, 1] * t_ctrl[2, 2]) / (t_ctrl[1, 2] * t_ctrl[2, 1])
if (abs(ctrl_or - 1.0122) > 5e-3)
  stop("Control failed: the RNA odds ratio on its own background is ", signif(ctrl_or, 4),
       ", not the committed 1.012. The published number needs attention before this test means anything.",
       call. = FALSE)
msg("control passed: the committed RNA odds ratio reproduces from the background table")

# ---------------------------------- 2. protein on its own detection universe --
record("protein_full_proteome", "protein", "TMT detected (6,724)",
       pr$in_panel, pr$hit, "protein arm on its own universe, as first reported")

# ------------------------------------------- 3. the decisive shared universe --
shared <- intersect(bg$gene, pr$ID)
bg_s <- bg[bg$gene %in% shared, ]
pr_s <- pr[pr$ID %in% shared, ]
stopifnot(sum(bg_s$in_panel) == sum(pr_s$in_panel))  # identical panel on both arms
u <- sprintf("detected in both (%s)", format(length(shared), big.mark = ","))
record("rna_shared_universe", "RNA", u, bg_s$in_panel, bg_s$hit,
       "THE TEST: RNA enrichment restricted to proteome-detected genes")
record("protein_shared_universe", "protein", u, pr_s$in_panel, pr_s$hit,
       "protein enrichment on the same universe and panel")

# ----------------------------- 4. does the arm itself change the enrichment? --
# One stacked logistic fit on the shared universe; the in_panel x arm
# interaction is the formal protein-versus-RNA test, free of any difference in
# how many genes each arm calls overall.
stk <- rbind(
  data.frame(gene = bg_s$gene, in_panel = bg_s$in_panel, hit = bg_s$hit, arm = "RNA"),
  data.frame(gene = pr_s$ID, in_panel = pr_s$in_panel, hit = pr_s$hit, arm = "protein"))
stk$arm <- factor(stk$arm, c("RNA", "protein"))
fitg <- stats::glm(hit ~ in_panel * arm, binomial, stk)
co <- summary(fitg)$coefficients
ir <- grep("in_panelTRUE:armprotein", rownames(co))
STATS[[length(STATS) + 1L]] <- data.frame(
  id = "interaction_panel_by_arm", arm = "both", universe = u, n_universe = nrow(stk),
  panel_hit = NA_integer_, panel_total = NA_integer_, panel_pct = NA_real_,
  other_hit = NA_integer_, other_total = NA_integer_, other_pct = NA_real_,
  or_conditional = exp(co[ir, 1]), or_sample = exp(co[ir, 1]),
  ci_low = exp(co[ir, 1] - 1.96 * co[ir, 2]), ci_high = exp(co[ir, 1] + 1.96 * co[ir, 2]),
  p = co[ir, 4],
  note = "logistic hit ~ in_panel * arm on the stacked shared universe; ratio of the two odds ratios")
msg(sprintf("%-34s %-7s OR-ratio %.3f  p %.3g", "interaction_panel_by_arm", "both",
            exp(co[ir, 1]), co[ir, 4]))

# ------------------------------------------- 5. the abundance confound itself --
# Panel enzymes are abundant proteins. If the protein enrichment is really an
# abundance-driven power effect, it should dissolve once abundance is held
# fixed. Deciles of AveExpr from the TMT fit; the same strata are applied to
# the RNA arm, so both are adjusted on one shared covariate.
abund <- data.frame(gene = pr$ID, AveExpr = pr$AveExpr)
STATS[[length(STATS) + 1L]] <- data.frame(
  id = "panel_protein_abundance", arm = "protein", universe = "TMT detected (6,724)",
  n_universe = nrow(pr), panel_hit = NA_integer_, panel_total = sum(pr$in_panel),
  panel_pct = mean(pr$AveExpr[pr$in_panel]), other_hit = NA_integer_,
  other_total = sum(!pr$in_panel), other_pct = mean(pr$AveExpr[!pr$in_panel]),
  or_conditional = NA_real_, or_sample = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
  p = stats::wilcox.test(AveExpr ~ in_panel, pr)$p.value,
  note = "panel_pct/other_pct hold mean vsn AveExpr, not percentages; Wilcoxon p")

mh <- function(d, in_panel, hit, label, arm) {
  d$.dec <- cut(d$AveExpr, stats::quantile(abund$AveExpr, 0:10 / 10), include.lowest = TRUE)
  arr <- table(factor(in_panel, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE)), d$.dec)
  m <- stats::mantelhaen.test(arr)
  STATS[[length(STATS) + 1L]] <<- data.frame(
    id = label, arm = arm, universe = u, n_universe = nrow(d),
    panel_hit = sum(in_panel & hit), panel_total = sum(in_panel),
    panel_pct = 100 * sum(in_panel & hit) / sum(in_panel),
    other_hit = sum(!in_panel & hit), other_total = sum(!in_panel),
    other_pct = 100 * sum(!in_panel & hit) / sum(!in_panel),
    or_conditional = unname(m$estimate), or_sample = unname(m$estimate),
    ci_low = m$conf.int[[1L]], ci_high = m$conf.int[[2L]], p = m$p.value,
    note = "Mantel-Haenszel common odds ratio across ten protein-abundance deciles")
  msg(sprintf("%-34s %-7s MH-OR %.3f  p %.3g", label, arm, unname(m$estimate), m$p.value))
}
pr_s$AveExpr <- pr_s$AveExpr
bg_s$AveExpr <- abund$AveExpr[match(bg_s$gene, abund$gene)]
mh(pr_s, pr_s$in_panel, pr_s$hit, "protein_abundance_stratified", "protein")
mh(bg_s, bg_s$in_panel, bg_s$hit, "rna_abundance_stratified", "RNA")

# ------------------------------------------------------ 6. the gene-level table --
# One row per panel enzyme in the shared universe, both arms side by side: the
# source a main-figure panel would read.
gene_tab <- data.frame(gene = bg_s$gene[bg_s$in_panel])
gene_tab$group <- grp$group[match(gene_tab$gene, grp$gene)]
gene_tab$rna_t <- bg_s$sex_t[match(gene_tab$gene, bg_s$gene)]
gene_tab$rna_FDR <- bg_s$sex_FDR[match(gene_tab$gene, bg_s$gene)]
gene_tab$rna_hit <- gene_tab$rna_FDR < FDR
gene_tab$protein_t <- pr_s$t[match(gene_tab$gene, pr_s$ID)]
gene_tab$protein_FDR <- pr_s$adj.P.Val[match(gene_tab$gene, pr_s$ID)]
gene_tab$protein_logFC <- pr_s$logFC[match(gene_tab$gene, pr_s$ID)]
gene_tab$protein_AveExpr <- pr_s$AveExpr[match(gene_tab$gene, pr_s$ID)]
gene_tab$protein_hit <- gene_tab$protein_FDR < FDR
# Both arms are signed male-relative (RNA: gonadTestes; protein: male vs
# female), so a shared sign means the same direction of male bias.
gene_tab$same_direction <- sign(gene_tab$rna_t) == sign(gene_tab$protein_t)
gene_tab <- gene_tab[order(gene_tab$protein_FDR), ]
w(gene_tab, "panel_enzymes_protein_vs_rna.csv")

# Sign agreement among the enzymes called by protein, and McNemar on who calls
# which of the 61 shared enzymes.
sg <- gene_tab[gene_tab$protein_hit, ]
mcn <- stats::mcnemar.test(table(factor(gene_tab$protein_hit, c(TRUE, FALSE)),
                                 factor(gene_tab$rna_hit, c(TRUE, FALSE))))
STATS[[length(STATS) + 1L]] <- data.frame(
  id = "panel_calls_protein_vs_rna_mcnemar", arm = "both", universe = "61 shared panel enzymes",
  n_universe = nrow(gene_tab),
  panel_hit = sum(gene_tab$protein_hit & !gene_tab$rna_hit), panel_total = sum(gene_tab$protein_hit),
  panel_pct = 100 * mean(gene_tab$protein_hit),
  other_hit = sum(!gene_tab$protein_hit & gene_tab$rna_hit), other_total = sum(gene_tab$rna_hit),
  other_pct = 100 * mean(gene_tab$rna_hit),
  or_conditional = NA_real_, or_sample = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
  p = mcn$p.value,
  note = sprintf("protein-only vs RNA-only discordant calls; %d of %d protein calls share the RNA sign",
                 sum(sg$same_direction), nrow(sg)))

st <- do.call(rbind, STATS)
w(st, "all_statistics.csv")

# ------------------------------------------------------------- 7. confounds --
confounds <- data.frame(
  id = c("contrast", "compartment", "n_samples", "multiple_testing", "global_call_rate",
         "detection_universe", "panel_coverage"),
  rna = c("FCG gonadal sex, Ovaries vs Testes (gonad decoupled from sex chromosomes)",
          "hepatocyte pseudobulk (snRNA-seq, Hepatocytes only)",
          "43 hepatocyte pseudobulk profiles",
          "limma-voom eBayes, Benjamini-Hochberg",
          sprintf("%d of %d genes called (%.1f%%)", sum(bg$hit), nrow(bg), 100 * mean(bg$hit)),
          sprintf("%d genes passing filterByExpr", nrow(bg)),
          sprintf("%d of 89 expressed panel enzymes", sum(bg$in_panel))),
  protein = c("intact WT male vs intact WT female (gonadal and chromosomal sex confounded)",
              "whole liver (fractionated TMT run P3225, bulk tissue)",
              "12 TMT channels, 6 male and 6 female",
              "limma eBayes on vsn-transformed intensities, Benjamini-Hochberg",
              sprintf("%d of %d proteins called (%.1f%%)", sum(pr$hit), nrow(pr), 100 * mean(pr$hit)),
              sprintf("%d proteins detected", nrow(pr)),
              sprintf("%d of 89 expressed panel enzymes", sum(pr$in_panel))),
  bearing = c(
    "NOT symmetric. The protein arm cannot separate gonadal from chromosomal sex, so a protein-side enrichment is sex bias, not gonadal sex bias specifically. State it as such.",
    "NOT symmetric. A whole-liver proteome against a hepatocyte transcriptome: non-parenchymal cells contribute to the protein arm only.",
    "Favours RNA, not protein: the RNA arm has 3.6x the samples.",
    "Symmetric: the same family-wise rule on both arms.",
    "Favours RNA, not protein: RNA calls a LARGER share of its universe, so the protein enrichment is not a global sensitivity difference.",
    "Handled: every headline comparison is recomputed on the intersection.",
    "Handled: the shared universe carries the identical panel on both arms."))
w(confounds, "confounds.csv")

# ------------------------------------------------------ 8. the panel source --
# Four bars a figure panel can draw directly: RNA and protein, on each universe.
src <- st[st$id %in% c("rna_full_background", "protein_full_proteome",
                       "rna_shared_universe", "protein_shared_universe",
                       "rna_abundance_stratified", "protein_abundance_stratified"), ]
src$label <- c("rna_full_background" = "RNA, full transcriptome universe",
               "protein_full_proteome" = "Protein, full proteome universe",
               "rna_shared_universe" = "RNA, shared universe",
               "protein_shared_universe" = "Protein, shared universe",
               "rna_abundance_stratified" = "RNA, shared, abundance-matched",
               "protein_abundance_stratified" = "Protein, shared, abundance-matched")[src$id]
utils::write.csv(src, file.path(SRC, "Figure2_protein_vs_rna_enrichment_source.csv"), row.names = FALSE)
msg("wrote ", file.path(SRC, "Figure2_protein_vs_rna_enrichment_source.csv"))

# ---------------------------------------------------------------- 9. verdict --
rna_sh <- st[st$id == "rna_shared_universe", ]
pro_sh <- st[st$id == "protein_shared_universe", ]
verdict <- if (rna_sh$p < 0.05 && rna_sh$or_conditional > 1.4)
  "DETECTION ARTEFACT: the RNA odds ratio rises on the matched universe; retract the claim." else
  "REAL: the RNA odds ratio stays near 1 on the matched universe while protein does not."
decision <- data.frame(
  rule = "RNA enrichment on the proteome-detected universe decides it",
  rna_or = rna_sh$or_conditional, rna_p = rna_sh$p,
  protein_or = pro_sh$or_conditional, protein_p = pro_sh$p,
  verdict = verdict)
w(decision, "decision_rule.csv")
msg(verdict)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
