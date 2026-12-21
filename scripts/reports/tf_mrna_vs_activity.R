#!/usr/bin/env Rscript
# Does the Figure 3 TF layer track TF mRNA or TF activity? (task 21 Dec #26)
#
# RNA-side only; no MOFA or MOON re-run, no lipid tables.
#  1. In vivo (43 FCG hepatocyte pseudobulks): per-mouse decoupleR ULM activity,
#     computed exactly as Workflow 04 STEP 7c (scaled_RNA, CollecTRI with Ar/Esr1
#     replaced by the hormone target sets, minsize 20), against each TF's own
#     scaled mRNA. TF set = Figure 3B TFs, the 49 MOON upstream inputs, and the
#     S14B route nodes (Nr2f1, Nr4a2, Rxra).
#  2. Factor level: each TF's own Factor 1 mRNA weight against its Factor 1 ULM
#     activity (the MOON input), from the frozen factor1_inputs.rds.
#  3. CSB336 in vitro: ULM activity of each knocked-down TF's regulon on the
#     knockdown-vs-Neg2 limma t-statistics (Table S20b), plus own-mRNA logFC.
#
# Usage: Rscript scripts/reports/tf_mrna_vs_activity.R <out_dir>

suppressPackageStartupMessages({
  library(decoupleR)
  library(readr)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else "results/runs/tf_mrna_vs_activity"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source("scripts/core/data_loading.R")

# Regulons as Workflow 04 STEP 7c (04_mofa_integration.R:1076-1092)
load("support/TF_regulons.RData")
TF_regulons <- TF_regulons[complete.cases(TF_regulons), ]
hormone <- as.data.frame(read_csv("support/Gonadal_Hormone_Genes.csv", show_col_types = FALSE))
hormone$source <- gsub("AR", "Ar", gsub("ESR1", "Esr1", gsub("_spec", "", hormone$source)))
TF_regulons <- rbind(TF_regulons[!TF_regulons$source %in% c("Ar", "Esr1"), ], hormone)

# ---- 1. In vivo per-mouse mRNA vs activity ----
rna <- load_rna_data(verbose = FALSE)
# load_rna_data() already sets gene rownames
meta <- read.csv("data/RNA/meta_data_df.csv")
hep <- meta$sample[meta$cell_type == "Hepatocytes" & meta$gonadal_type %in% c("Ovaries", "Testes")]
stopifnot(length(hep) == 43L, all(hep %in% colnames(rna)))
mat <- as.matrix(rna[, hep])
act <- run_ulm(mat = mat, network = TF_regulons, minsize = 20)
act_w <- reshape2::dcast(act, source ~ condition, value.var = "score")
rownames(act_w) <- act_w$source
act_w <- as.matrix(act_w[, hep])

att <- read.csv("results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_compressed_ATT.csv")
fig3b <- att$node[att$type == "TF"]
inp <- readRDS("miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds")
up <- inp$tf_activity
moon_inputs <- sub("^Gene__", "", names(up)[abs(up) > 2])
route <- c("Nr2f1", "Nr4a2", "Rxra")
tfs <- unique(c(fig3b, moon_inputs, route))
gonad <- meta$gonadal_type[match(hep, meta$sample)]

rows <- lapply(tfs, function(tf) {
  has_mrna <- tf %in% rownames(mat); has_act <- tf %in% rownames(act_w)
  r <- data.frame(tf = tf, in_fig3b = tf %in% fig3b, moon_input = tf %in% moon_inputs,
    route_node = tf %in% route, mrna_measured = has_mrna, activity_scored = has_act,
    spearman_mrna_activity = NA_real_, p_mrna_activity = NA_real_,
    mrna_sex_t = NA_real_, activity_sex_t = NA_real_)
  if (has_act) r$activity_sex_t <- unname(t.test(act_w[tf, ] ~ gonad)$statistic)
  if (has_mrna && sd(mat[tf, ]) > 0) r$mrna_sex_t <- unname(t.test(mat[tf, ] ~ gonad)$statistic)
  if (has_mrna && has_act && sd(mat[tf, ]) > 0) {
    ct <- suppressWarnings(cor.test(mat[tf, ], act_w[tf, ], method = "spearman"))
    r$spearman_mrna_activity <- unname(ct$estimate); r$p_mrna_activity <- ct$p.value
  }
  r
})
invivo <- do.call(rbind, rows)
invivo$fdr_mrna_activity <- p.adjust(invivo$p_mrna_activity, "BH")
# t.test(x ~ gonad) is Ovaries minus Testes; flip so positive = testes-higher
invivo$mrna_sex_t <- -invivo$mrna_sex_t; invivo$activity_sex_t <- -invivo$activity_sex_t
write.csv(invivo, file.path(out_dir, "invivo_tf_mrna_vs_activity.csv"), row.names = FALSE)

# ---- 2. Factor level: own mRNA weight vs ULM activity on weights ----
fa <- inp$original_tf_activity
gw <- inp$original_hepatocyte_gene_weight
fl <- data.frame(tf = names(fa), factor1_activity = unname(fa),
  factor1_own_mrna_weight = unname(gw[names(fa)]))
fl$factor1_own_mrna_weight_pct_rank <- ecdf(abs(gw))(abs(fl$factor1_own_mrna_weight))
fl$moon_input <- abs(fl$factor1_activity) > 2
write.csv(fl, file.path(out_dir, "factor1_tf_activity_vs_own_mrna_weight.csv"), row.names = FALSE)
fl_ok <- fl[!is.na(fl$factor1_own_mrna_weight), ]
fct <- cor.test(fl_ok$factor1_activity, fl_ok$factor1_own_mrna_weight, method = "spearman", exact = FALSE)
fct_in <- with(fl_ok[fl_ok$moon_input, ], cor.test(factor1_activity, factor1_own_mrna_weight, method = "spearman", exact = FALSE))

# ---- 3. CSB336: did the TF knockdowns lower regulon activity? ----
s20 <- read.csv("results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv")
s20 <- s20[!is.na(s20$gene_name) & s20$gene_name != "", ]
s20 <- s20[!duplicated(paste(s20$contrast, s20$gene_name)), ]
tmat <- reshape2::dcast(s20, gene_name ~ contrast, value.var = "t")
rownames(tmat) <- tmat$gene_name; tmat <- as.matrix(tmat[, -1, drop = FALSE])
tmat[is.na(tmat)] <- 0
kd_act <- run_ulm(mat = tmat, network = TF_regulons, minsize = 20)
kd_focus <- kd_act[kd_act$source %in% c("Rxra", "Cebpb", "Cebpa", "Nr2f1", "Nr4a2", "Ppara", "Nr1h4", "Nr1h3"), ]
own <- s20[s20$gene_name %in% c("Rxra", "Cebpb", "Pld1", "Pld2", "Pla2g4a"),
  c("contrast", "gene_name", "logFC", "t", "adj.P.Val")]
write.csv(kd_focus, file.path(out_dir, "csb336_tf_regulon_activity.csv"), row.names = FALSE)
write.csv(own, file.path(out_dir, "csb336_own_mrna.csv"), row.names = FALSE)
# rank of the Rxra regulon among all TFs in the Rxra arm
rx <- kd_act[kd_act$condition == "Rxra", ]
rx$rank_low <- rank(rx$score)

sink(file.path(out_dir, "summary.txt"))
cat("TFs examined:", length(tfs), " (Fig 3B:", length(fig3b), " MOON inputs:", length(moon_inputs), ")\n")
ok <- invivo[!is.na(invivo$spearman_mrna_activity), ]
cat("In vivo per-mouse Spearman(own mRNA, ULM activity), n = 43 hepatocyte pseudobulks\n")
cat("  scored:", nrow(ok), " median rho:", round(median(ok$spearman_mrna_activity), 2),
    " IQR:", paste(round(quantile(ok$spearman_mrna_activity, c(.25, .75)), 2), collapse = " to "), "\n")
cat("  FDR<0.05 positive:", sum(ok$fdr_mrna_activity < .05 & ok$spearman_mrna_activity > 0),
    " negative:", sum(ok$fdr_mrna_activity < .05 & ok$spearman_mrna_activity < 0), "\n")
cat("  sex-direction agreement (sign mrna_sex_t == sign activity_sex_t):",
    sum(sign(ok$mrna_sex_t) == sign(ok$activity_sex_t)), "/", nrow(ok), "\n")
print(ok[ok$route_node | ok$tf %in% c("Esr1", "Ar", "Dbp", "Nfic", "Ppara"),
  c("tf", "in_fig3b", "moon_input", "spearman_mrna_activity", "fdr_mrna_activity", "mrna_sex_t", "activity_sex_t")], row.names = FALSE)
cat("\nFactor level (367 TFs): Spearman(Factor1 ULM activity, own Factor1 mRNA weight) rho =",
    round(fct$estimate, 2), " p =", signif(fct$p.value, 2), " n =", nrow(fl_ok), "\n")
cat("  MOON inputs only: rho =", round(fct_in$estimate, 2), " p =", signif(fct_in$p.value, 2),
    " n =", sum(fl_ok$moon_input), "\n")
print(fl[fl$tf %in% c(route, "Esr1", "Ar", "Dbp", "Nfic"), ], row.names = FALSE)
cat("\nCSB336 regulon activity on knockdown-vs-Neg2 t (ULM):\n")
print(kd_focus[kd_focus$source %in% c("Rxra", "Cebpb", "Cebpa"), c("source", "condition", "score", "p_value")], row.names = FALSE)
cat("Rxra regulon in Rxra arm: rank", rx$rank_low[rx$source == "Rxra"], "of", nrow(rx), "(1 = most decreased)\n")
cat("\nCSB336 own mRNA:\n"); print(own, row.names = FALSE)
sink()
cat(readLines(file.path(out_dir, "summary.txt")), sep = "\n")
