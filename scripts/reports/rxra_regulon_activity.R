# Rxra regulon activity: the decoupleR scores behind the manuscript's Rxra claim.
#
# Why this script exists. The manuscript cites decoupleR *regulon activity* scores for
# Rxra and points at Table S20b. Table S20b is the CSB336 knockdown limma fit: one row per
# gene per siRNA arm, with logFC, t and adj.P.Val. It carries no regulon score for any TF,
# so the cited number cannot be read out of it. This script writes the regulon scores to
# tracked files, from the same Table S20b the manuscript already cites plus the in vivo
# fits where an Rxra regulon score already exists.
#
# WHICH ULM CONVENTION. The repository has two live ULM conventions for the *knockdown
# lipid* scores -- matched-lipid (scripts/core/validation_fig3fg.R) and whole-matrix
# (scripts/core/zonation_update_fcg.R, scripts/core/validation_global.R) -- which give
# different numbers and neither of which is stale (Figure 5F's -6.65 against Table S19's
# -7.19). NEITHER applies here. A TF regulon score is a third thing: decoupleR::run_ulm()
# over support/TF_regulons.RData (CollecTRI-derived, 1,043 TFs, mor +/-1), minsize 20,
# scoring a GENE statistic vector, not a lipid one. The three must not be conflated, and
# an Rxra number is only ever in this third convention. This is the convention
# scripts/core/enrichment_analysis.R:run_tf_activity() implements and that every tracked
# TF-activity table in the repository was produced under.
#
# Outputs (both tracked):
#   TableS20d_knockdown_tf_regulon_activity.csv   every TF scored on every CSB336 arm
#   TableS20d_rxra_regulon_activity_by_context.csv  the Rxra score in each context
#
# Run: Rscript scripts/reports/rxra_regulon_activity.R

suppressPackageStartupMessages({
  library(decoupleR)
})

ROOT <- getwd()
stopifnot("Run from the repository root" = file.exists(file.path(ROOT, "support/TF_regulons.RData")))

SUPP <- file.path(ROOT, "results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables")
S20B <- file.path(SUPP, "TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv")
stopifnot("Table S20b is missing" = file.exists(S20B))

MINSIZE <- 20L

# ---------------------------------------------------------------- the regulon prior
load(file.path(ROOT, "support/TF_regulons.RData"))  # TF_regulons: source, target, mor
TF_regulons <- TF_regulons[complete.cases(TF_regulons), ]
rxra_prior <- sum(TF_regulons$source == "Rxra")
cat(sprintf("Prior: %d edges, %d TFs; Rxra regulon %d targets\n",
            nrow(TF_regulons), length(unique(TF_regulons$source)), rxra_prior))
stopifnot("The Rxra regulon fell below decoupleR's minsize; no Rxra score can be reported" =
            rxra_prior >= MINSIZE)

# ------------------------------------- 1. recomputed from Table S20b (the cited table)
kd <- read.csv(S20B, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("contrast", "gene_name", "t", "AveExpr") %in% names(kd)))
kd <- kd[!is.na(kd$gene_name) & nzchar(kd$gene_name) & !is.na(kd$t), ]

# One row per gene name per arm. Where limma fitted several gene_ids under one symbol the
# most-expressed one is kept, so the choice does not depend on the statistic being scored.
kd <- kd[order(kd$contrast, kd$gene_name, -kd$AveExpr), ]
kd <- kd[!duplicated(kd[, c("contrast", "gene_name")]), ]

arms <- sort(unique(kd$contrast))
genes <- sort(unique(kd$gene_name))
mat <- matrix(NA_real_, nrow = length(genes), ncol = length(arms),
              dimnames = list(genes, arms))
mat[cbind(kd$gene_name, kd$contrast)] <- kd$t
stopifnot("Table S20b is not a complete gene x arm grid" = !anyNA(mat))
cat(sprintf("Table S20b: %d genes x %d siRNA arms (%s)\n",
            nrow(mat), ncol(mat), paste(arms, collapse = ", ")))

kd_scores <- decoupleR::run_ulm(mat = mat, network = TF_regulons, minsize = MINSIZE)
kd_scores <- as.data.frame(kd_scores)
kd_scores$p_adj_BH <- NA_real_
for (a in arms) {
  i <- kd_scores$condition == a
  kd_scores$p_adj_BH[i] <- p.adjust(kd_scores$p_value[i], "BH")
}
kd_scores$regulon_targets <- as.integer(table(TF_regulons$source)[kd_scores$source])
kd_scores <- kd_scores[order(kd_scores$condition, kd_scores$p_value), ]
names(kd_scores)[names(kd_scores) == "source"] <- "tf"
names(kd_scores)[names(kd_scores) == "condition"] <- "sirna_arm"
kd_scores$statistic <- "ulm"
kd_scores$convention <- "TF regulon ULM (support/TF_regulons.RData; minsize 20)"
kd_out <- kd_scores[, c("statistic", "convention", "tf", "sirna_arm", "regulon_targets",
                        "score", "p_value", "p_adj_BH")]
write.csv(kd_out, file.path(SUPP, "TableS20d_knockdown_tf_regulon_activity.csv"), row.names = FALSE)

rx <- kd_out[kd_out$tf == "Rxra", ]
cat("\nRxra regulon activity in the CSB336 knockdown arms:\n")
print(rx[, c("sirna_arm", "regulon_targets", "score", "p_value", "p_adj_BH")], row.names = FALSE)
stopifnot("Rxra was not scored in the knockdown fit" = nrow(rx) == length(arms))

# The self-consistency check the manuscript sentence rests on: knocking Rxra down should
# lower its own regulon's activity. Reported, not asserted -- it is a result either way.
rx_own <- rx$score[rx$sirna_arm == "Rxra"]
cat(sprintf("\nRxra siRNA arm, Rxra regulon activity: %.4f (p = %.3g, BH q = %.3g)%s\n",
            rx_own, rx$p_value[rx$sirna_arm == "Rxra"], rx$p_adj_BH[rx$sirna_arm == "Rxra"],
            if (rx_own < 0) " -- lower, the expected direction" else
              " -- NOT lower; the siRNA did not reduce the regulon's activity"))

# --------------------------- 2. the Rxra score in every context the repository holds
read_if <- function(p) if (file.exists(file.path(ROOT, p))) read.csv(file.path(ROOT, p),
                                                                    stringsAsFactors = FALSE) else NULL

ctx <- list()
add <- function(context, matrix_scored, score, p_value, p_adj, targets, source_file) {
  ctx[[length(ctx) + 1L]] <<- data.frame(
    context = context, matrix_scored = matrix_scored,
    ulm_score = score, p_value = p_value, p_adj_BH = p_adj,
    regulon_targets = targets, source_file = source_file, stringsAsFactors = FALSE)
}

for (a in arms) {
  add(sprintf("CSB336 siRNA %s vs Neg2", a), "Table S20b limma t, primary hepatocytes",
      rx$score[rx$sirna_arm == a], rx$p_value[rx$sirna_arm == a], rx$p_adj_BH[rx$sirna_arm == a],
      rxra_prior, "recomputed here from TableS20b")
}

# MOFA Factor 1 hepatocyte loading -- the score the COSMOS/MOON documents call -0.74957.
f1 <- read_if("miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_hepatocyte_tf_activities_mapped.csv")
if (!is.null(f1) && "Rxra" %in% f1$source) {
  r <- f1[f1$source == "Rxra", ][1, ]
  add("MOFA Factor 1 hepatocyte RNA loading", "Factor 1 weight vector",
      r$score, r$p_value, r$p_adj_BH, r$n_measured_targets,
      "miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_hepatocyte_tf_activities_mapped.csv")
}

# FCG pseudobulk hepatocytes, gonadal-sex contrast.
pb <- file.path(ROOT, "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/tf_scores_df_all.RData")
if (file.exists(pb)) {
  env <- new.env(); load(pb, envir = env)
  tfr <- as.data.frame(get(ls(env)[1], envir = env))
  keep <- tfr$source == "Rxra" & grepl("Hepatocytes$", tfr$condition)
  for (i in which(keep)) {
    add(paste("FCG pseudobulk,", tfr$condition[i]), "FCG pseudobulk limma t",
        tfr$score[i], tfr$p_value[i], NA_real_, rxra_prior,
        "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/tf_scores_df_all.RData")
  }
}

# Independent cohort: the NCB liver multiome sex contrast, same prior and minsize.
ncb <- read_if("results/current/05_sex_polarised_zonation_gene_lipid_interactions/external_validation/ncb_liver_multiome/tf_activity_sex_per_tf.csv")
if (!is.null(ncb) && "Rxra" %in% ncb$TF) {
  r <- ncb[ncb$TF == "Rxra", ][1, ]
  add("Independent NCB liver multiome, sex contrast", "NCB pseudobulk limma t",
      r$theirs_overall, NA_real_, NA_real_, rxra_prior,
      "results/current/05_sex_polarised_zonation_gene_lipid_interactions/external_validation/ncb_liver_multiome/tf_activity_sex_per_tf.csv")
}

out <- do.call(rbind, ctx)
out$tf <- "Rxra"
out$statistic <- "ulm"
out$convention <- "TF regulon ULM (support/TF_regulons.RData; minsize 20)"
out <- out[, c("tf", "statistic", "convention", "context", "matrix_scored",
               "regulon_targets", "ulm_score", "p_value", "p_adj_BH", "source_file")]
write.csv(out, file.path(SUPP, "TableS20d_rxra_regulon_activity_by_context.csv"), row.names = FALSE)

cat("\nRxra regulon activity by context:\n")
print(out[, c("context", "ulm_score", "p_value", "p_adj_BH")], row.names = FALSE)

# Rxra sits below the |activity| > 2 cutoff that selects the Figure 3 strong TF layer on
# Factor 1, so no sentence may present it as a strong or significant regulon.
cat("\nWritten:\n  ", file.path(SUPP, "TableS20d_knockdown_tf_regulon_activity.csv"),
    "\n  ", file.path(SUPP, "TableS20d_rxra_regulon_activity_by_context.csv"), "\n")
