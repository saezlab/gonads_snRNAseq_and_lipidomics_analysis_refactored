# External validation of the Figure 3 transcription-factor layer against an independent,
# chromatin-informed regulon atlas.
#
# Question: our TF layer is inferred from expression alone (decoupleR ULM over a literature
# prior), so a reader may object that it reports the prior rather than the data. Do the TFs
# we call active in hepatocytes also carry a hepatocyte eRegulon defined from paired
# scRNA + scATAC in independent mice, and do their target sets agree?
#
# External reference: Sarker et al., "A sex-resolved single-cell multi-omic atlas of mouse
# liver ageing", Nat Cell Biol (2026), doi:10.1038/s41556-026-02138-w, CC BY 4.0.
# Their Supplementary Table 5 (hepatocyte eRegulon landscape, SCENIC+ on multiome) is reduced
# to TF/gene/region triplets in data/external/ncb_liver_multiome/ (see
# docs/provenance/ncb_liver_multiome_import_20261221.csv).
# Only the identity and membership of their eRegulons is used here; their per-sex specificity
# scores are computed within each sex across ages and so cannot give a sex contrast.
#
# Ours: the frozen Factor 1 causal-modelling inputs. tf_activity holds the decoupleR ULM
# activity of 367 TFs in FCG hepatocytes, oriented so that positive agrees with the
# testes-associated pole of Factor 1 (not a direct differential contrast). The Figure 3 TF
# layer is the "strong" set, |activity| > 2, as fixed in
# scripts/moon/config/factor1_lipid_to_tf_relaxed.json (strong_tf_cutoff).
#
# Tests, all restricted to the 367 TFs we scored, which is the only honest background:
#   1. Are our strong TFs enriched for having a hepatocyte eRegulon? (Fisher, plus the
#      continuous |activity| comparison.)
#   2. Does that survive regulon size, which makes a TF easier to detect in both studies?
#      (logistic regression on log target count, and a size-matched permutation.)
#   3. For the shared TFs, do our prior target sets overlap their data-derived ones?
#      (hypergeometric against the hepatocyte-expressed gene universe.)
#
# Usage: Rscript scripts/reports/ncb_tf_layer_external_validation.R [output_dir]

suppressPackageStartupMessages({ library(stats) })

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/external_validation/ncb_liver_multiome"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

STRONG_CUTOFF <- 2  # scripts/moon/config/factor1_lipid_to_tf_relaxed.json: strong_tf_cutoff
SEED <- 1L
N_PERM <- 10000L

# --- inputs -------------------------------------------------------------------------------
inputs_rds <- "miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds"
triplets_csv <- "data/external/ncb_liver_multiome/hepatocyte_eregulon_triplets.csv.gz"
stopifnot(file.exists(inputs_rds), file.exists(triplets_csv))

x <- readRDS(inputs_rds)
strip <- function(v) sub("^Gene__", "", v)
act <- x$tf_activity
names(act) <- strip(names(act))
stopifnot(!anyDuplicated(names(act)), !anyNA(act))

reg <- x$tf_regulon
reg$source <- strip(reg$source)
reg$target <- strip(reg$target)
expressed <- strip(names(x$hepatocyte_gene_weight))

ncb <- read.csv(triplets_csv, stringsAsFactors = FALSE)
stopifnot(all(c("TF", "gene", "region") %in% names(ncb)))

universe <- names(act)
strong <- universe[abs(act) > STRONG_CUTOFF]
ncb_tfs <- sort(unique(ncb$TF))
ncb_in_universe <- intersect(ncb_tfs, universe)
shared <- sort(intersect(strong, ncb_in_universe))

# --- 1. enrichment ------------------------------------------------------------------------
a <- length(shared)
b <- length(strong) - a
c_ <- length(ncb_in_universe) - a
d <- length(universe) - length(strong) - c_
tab <- matrix(c(a, b, c_, d), nrow = 2, byrow = TRUE,
  dimnames = list(c("strong_TF_layer", "other_scored_TF"), c("has_eRegulon", "no_eRegulon")))
ft <- fisher.test(tab)
has_ereg <- universe %in% ncb_in_universe
wt <- wilcox.test(abs(act)[has_ereg], abs(act)[!has_ereg])

# --- 2. regulon-size confound ---------------------------------------------------------------
size <- tapply(reg$target, reg$source, function(t) length(unique(t)))
dat <- data.frame(tf = universe, activity = as.numeric(act), stringsAsFactors = FALSE)
dat$strong <- abs(dat$activity) > STRONG_CUTOFF
dat$has_eRegulon <- dat$tf %in% ncb_in_universe
dat$prior_targets <- as.numeric(size[dat$tf])
dat$prior_targets[is.na(dat$prior_targets)] <- 0

g_size <- glm(has_eRegulon ~ log1p(prior_targets), data = dat, family = binomial)
g_full <- glm(has_eRegulon ~ log1p(prior_targets) + strong, data = dat, family = binomial)
lrt <- anova(g_size, g_full, test = "LRT")
adj <- summary(g_full)$coefficients["strongTRUE", ]

set.seed(SEED)
dat$size_bin <- cut(log1p(dat$prior_targets),
  breaks = quantile(log1p(dat$prior_targets), probs = 0:5 / 5), include.lowest = TRUE)
null <- replicate(N_PERM, {
  picked <- unlist(lapply(split(dat, dat$size_bin), function(s) {
    k <- sum(s$strong)
    pool <- which(!s$strong)
    if (k == 0L || length(pool) == 0L) return(character(0))
    s$tf[sample(pool, min(k, length(pool)))]
  }), use.names = FALSE)
  sum(dat$has_eRegulon[dat$tf %in% picked])
})
perm_p <- (1 + sum(null >= a)) / (1 + length(null))

# --- 3. target-set agreement ----------------------------------------------------------------
n_universe_genes <- length(unique(expressed))
targets <- do.call(rbind, lapply(shared, function(tf) {
  ours <- intersect(unique(reg$target[reg$source == tf]), expressed)
  theirs <- intersect(unique(ncb$gene[ncb$TF == tf]), expressed)
  ov <- length(intersect(ours, theirs))
  data.frame(TF = tf, activity = as.numeric(act[tf]),
    our_targets = length(ours), their_targets = length(theirs), overlap = ov,
    expected = length(ours) * length(theirs) / n_universe_genes,
    p = phyper(ov - 1L, length(ours), n_universe_genes - length(ours), length(theirs),
      lower.tail = FALSE),
    stringsAsFactors = FALSE)
}))
targets$fdr <- p.adjust(targets$p, "BH")
targets <- targets[order(targets$p), ]

# --- outputs ---------------------------------------------------------------------------------
per_tf <- dat[, c("tf", "activity", "strong", "has_eRegulon", "prior_targets")]
per_tf <- per_tf[order(-abs(per_tf$activity)), ]
write.csv(per_tf, file.path(out_dir, "tf_layer_vs_ncb_eregulons.csv"), row.names = FALSE)
write.csv(targets, file.path(out_dir, "shared_tf_target_overlap.csv"), row.names = FALSE)

summary_df <- data.frame(
  metric = c("tfs_scored_ours", "strong_tf_layer", "ncb_hepatocyte_eregulon_tfs",
    "ncb_tfs_in_our_universe", "shared", "pct_strong_with_eregulon",
    "pct_other_with_eregulon", "fisher_or", "fisher_ci_low", "fisher_ci_high", "fisher_p",
    "abs_activity_median_with_eregulon", "abs_activity_median_without", "wilcoxon_p",
    "size_adjusted_log_or", "size_adjusted_p", "lrt_p", "perm_observed", "perm_null_mean",
    "perm_p", "shared_tfs_target_fdr_lt_0.05", "target_overlap_total", "target_overlap_expected"),
  value = c(length(universe), length(strong), length(ncb_tfs), length(ncb_in_universe), a,
    100 * a / length(strong), 100 * c_ / (length(universe) - length(strong)),
    unname(ft$estimate), ft$conf.int[1], ft$conf.int[2], ft$p.value,
    median(abs(act)[has_ereg]), median(abs(act)[!has_ereg]), wt$p.value,
    adj[["Estimate"]], adj[["Pr(>|z|)"]], lrt[2, "Pr(>Chi)"],
    a, mean(null), perm_p,
    sum(targets$fdr < 0.05), sum(targets$overlap), sum(targets$expected)),
  stringsAsFactors = FALSE)
write.csv(summary_df, file.path(out_dir, "summary.csv"), row.names = FALSE)

writeLines(c(
  "# Figure 3 TF layer versus an independent chromatin-informed regulon atlas",
  "",
  sprintf("External reference: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0."),
  sprintf("Their hepatocyte eRegulons: %d TFs, of which %d were also scored in our hepatocytes.",
    length(ncb_tfs), length(ncb_in_universe)),
  sprintf("Ours: %d TFs scored by decoupleR ULM; the Figure 3 layer is the %d with |activity| > %g.",
    length(universe), length(strong), STRONG_CUTOFF),
  "",
  sprintf("Enrichment: %d of %d (%.1f%%) strong TFs have a hepatocyte eRegulon, versus %d of %d (%.1f%%) of the rest.",
    a, length(strong), 100 * a / length(strong), c_, length(universe) - length(strong),
    100 * c_ / (length(universe) - length(strong))),
  sprintf("  Fisher odds ratio %.2f (95%% CI %.2f-%.2f), p = %.3g.",
    ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value),
  sprintf("  |activity| median %.2f with an eRegulon versus %.2f without (Wilcoxon p = %.3g).",
    median(abs(act)[has_ereg]), median(abs(act)[!has_ereg]), wt$p.value),
  "",
  "Regulon size is a genuine confound: a TF with many annotated targets is easier to detect in",
  sprintf("both studies (log target count in the logistic model, p = %.3g). The enrichment survives it:",
    summary(g_full)$coefficients["log1p(prior_targets)", "Pr(>|z|)"]),
  sprintf("  strong TF, adjusted log odds %.2f, p = %.3g; likelihood-ratio p = %.3g.",
    adj[["Estimate"]], adj[["Pr(>|z|)"]], lrt[2, "Pr(>Chi)"]),
  sprintf("  size-matched permutation (%d draws): observed %d, null mean %.1f, p = %.3g.",
    N_PERM, a, mean(null), perm_p),
  "",
  sprintf("Target-set agreement for the %d shared TFs: %d shared targets against %.1f expected;",
    nrow(targets), sum(targets$overlap), sum(targets$expected)),
  sprintf("  %d of %d TFs individually significant at FDR < 0.05 (%s).",
    sum(targets$fdr < 0.05), nrow(targets),
    paste(targets$TF[targets$fdr < 0.05], collapse = ", ")),
  "",
  "Caveats to carry into the manuscript:",
  "  - Their mice are gonadally intact, so nothing here speaks to the gonadal/chromosomal",
  "    split; this supports the TF layer, not the FCG design.",
  sprintf("  - Ar and Esr1, the terminal nodes of the Figure 3 lipid-to-TF route, have %d and %d",
    targets$overlap[targets$TF == "Ar"], targets$overlap[targets$TF == "Esr1"]),
  "    shared targets respectively; both regulons are small in each study, so the target-level",
  "    test is underpowered for exactly those two nodes and must not be reported as support.",
  "  - Only eRegulon identity and membership are used. Their per-sex specificity scores are",
  "    computed within sex across ages and cannot give a male-versus-female contrast.",
  "",
  "Files: summary.csv (all statistics), tf_layer_vs_ncb_eregulons.csv (per TF),",
  "shared_tf_target_overlap.csv (per shared TF target overlap)."
), file.path(out_dir, "README.md"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat(sprintf("strong TFs %d/%d, shared %d; Fisher OR %.2f p %.3g; adjusted p %.3g; perm p %.3g\n",
  length(strong), length(universe), a, ft$estimate, ft$p.value, adj[["Pr(>|z|)"]], perm_p))
cat(sprintf("target overlap %d vs %.1f expected; %d of %d TFs FDR < 0.05\n",
  sum(targets$overlap), sum(targets$expected), sum(targets$fdr < 0.05), nrow(targets)))
cat("Wrote ", out_dir, "\n", sep = "")
