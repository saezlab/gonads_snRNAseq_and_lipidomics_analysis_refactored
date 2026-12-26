#!/usr/bin/env Rscript
# Revision control, Task 3: within-arm dose-response on knockdown depth.
#
# A knockdown arm's lipid effect can always be blamed on the shared transfection
# response. A CONTINUOUS dependence on knockdown depth cannot: the shared
# response does not vary with how deeply a given well was knocked down. This
# script asks whether each enzyme arm's prespecified lipid set tracks that arm's
# own target expression, well by well.
#
# Run from the repository root:
#   Rscript scripts/workflows/37_within_arm_dose_response.R \
#     [--output=results/revision_controls/task03_within_arm_dose_response]
#
# PRESPECIFIED PLAN (fixed before any result was printed; see REPORT.md)
#
# 1. One experiment only: CSB334, the five-enzyme panel, because it is the only
#    knockdown round whose RNA-seq wells and lipidomics wells are THE SAME wells.
#    data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv carries csb334_well 1-24 and
#    the counts matrix carries CSB334_01-24 in the same siRNA order, so well w
#    has both a target expression and a lipid profile. Round 2 and CSB336 have no
#    matched per-well lipidomics and are not analysed here.
#
# 2. Target expression: TMM-normalised log2 CPM from the tracked CSB334 salmon
#    counts. Every targeted transcript is kept through filtering, as in
#    Workflow 19. The "Elovl3" siRNA arm is read as an Elovl1 knockdown, which is
#    what the manuscript reports (Elovl3 is not expressed in cultured
#    hepatocytes; Table S19, Table S20a).
#
# 3. Lipid set score per well: each lipid's log2 TIC is standardised across all
#    24 wells, then
#        score(well) = mean z over the set - mean z over the reference set
#    with set and reference taken from the repository's own prespecified
#    definitions (scripts/core/validation_enzyme_kd.R, ekd_tests):
#        Cers6  C16:0 N-acyl sphingolipids vs other N-acyl-resolved sphingolipids
#        Sgms1  SM vs all other lipids
#        Scd1   16:1/18:1 chain-resolved glycerolipids vs other chain-resolved
#    and, for the Elovl1 arm, from the pairing fixed in the task brief itself
#    ("Elovl1 and Elovl3 -> C22-C26 species"): species carrying a C22-C26 chain
#    versus other chain-resolved species.
#    ELOVL6 IS SKIPPED. Neither the repository nor the task brief prespecifies a
#    lipid set for it, and ground rule 1 forbids substituting a proxy. Its target
#    expression is still reported, so the omission is visible.
#
# 4. Models, per arm: the arm's 4 wells plus the 4 matched Neg2 wells, n = 8.
#    primary        score ~ log2CPM(target) + replicate block   (the brief's model)
#    within_arm     score ~ log2CPM(target), the arm's 4 wells only
#    no_block       score ~ log2CPM(target), all 8 wells
#    The within-arm model is the one that is strictly immune to the shared
#    response, because it never compares a transfected well with a control well.
#    All three are reported for every arm.
#
# 5. Pooled across arms, each arm with its own target and its own set, target
#    expression centred within arm so that no slope is driven by arms differing
#    in baseline expression. Four pooled estimates, because they answer two
#    different questions and must not be confused:
#    (i)   lme4 over ALL 8 wells per arm, score ~ centred log2CPM + (1 | arm).
#          Centring within arm does NOT remove the knockdown-versus-control
#          contrast, because both groups are inside the arm, so this is the
#          POOLED PRIMARY model, not a within-arm quantity.
#    (ii)  the same over all wells with arm as a fixed effect, because with four
#          arms a random intercept is near-singular.
#    (iii) the same over the TREATED wells only: the pooled STRICTLY WITHIN-ARM
#          estimate, the one that is immune to the shared response.
#    (iv)  random-effects meta-analysis (DerSimonian-Laird) of the per-arm
#          within_arm slopes, as a sensitivity that does not pool the wells.
#
#    POWER CAVEAT, stated before the result: a within-arm slope can only be
#    estimated if knockdown depth actually varies between the four wells of an
#    arm. The spread of target log2 CPM within each arm is therefore reported
#    beside every within-arm estimate, and a null with almost no spread means
#    the design carries no dose information, which is not the same as a dose
#    effect having been excluded.
#
# 6. DECISION RULE, FIXED NOW. n is 4 wells per arm. This task is SUPPORTING
#    evidence, not a headline test. An arm is called "dose-consistent" if its
#    within_arm slope has the sign biochemistry predicts (positive: less target,
#    less of its product set, so the set score falls as target CPM falls, giving
#    a POSITIVE slope of score on target CPM) and its 95% CI excludes zero. No p
#    value is adjusted and none is reported as a headline. Every arm's estimate
#    and interval is reported whatever the outcome.
#
# Outputs, in --output:
#   input_inventory.csv          every file read, with size
#   well_level_data.csv          per well: arm, block, target, log2 CPM, set score
#   target_expression.csv        per well log2 CPM for all five targets
#   dose_response_per_arm.csv    slope, 95% CI, p, for all three models (headline)
#   dose_response_pooled.csv     the two pooled estimates
#   set_definitions.csv          which lipids are in which set and reference
#   all_statistics.csv           one tidy row per statistic reported
#   Task3_dose_response.pdf      set score against target log2 CPM, per arm
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task03_within_arm_dose_response")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

P_COUNTS <- "data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv"
P_SAMPLES <- "data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv"

# arm -> the gene the siRNA actually depletes
ARM_TARGET <- c(Cers6 = "Cers6", Elovl3 = "Elovl1", Elovl6 = "Elovl6",
                Scd1 = "Scd1", Sgms1 = "Sgms1")
ARM_LABEL <- c(Cers6 = "Cers6", Elovl3 = "Elovl1 (siElovl3)", Elovl6 = "Elovl6",
               Scd1 = "Scd1", Sgms1 = "Sgms1")
# Arms with a prespecified lipid set. Elovl6 is deliberately absent.
ARM_SET <- c("Cers6", "Elovl3", "Scd1", "Sgms1")

inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size, stringsAsFactors = FALSE)
  path
}
need(P_COUNTS, "CSB334 salmon length-scaled counts, 24 wells")
need(P_SAMPLES, "enzyme-knockdown sample sheet: well, siRNA, replicate block")

stats_rows <- list()
record <- function(part, quantity, value, detail = NA_character_) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = value, detail = detail, stringsAsFactors = FALSE)
  invisible(NULL)
}

# ------------------------------------------------- 1. the lipidomics, per well
source("scripts/core/cyp2c38_reference.R", local = TRUE)   # wp1_canonical_lipid
source("scripts/core/validation_enzyme_kd.R", local = TRUE) # ekd_* and lipid_classes
samples <- utils::read.csv(P_SAMPLES, stringsAsFactors = FALSE)
stopifnot(nrow(samples) == 24L, !anyDuplicated(samples$sample_id),
          identical(sort(unique(samples$sirna)), sort(EKD_SIRNA)))
paths <- ekd_inputs()
for (m in c("neg", "pos")) need(unname(paths[[m]]), sprintf("enzyme-knockdown TIC-normalised lipidomics, %s mode", m))
merged <- ekd_merge(paths, samples)
Ylip <- merged$y                       # 744 lipids x 24 wells, log2 TIC (Workflow 49, 22 Dec)
stopifnot(ncol(Ylip) == 24L, identical(colnames(Ylip), samples$sample_id))
cat(sprintf("Lipidomics: %d lipids x %d wells\n", nrow(Ylip), ncol(Ylip)))

chains <- ekd_chains(rownames(Ylip))
chain_list <- strsplit(chains$chains, ";", fixed = TRUE)
carbons <- lapply(chain_list, function(x) suppressWarnings(as.integer(sub(":.*", "", x))))
chains$carries_c22_c26 <- vapply(carbons, function(x) any(x >= 22 & x <= 26, na.rm = TRUE), TRUE)
chains$any_chain_resolved <- chains$n_acyl_resolved | chains$glycerolipid_chains_resolved

SETS <- list(
  Cers6 = list(
    name = "C16:0 N-acyl sphingolipids vs other N-acyl-resolved sphingolipids",
    source = "repository prespecified (scripts/core/validation_enzyme_kd.R)",
    set = chains$n_acyl_resolved & chains$n_acyl_chain %in% "16:0",
    ref = chains$n_acyl_resolved & !(chains$n_acyl_chain %in% "16:0")),
  Sgms1 = list(
    name = "SM vs all other lipids",
    source = "repository prespecified (scripts/core/validation_enzyme_kd.R)",
    set = chains$lipid_class == "SM", ref = chains$lipid_class != "SM"),
  Scd1 = list(
    name = "16:1/18:1 chain-resolved glycerolipids vs other chain-resolved glycerolipids",
    source = "repository prespecified (scripts/core/validation_enzyme_kd.R)",
    set = chains$glycerolipid_chains_resolved & chains$carries_16_1_or_18_1,
    ref = chains$glycerolipid_chains_resolved & !chains$carries_16_1_or_18_1),
  Elovl3 = list(
    name = "C22-C26 species vs other chain-resolved species",
    source = "task brief prespecified (Task 9 pairing: Elovl1 and Elovl3 -> C22-C26 species)",
    set = chains$any_chain_resolved & chains$carries_c22_c26,
    ref = chains$any_chain_resolved & !chains$carries_c22_c26))
for (a in names(SETS)) {
  s <- SETS[[a]]
  stopifnot(!any(s$set & s$ref), sum(s$set) >= 3L, sum(s$ref) >= 3L)
  record("set_definition", paste0(ARM_LABEL[[a]], ": ", s$name), sum(s$set),
         sprintf("%d in set, %d in reference", sum(s$set), sum(s$ref)))
}

Z <- t(scale(t(Ylip)))                  # each lipid standardised across the 24 wells
stopifnot(all(is.finite(Z)))
set_score <- function(a) colMeans(Z[SETS[[a]]$set, , drop = FALSE]) -
                         colMeans(Z[SETS[[a]]$ref, , drop = FALSE])

# ------------------------------------------------ 2. target expression per well
header <- strsplit(readLines(P_COUNTS, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
counts_in <- utils::read.delim(P_COUNTS, skip = 1L, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(names(counts_in)[1:2], c("gene_id", "gene_name")))
counts <- as.matrix(counts_in[, -(1:2), drop = FALSE])
rownames(counts) <- counts_in$gene_id
arm_of_column <- trimws(header[-(1:2)])
stopifnot(identical(arm_of_column, rep(EKD_SIRNA, 4L)),
          identical(colnames(counts), sprintf("CSB334_%02d", seq_len(24L))),
          is.numeric(counts), all(is.finite(counts) & counts >= 0))
# samples.csv well w corresponds to CSB334_<w>; check the siRNA labels agree.
stopifnot(identical(samples$sirna, arm_of_column[samples$csb334_well]))

dge <- edgeR::DGEList(counts = counts, group = factor(arm_of_column, levels = EKD_SIRNA))
targeted <- counts_in$gene_id[counts_in$gene_name %in% c(unname(ARM_TARGET), "Elovl3")]
keep <- edgeR::filterByExpr(dge, group = dge$samples$group) | rownames(dge) %in% targeted
dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
gene_id_of <- stats::setNames(counts_in$gene_id, counts_in$gene_name)
cat(sprintf("RNA-seq: %d genes kept of %d; %d wells\n", nrow(dge), nrow(counts), ncol(dge)))

target_rows <- do.call(rbind, lapply(names(ARM_TARGET), function(a) {
  gene <- ARM_TARGET[[a]]
  id <- gene_id_of[[gene]]
  if (is.null(id) || !id %in% rownames(logcpm)) stop("Target not in the kept counts: ", gene)
  data.frame(arm = a, target_gene = gene, sample = colnames(logcpm),
             well = seq_len(ncol(logcpm)), sirna_of_well = arm_of_column,
             log2cpm = logcpm[id, ], stringsAsFactors = FALSE)
}))
rownames(target_rows) <- NULL
for (a in names(ARM_TARGET)) {
  d <- target_rows[target_rows$arm == a, ]
  own <- d$log2cpm[d$sirna_of_well == a]; ctl <- d$log2cpm[d$sirna_of_well == "Neg2"]
  record("target_expression", paste0(ARM_LABEL[[a]], " log2 CPM, arm vs Neg2"), mean(own) - mean(ctl),
         sprintf("arm %.2f (%.2f-%.2f), Neg2 %.2f (%.2f-%.2f)", mean(own), min(own), max(own),
                 mean(ctl), min(ctl), max(ctl)))
}

# --------------------------------------------------------- 3. the well-level data
well <- do.call(rbind, lapply(ARM_SET, function(a) {
  score <- set_score(a)
  keep_well <- samples$sirna %in% c(a, "Neg2")
  d <- samples[keep_well, ]
  tr <- target_rows[target_rows$arm == a, ]
  data.frame(arm = a, arm_label = unname(ARM_LABEL[[a]]), target_gene = unname(ARM_TARGET[[a]]),
             set_name = SETS[[a]]$name, sample_id = d$sample_id, well = d$csb334_well,
             sirna = d$sirna, treated = d$sirna == a, block = d$replicate_block,
             log2cpm = tr$log2cpm[match(d$csb334_well, tr$well)],
             set_score = unname(score[d$sample_id]), stringsAsFactors = FALSE)
}))
stopifnot(!anyNA(well$log2cpm), !anyNA(well$set_score), nrow(well) == 8L * length(ARM_SET))

# ------------------------------------------------------------ 4. per-arm models
slope_row <- function(fit, arm, model, n) {
  co <- summary(fit)$coefficients
  stopifnot("log2cpm" %in% rownames(co))
  est <- co["log2cpm", "Estimate"]; se <- co["log2cpm", "Std. Error"]
  df <- stats::df.residual(fit)
  tcrit <- stats::qt(.975, df)
  data.frame(arm = arm, arm_label = unname(ARM_LABEL[[arm]]), target_gene = unname(ARM_TARGET[[arm]]),
             set_name = SETS[[arm]]$name, model = model, n_wells = n, df_residual = df,
             slope = est, se = se, ci_low = est - tcrit * se, ci_high = est + tcrit * se,
             p_value = co["log2cpm", 4L], stringsAsFactors = FALSE)
}
per_arm <- do.call(rbind, lapply(ARM_SET, function(a) {
  d <- well[well$arm == a, ]
  rbind(
    slope_row(stats::lm(set_score ~ log2cpm + factor(block), data = d), a, "primary_block_adjusted", nrow(d)),
    slope_row(stats::lm(set_score ~ log2cpm, data = d), a, "no_block", nrow(d)),
    slope_row(stats::lm(set_score ~ log2cpm, data = d[d$treated, ]), a, "within_arm_only", sum(d$treated)))
}))
per_arm$ci_excludes_zero <- per_arm$ci_low > 0 | per_arm$ci_high < 0
per_arm$dose_consistent <- per_arm$slope > 0 & per_arm$ci_excludes_zero
# How much knockdown depth actually varies, which is what a within-arm slope
# needs. Reported beside every estimate so a null cannot be over-read.
spread <- do.call(rbind, lapply(ARM_SET, function(a) {
  d <- well[well$arm == a, ]
  tr <- d$log2cpm[d$treated]; ct <- d$log2cpm[!d$treated]
  data.frame(arm = a, treated_sd = stats::sd(tr), treated_range = diff(range(tr)),
             control_sd = stats::sd(ct), control_range = diff(range(ct)),
             arm_minus_control = mean(tr) - mean(ct), stringsAsFactors = FALSE)
}))
per_arm <- merge(per_arm, spread, by = "arm", sort = FALSE)
cat("\nSpread of knockdown depth (log2 CPM) within each arm:\n")
print(spread, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(spread))) {
  record("dose_spread", paste0(ARM_LABEL[[spread$arm[i]]], " treated-well log2 CPM range"),
         spread$treated_range[i], sprintf("sd %.3f; arm minus Neg2 %.2f",
           spread$treated_sd[i], spread$arm_minus_control[i]))
}
cat("\nPer-arm dose-response:\n")
print(per_arm[, c("arm_label", "model", "n_wells", "df_residual", "slope", "ci_low", "ci_high",
                  "p_value", "dose_consistent")], row.names = FALSE, digits = 3)
for (i in seq_len(nrow(per_arm))) {
  record(paste0("per_arm_", per_arm$model[i]), paste0(per_arm$arm_label[i], " slope"), per_arm$slope[i],
         sprintf("95%% CI %.3f to %.3f, p %.3g, n %d", per_arm$ci_low[i], per_arm$ci_high[i],
                 per_arm$p_value[i], per_arm$n_wells[i]))
}

# ------------------------------------------------------------- 5. pooled models
well$log2cpm_centred <- ave(well$log2cpm, well$arm, FUN = function(x) x - mean(x))
treated <- well[well$treated, ]
treated$log2cpm_centred <- ave(treated$log2cpm, treated$arm, FUN = function(x) x - mean(x))
pooled <- list()

full <- lme4::lmer(set_score ~ log2cpm_centred + (1 | arm), data = well, REML = FALSE)
null <- lme4::lmer(set_score ~ 1 + (1 | arm), data = well, REML = FALSE)
lrt <- stats::anova(null, full)
co <- summary(full)$coefficients
est <- co["log2cpm_centred", "Estimate"]; se <- co["log2cpm_centred", "Std. Error"]
pooled[[1L]] <- data.frame(
  method = "lme4 random intercept per arm, ALL wells (pooled primary, not within-arm)",
  scope = "knockdown and Neg2 wells", n_arms = length(ARM_SET), n_wells = nrow(well),
  slope = est, se = se, ci_low = est - 1.96 * se, ci_high = est + 1.96 * se,
  p_value = lrt$`Pr(>Chisq)`[2L],
  p_source = paste0("likelihood-ratio test vs intercept-only",
                    if (lme4::isSingular(full)) "; SINGULAR random-effect fit" else ""),
  stringsAsFactors = FALSE)

fx_all <- stats::lm(set_score ~ log2cpm_centred + factor(arm), data = well)
co <- summary(fx_all)$coefficients
est <- co["log2cpm_centred", "Estimate"]; se <- co["log2cpm_centred", "Std. Error"]
tc <- stats::qt(.975, stats::df.residual(fx_all))
pooled[[2L]] <- data.frame(
  method = "lm, arm as fixed effect, ALL wells (pooled primary, not within-arm)",
  scope = "knockdown and Neg2 wells", n_arms = length(ARM_SET), n_wells = nrow(well),
  slope = est, se = se, ci_low = est - tc * se, ci_high = est + tc * se,
  p_value = co["log2cpm_centred", 4L],
  p_source = sprintf("t test, %d residual df", stats::df.residual(fx_all)), stringsAsFactors = FALSE)

fx_within <- stats::lm(set_score ~ log2cpm_centred + factor(arm), data = treated)
co <- summary(fx_within)$coefficients
est <- co["log2cpm_centred", "Estimate"]; se <- co["log2cpm_centred", "Std. Error"]
tc <- stats::qt(.975, stats::df.residual(fx_within))
pooled[[3L]] <- data.frame(
  method = "lm, arm as fixed effect, TREATED wells only (pooled strictly within-arm)",
  scope = "knockdown wells only", n_arms = length(ARM_SET), n_wells = nrow(treated),
  slope = est, se = se, ci_low = est - tc * se, ci_high = est + tc * se,
  p_value = co["log2cpm_centred", 4L],
  p_source = sprintf("t test, %d residual df", stats::df.residual(fx_within)), stringsAsFactors = FALSE)

wa <- per_arm[per_arm$model == "within_arm_only", ]
wi <- 1 / wa$se^2
fixed <- sum(wi * wa$slope) / sum(wi)
Q <- sum(wi * (wa$slope - fixed)^2)
tau2 <- max(0, (Q - (nrow(wa) - 1)) / (sum(wi) - sum(wi^2) / sum(wi)))
wr <- 1 / (wa$se^2 + tau2)
re <- sum(wr * wa$slope) / sum(wr); se_re <- sqrt(1 / sum(wr))
pooled[[4L]] <- data.frame(
  method = "random-effects meta-analysis of the four within-arm slopes (DerSimonian-Laird)",
  scope = "knockdown wells only", n_arms = nrow(wa), n_wells = sum(wa$n_wells), slope = re, se = se_re,
  ci_low = re - 1.96 * se_re, ci_high = re + 1.96 * se_re,
  p_value = 2 * stats::pnorm(abs(re / se_re), lower.tail = FALSE),
  p_source = sprintf("Wald; Q = %.2f, tau^2 = %.4f; each arm has only 2 residual df", Q, tau2),
  stringsAsFactors = FALSE)
pooled <- do.call(rbind, pooled)
cat("\nPooled across arms:\n"); print(pooled, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(pooled))) {
  record("pooled", pooled$method[i], pooled$slope[i],
         sprintf("95%% CI %.3f to %.3f, p %.3g", pooled$ci_low[i], pooled$ci_high[i], pooled$p_value[i]))
}

# ------------------------------------------------------------------- 6. figure
msp <- function(size = 7) {
  ggplot2::theme_classic(base_size = size, base_family = "Arial") +
    ggplot2::theme(axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      legend.key.size = grid::unit(3, "mm"),
      plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"),
      strip.background = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = size, face = "plain"))
}
well$panel <- paste0(well$arm_label, "\n", sub(" vs .*", "", well$set_name))
p <- ggplot2::ggplot(well, ggplot2::aes(log2cpm, set_score)) +
  ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "grey35", fill = "grey80",
                       alpha = .45, linewidth = .5) +
  ggplot2::geom_point(ggplot2::aes(shape = treated, colour = treated), size = 1.5) +
  ggplot2::scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = NULL,
                              labels = c(`FALSE` = "Neg2", `TRUE` = "knockdown")) +
  ggplot2::scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#B2182B"), name = NULL,
                               labels = c(`FALSE` = "Neg2", `TRUE` = "knockdown")) +
  ggplot2::facet_wrap(~ panel, scales = "free", nrow = 1) +
  ggplot2::labs(x = "Target log2 CPM in that well", y = "Lipid set score (mean z set - mean z reference)",
                title = "Task 3: lipid set score against knockdown depth, well by well (n = 4 per arm)") +
  msp(7)
ggplot2::ggsave(file.path(OUT, "Task3_dose_response.pdf"), p, width = 174, height = 62,
                units = "mm", device = grDevices::cairo_pdf)

# ------------------------------------------------------------------ 7. outputs
w <- function(d, name) utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
w(do.call(rbind, inventory), "input_inventory.csv")
w(well[, setdiff(names(well), "panel")], "well_level_data.csv")
w(target_rows, "target_expression.csv")
w(per_arm, "dose_response_per_arm.csv")
w(pooled, "dose_response_pooled.csv")
w(do.call(rbind, lapply(names(SETS), function(a) data.frame(
  arm = a, arm_label = unname(ARM_LABEL[[a]]), set_name = SETS[[a]]$name,
  prespecification_source = SETS[[a]]$source, lipid = rownames(Ylip),
  membership = ifelse(SETS[[a]]$set, "set", ifelse(SETS[[a]]$ref, "reference", "excluded")),
  stringsAsFactors = FALSE))), "set_definitions.csv")
w(do.call(rbind, stats_rows), "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("\nElovl6 has no prespecified lipid set in the repository or the task brief and was skipped.\n")
cat("Wrote Task 3 outputs to ", OUT, "\n", sep = "")
