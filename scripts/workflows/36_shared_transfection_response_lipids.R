#!/usr/bin/env Rscript
# Revision control, Task 2: remove the shared transfection response from the
# lipid side.
#
# Table S20 removed the shared transfection response from the TRANSCRIPT side of
# the knockdown experiments. The lipid side has had no equivalent, so every lipid
# conclusion from a knockdown arm still rests on a readout that may be dominated
# by "a well was transfected" rather than by "this gene was knocked down".
#
# Run from the repository root:
#   Rscript scripts/workflows/36_shared_transfection_response_lipids.R \
#     [--output=results/revision_controls/task02_shared_transfection_response] \
#     [--permutations=10000] [--seed=20261219]
#
# NOTE, 23 December 2026: the plan below keeps the lipid and gene counts it was fixed with (19-20 December).
# After the lipid re-run of 22 December the round-2 matrix has 554 lipids, the five-enzyme panel 744, and the
# global network 766 genes x 706 lipids. The rules did not change.
#
# PRESPECIFIED PLAN (fixed before any result was printed; see REPORT.md)
#
# 1. Two readout matrices, both already tracked, neither recomputed here.
#    Round 2:  661 lipids x 5 knockdowns, limma moderated t versus Neg2
#              (knockdown_t_table.csv; the readout Task 1 and Figures 4G/5G use).
#    Enzymes:  890 lipids x 5 siRNAs, limma moderated t versus Neg2, blocked on
#              replicate set (TableS15_enzyme_knockdown_lipid_effects.csv, column
#              t; the readout Figures 3G and S13A and Table S15 use).
#              [Note added 24 Dec 2026, plan text left as written: that table now
#              holds 744 lipids x 5 siRNAs. The count fell from 890 when Workflow 49
#              took over the ion-mode merge (22 Dec 2026); the matrix read here is the
#              same file, so nothing in the plan or in its results changes.]
#
# 2. (a) Shared structure. Pearson r between every pair of arms across lipids,
#    the mean of the off-diagonal entries, and the share of total variance on
#    PC1 of the column-centred matrix. Reported for both matrices.
#
# 3. (b) Two residualisations, both applied to the columns of the readout:
#    PC1   : subtract the rank-1 reconstruction, R = Yc - u1 d1 v1'.
#            Removes the single strongest shared direction, whatever it is.
#    mean  : regress each arm on the across-arm mean m = rowMeans(Y) with an
#            intercept and keep the residual. Removes exactly the component that
#            is common to all five arms in equal measure.
#    Neither is obviously right, so both are reported side by side with the raw
#    score; where they disagree, that disagreement is the result.
#
# 4. (b) Every ULM score of Task 1 is recomputed on each readout: the 5 x 769
#    global (Figure 4) matrix, the 5 x 173 zonal (Figure 6) matrix, and the
#    5 x 5 design matrix whose column g comes from the network that nominated g.
#    The ULM, the double-centring and the permutation null are identical to
#    Workflow 35; only the readout changes. The permutation is applied to the
#    residualised matrix, so the null is a null for the residualised statistic.
#
# 5. DECISION RULE FOR (b), FIXED NOW. Identical to Task 1, so that raw and
#    residualised are judged by the same standard: an arm is gene-specific if
#    its own-gene double-centred residual has one-sided NEGATIVE permutation
#    p < 0.05 after Benjamini-Hochberg across the five design arms. An arm
#    SURVIVES the shared-response correction if it meets that rule on the
#    residualised readout. Raw, PC1-residual and mean-residual verdicts are all
#    reported, for all five arms, whatever the outcome.
#
# 6. DECISION RULE FOR (c), FIXED NOW. The prespecified set tests of the
#    five-enzyme panel are rebuilt with the repository's own definitions
#    (scripts/core/validation_enzyme_kd.R, ekd_chains and ekd_tests): a two-sided
#    Wilcoxon rank-sum test of the set against its reference set. A test
#    SURVIVES if, on the residualised t, p < 0.05 AND the set median stays on
#    the same side of the reference median as in the published test. The raw
#    recomputation must reproduce the tracked p values or the run aborts.
#
#    NOTE ON COUNT. The task asks for "the three prespecified set tests". The
#    repository records FOUR prespecified (siRNA, test) pairs: Cers6 -> C16:0
#    N-acyl sphingolipids, Sgms1 -> SM, Sgms1 -> C16:0 N-acyl sphingolipids (a
#    prespecified negative control, published p = 0.581) and Scd1 -> 16:1/18:1
#    glycerolipids. All four are reported.
#
# 7. Every negative is reported in full. All three readouts' complete 5 x 769
#    and 5 x 173 score matrices are written out, and every arm and every test
#    appears in the decision tables whatever its outcome.
#
# Outputs, in --output:
#   input_inventory.csv                  every file read, with size
#   reproduction_check.csv               ULM against tracked decoupleR; the
#                                        raw prespecified tests against tracked
#   round2_arm_correlations.csv          (a) pairwise r, round 2
#   round2_pca.csv                       (a) variance per PC and PC1 loadings
#   enzyme_arm_correlations.csv          (a) pairwise r, five-enzyme panel
#   enzyme_pca.csv                       (a) variance per PC and PC1 loadings
#   scores_global_long.csv               (b) 5 x 769, three readouts, long
#   scores_zonal_long.csv                (b) 5 x 173, three readouts, long
#   scores_5x5_design.csv                (b) the 5 x 5, three readouts
#   own_gene_specificity_readouts.csv    (b) the decision table (headline)
#   prespecified_tests_readouts.csv      (c) the four tests, three readouts
#   all_statistics.csv                   one tidy row per statistic reported
#   Task2_shared_structure.pdf           (a) correlation heatmaps and scree
#   Task2_ulm_raw_vs_residual.pdf        (b) own-gene score per readout
#   Task2_prespecified_tests.pdf         (c) set versus reference t per readout
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task02_shared_transfection_response")
NPERM <- as.integer(opt("permutations", "10000"))
SEED <- as.integer(opt("seed", "20261219"))
stopifnot(is.finite(NPERM), NPERM >= 100L, is.finite(SEED))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

KD <- c("cyp2b9", "cyp2c38", "cyp2d9", "mtmr11", "sult3a1")
KD_GENE <- c(cyp2b9 = "Cyp2b9", cyp2c38 = "Cyp2c38", cyp2d9 = "Cyp2d9",
             mtmr11 = "Mtmr11", sult3a1 = "Sult3a1")
DESIGN <- c(Cyp2b9 = "global", Cyp2c38 = "global", Cyp2d9 = "global",
            Mtmr11 = "zonal", Sult3a1 = "zonal")
DESIGN_FIGURE <- c(global = "Figure 3", zonal = "Figure 5")
CONTEXT <- c("Ovaries pericentral" = "ova_central", "Ovaries periportal" = "Ovaries_portal",
             "Testes pericentral" = "testes_central", "Testes periportal" = "testes_portal")
READOUTS <- c(raw = "raw", pc1_residual = "PC1 removed", mean_residual = "across-arm mean removed")

P_KD   <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv"
P_GLOB <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv"
P_ZDIR <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"
P_T13  <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv"
P_ZREF <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv"
P_GREF <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv"
P_EKD  <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/",
                 "enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv")
P_EREF <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/",
                 "enzyme_knockdown/tables/prespecified_chain_tests.csv")

# ---------------------------------------------------------------- 0. inventory
inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size, stringsAsFactors = FALSE)
  path
}
need(P_KD, "round-2 knockdown lipid limma t (lipids x 5 knockdowns)")
need(P_GLOB, "Figure 3 global gene-lipid network (in vivo Pearson r)")
need(P_T13, "the Table S13 sex-polarised zonation-biased genes and their contexts")
need(P_ZREF, "tracked decoupleR zonal ULM scores, for the reproduction check")
need(P_GREF, "tracked decoupleR global ULM scores, for the reproduction check")
need(P_EKD, "five-enzyme panel lipid limma t (lipids x 5 siRNAs)")
need(P_EREF, "tracked prespecified chain tests, for the reproduction check")
for (ctx in CONTEXT) need(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)),
                          sprintf("zonal gene-lipid network, %s", ctx))

stats_rows <- list()
record <- function(part, quantity, value, ...) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = value, ..., stringsAsFactors = FALSE)
  invisible(NULL)
}

# ------------------------------------------------------------- 1. the readouts
t_table <- utils::read.csv(P_KD, check.names = FALSE)
stopifnot(!anyDuplicated(t_table$ID), all(KD %in% names(t_table)))
LIPID <- t_table$ID
Y_raw <- as.matrix(t_table[, KD, drop = FALSE])
rownames(Y_raw) <- LIPID
colnames(Y_raw) <- unname(KD_GENE[KD])
NL <- nrow(Y_raw)
cat(sprintf("Round-2 readout: %d lipids x %d knockdowns\n", NL, ncol(Y_raw)))

ekd <- utils::read.csv(P_EKD, check.names = FALSE)
stopifnot(all(c("lipid", "sirna", "t", "t_unblocked") %in% names(ekd)))
EKD_ARMS <- sort(unique(ekd$sirna))
EKD_LIPID <- sort(unique(ekd$lipid))
E_raw <- matrix(NA_real_, length(EKD_LIPID), length(EKD_ARMS),
                dimnames = list(EKD_LIPID, EKD_ARMS))
E_raw[cbind(match(ekd$lipid, EKD_LIPID), match(ekd$sirna, EKD_ARMS))] <- ekd$t
stopifnot(!anyNA(E_raw))
cat(sprintf("Five-enzyme readout: %d lipids x %d siRNAs (%s)\n",
            nrow(E_raw), ncol(E_raw), paste(EKD_ARMS, collapse = ", ")))

# ------------------------------------------- 2. (a) shared structure, then (b)
arm_correlations <- function(M, label) {
  r <- stats::cor(M)
  pairs <- which(upper.tri(r), arr.ind = TRUE)
  out <- data.frame(matrix = label, arm_1 = colnames(M)[pairs[, "row"]],
                    arm_2 = colnames(M)[pairs[, "col"]], pearson_r = r[upper.tri(r)],
                    stringsAsFactors = FALSE)
  out[order(-out$pearson_r), ]
}
pca_of <- function(M, label) {
  Mc <- scale(M, center = TRUE, scale = FALSE)
  s <- svd(Mc)
  variance <- s$d^2 / sum(s$d^2)
  list(svd = s, centred = Mc,
       table = data.frame(matrix = label, component = paste0("PC", seq_along(variance)),
                          variance_explained = variance,
                          pc1_loading = c(s$v[, 1L], rep(NA_real_, length(variance) - ncol(M)))[seq_along(variance)],
                          arm = c(colnames(M), rep(NA_character_, max(0L, length(variance) - ncol(M))))[seq_along(variance)],
                          stringsAsFactors = FALSE))
}
residualise_pc1 <- function(pca) {
  s <- pca$svd
  R <- pca$centred - s$u[, 1L, drop = FALSE] %*% (s$d[1L] * t(s$v[, 1L, drop = FALSE]))
  dimnames(R) <- dimnames(pca$centred)
  R
}
residualise_mean <- function(M) {
  m <- rowMeans(M)
  R <- vapply(seq_len(ncol(M)), function(j) unname(stats::resid(stats::lm(M[, j] ~ m))), numeric(nrow(M)))
  dimnames(R) <- dimnames(M)
  R
}

pca_round2 <- pca_of(Y_raw, "round2")
pca_enzyme <- pca_of(E_raw, "enzyme_panel")
cor_round2 <- arm_correlations(Y_raw, "round2")
cor_enzyme <- arm_correlations(E_raw, "enzyme_panel")

for (lab in c("round2", "enzyme_panel")) {
  d <- if (lab == "round2") cor_round2 else cor_enzyme
  p <- if (lab == "round2") pca_round2 else pca_enzyme
  record(paste0("a_", lab), "mean off-diagonal Pearson r between arms", mean(d$pearson_r),
         detail = sprintf("%d pairs, range %.3f to %.3f", nrow(d), min(d$pearson_r), max(d$pearson_r)))
  record(paste0("a_", lab), "variance explained by PC1", p$table$variance_explained[1L],
         detail = paste0("PC2 ", signif(p$table$variance_explained[2L], 3)))
}
cat("\n(a) round-2 arm correlations:\n"); print(cor_round2, row.names = FALSE, digits = 3)
cat(sprintf("    mean off-diagonal r = %.3f; PC1 explains %.1f%% of variance\n",
            mean(cor_round2$pearson_r), 100 * pca_round2$table$variance_explained[1L]))
cat("\n(a) five-enzyme arm correlations:\n"); print(cor_enzyme, row.names = FALSE, digits = 3)
cat(sprintf("    mean off-diagonal r = %.3f; PC1 explains %.1f%% of variance\n\n",
            mean(cor_enzyme$pearson_r), 100 * pca_enzyme$table$variance_explained[1L]))

Y <- list(raw = Y_raw, pc1_residual = residualise_pc1(pca_round2), mean_residual = residualise_mean(Y_raw))
E <- list(raw = E_raw, pc1_residual = residualise_pc1(pca_enzyme), mean_residual = residualise_mean(E_raw))

# ------------------------------------------------------- 3. networks, ULM core
weights_from_sif <- function(sif, genes, value_column) {
  sif <- sif[sif$node1 %in% genes & grepl("[(]", sif$node2), ]
  W <- matrix(0, nrow = length(genes), ncol = NL, dimnames = list(genes, LIPID))
  idx_g <- match(sif$node1, genes)
  idx_l <- match(sif$node2, LIPID)
  keep <- !is.na(idx_l)
  W[cbind(idx_g[keep], idx_l[keep])] <- sif[[value_column]][keep]
  W
}
t13 <- utils::read.csv(P_T13)
# Table S13: 173 genes at threshold 4.4
stopifnot(nrow(t13) > 1L, all(t13$category %in% names(CONTEXT)))
gene_context <- stats::setNames(CONTEXT[t13$category], t13$gene)
W_zonal <- matrix(0, nrow = nrow(t13), ncol = NL, dimnames = list(t13$gene, LIPID))
for (ctx in unique(gene_context)) {
  genes <- names(gene_context)[gene_context == ctx]
  sif <- utils::read.csv(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)))
  W_zonal[genes, ] <- weights_from_sif(sif, genes, "weight")
}
sif_g <- utils::read.csv(P_GLOB)
glob_genes <- sort(unique(sif_g$node1[grepl("[(]", sif_g$node2)]))
W_global <- weights_from_sif(sif_g, glob_genes, "mor")
cat(sprintf("Networks: zonal %d genes, global %d genes\n", nrow(W_zonal), nrow(W_global)))

ulm_scores <- function(W, Ym) {
  n <- ncol(W)
  Wc <- W - rowMeans(W)
  Yc <- Ym - rep(colMeans(Ym), each = nrow(Ym))
  Sxx <- rowSums(Wc * Wc)
  Syy <- colSums(Yc * Yc)
  Sxy <- Wc %*% Yc
  beta <- Sxy / Sxx
  rss <- rep(Syy, each = nrow(W)) - beta * Sxy
  beta / sqrt((rss / (n - 2)) / Sxx)
}
double_centre <- function(S) S - rowMeans(S)[row(S)] - colMeans(S)[col(S)] + mean(S)

# ------------------------------------- 4. reproduction check, raw readout only
check_rows <- list()
S_zonal_raw <- ulm_scores(W_zonal, Y$raw)
S_global_raw <- ulm_scores(W_global, Y$raw)
ref_z <- utils::read.csv(P_ZREF)
ref_z$gene <- names(gene_context)[match(tolower(ref_z$source), tolower(names(gene_context)))]
ok <- !is.na(ref_z$gene)
mine <- S_zonal_raw[cbind(match(ref_z$gene[ok], rownames(S_zonal_raw)),
                          match(unname(KD_GENE[ref_z$condition[ok]]), colnames(S_zonal_raw)))]
check_rows[[1L]] <- data.frame(check = "zonal ULM vs tracked decoupleR", n_compared = sum(ok),
                               max_abs_difference = max(abs(mine - ref_z$score[ok])), stringsAsFactors = FALSE)
ref_g <- utils::read.csv(P_GREF)
ok_g <- ref_g$source %in% rownames(S_global_raw)
mine_g <- S_global_raw[cbind(match(ref_g$source[ok_g], rownames(S_global_raw)),
                             match(unname(KD_GENE[ref_g$condition[ok_g]]), colnames(S_global_raw)))]
check_rows[[2L]] <- data.frame(check = "global ULM vs tracked decoupleR", n_compared = sum(ok_g),
                               max_abs_difference = max(abs(mine_g - ref_g$score[ok_g])), stringsAsFactors = FALSE)
if (max(sapply(check_rows, function(x) x$max_abs_difference)) > 1e-6) {
  stop("This script's ULM does not reproduce the tracked decoupleR scores; refusing to continue.")
}

# -------------------------------------- 5. (b) scores for each of the readouts
score_blocks <- lapply(names(Y), function(readout) {
  Sz <- t(ulm_scores(W_zonal, Y[[readout]]))
  Sg <- t(ulm_scores(W_global, Y[[readout]]))
  S_design <- matrix(NA_real_, 5L, 5L, dimnames = list(unname(KD_GENE), unname(KD_GENE)))
  for (g in unname(KD_GENE)) S_design[, g] <- if (DESIGN[[g]] == "global") Sg[, g] else Sz[, g]
  stopifnot(!anyNA(S_design))
  list(zonal = Sz, global = Sg, design = S_design,
       zonal_resid = double_centre(Sz), global_resid = double_centre(Sg),
       design_resid = double_centre(S_design))
})
names(score_blocks) <- names(Y)

long_scores <- function(field) {
  do.call(rbind, lapply(names(score_blocks), function(readout) {
    S <- score_blocks[[readout]][[field]]
    R <- score_blocks[[readout]][[paste0(field, "_resid")]]
    data.frame(readout = readout, knockdown = rep(rownames(S), ncol(S)),
               network_gene = rep(colnames(S), each = nrow(S)),
               ulm_score = as.vector(S), double_centred_residual = as.vector(R),
               stringsAsFactors = FALSE)
  }))
}

# -------------------------------------------------- 6. (b) permutation null
set.seed(SEED)
own_map <- stats::setNames(unname(KD_GENE), unname(KD_GENE))  # gene -> knockdown column
perm_decision <- function(readout) {
  Ym <- Y[[readout]]
  genes <- unname(KD_GENE)
  observed <- vapply(genes, function(g) {
    field <- if (DESIGN[[g]] == "global") "global_resid" else "zonal_resid"
    score_blocks[[readout]][[field]][g, g]
  }, numeric(1L))
  null <- matrix(NA_real_, NPERM, length(genes), dimnames = list(NULL, genes))
  for (i in seq_len(NPERM)) {
    idx <- sample.int(NL)
    Yp <- Ym[idx, , drop = FALSE]
    rownames(Yp) <- rownames(Ym)
    Rz <- double_centre(t(ulm_scores(W_zonal, Yp)))
    Rg <- double_centre(t(ulm_scores(W_global, Yp)))
    null[i, ] <- vapply(genes, function(g) if (DESIGN[[g]] == "global") Rg[g, g] else Rz[g, g], numeric(1L))
  }
  one_sided <- (1 + colSums(null <= rep(observed, each = NPERM))) / (NPERM + 1)
  two_sided <- (1 + colSums(abs(null) >= rep(abs(observed), each = NPERM))) / (NPERM + 1)
  q <- stats::p.adjust(one_sided, "BH")
  data.frame(readout = readout, gene = genes,
             nominating_figure = unname(DESIGN_FIGURE[DESIGN[genes]]),
             network = unname(DESIGN[genes]),
             own_gene_ulm = vapply(genes, function(g) {
               field <- if (DESIGN[[g]] == "global") "global" else "zonal"
               score_blocks[[readout]][[field]][g, g]
             }, numeric(1L)),
             own_gene_residual = observed,
             null_sd = apply(null, 2L, stats::sd),
             z_vs_null = (observed - colMeans(null)) / apply(null, 2L, stats::sd),
             perm_p_one_sided_negative = one_sided, perm_p_two_sided = two_sided,
             BH_q_one_sided = q, gene_specific_by_rule = q < 0.05,
             n_permutations = NPERM, stringsAsFactors = FALSE)
}
cat(sprintf("Permutation null: %d draws x %d readouts\n", NPERM, length(Y)))
decision <- do.call(rbind, lapply(names(Y), perm_decision))
rownames(decision) <- NULL
survives <- decision$gene_specific_by_rule[decision$readout == "raw"]
names(survives) <- decision$gene[decision$readout == "raw"]
for (readout in setdiff(names(Y), "raw")) {
  sel <- decision$readout == readout
  decision$survives_correction[sel] <- ifelse(survives[decision$gene[sel]],
                                              decision$gene_specific_by_rule[sel], NA)
}
decision$survives_correction[decision$readout == "raw"] <- NA

cat("\n(b) own-gene specificity by readout:\n")
print(decision[, c("readout", "gene", "network", "own_gene_ulm", "own_gene_residual",
                   "perm_p_one_sided_negative", "BH_q_one_sided", "gene_specific_by_rule")],
      row.names = FALSE, digits = 4)

for (i in seq_len(nrow(decision))) {
  record(paste0("b_", decision$readout[i]), paste0(decision$gene[i], " own-gene ULM"),
         decision$own_gene_ulm[i], detail = sprintf("residual %.3f, BH q %.4g, specific %s",
           decision$own_gene_residual[i], decision$BH_q_one_sided[i], decision$gene_specific_by_rule[i]))
}

# ------------------------------------- 7. (c) prespecified tests per readout
source("scripts/core/validation_enzyme_kd.R", local = TRUE)
chains <- ekd_chains(EKD_LIPID)
tests_for <- function(readout) {
  M <- E[[readout]]
  effects <- do.call(rbind, lapply(colnames(M), function(arm) data.frame(
    lipid = rownames(M), sirna = arm, t = M[, arm], t_unblocked = M[, arm], stringsAsFactors = FALSE)))
  out <- ekd_tests(effects, chains)
  out <- out[out$model == "primary_blocked", ]
  out$model <- NULL
  out$set_members <- NULL
  out$readout <- readout
  out
}
tests <- do.call(rbind, lapply(names(E), tests_for))
rownames(tests) <- NULL

published <- utils::read.csv(P_EREF)
published <- published[published$model == "primary_blocked", ]
key <- function(d) paste(d$sirna, d$test_target, d$test, sep = " | ")
raw_tests <- tests[tests$readout == "raw", ]
m <- match(key(raw_tests), key(published))
stopifnot(!anyNA(m))
check_rows[[3L]] <- data.frame(
  check = "prespecified chain tests, raw t vs tracked", n_compared = nrow(raw_tests),
  max_abs_difference = max(abs(log10(raw_tests$p_ranksum) - log10(published$p_ranksum[m]))),
  stringsAsFactors = FALSE)
if (check_rows[[3L]]$max_abs_difference > 1e-8) {
  stop("The raw prespecified tests do not reproduce the tracked p values; refusing to continue.")
}

tests$direction_set_below_reference <- tests$median_t_set < tests$median_t_reference
raw_direction <- stats::setNames(raw_tests$median_t_set < raw_tests$median_t_reference, key(raw_tests))
tests$same_direction_as_raw <- tests$direction_set_below_reference == raw_direction[key(tests)]
tests$survives <- tests$p_ranksum < 0.05 & tests$same_direction_as_raw
tests$survives[tests$readout == "raw"] <- NA

cat("\n(c) prespecified set tests, the four prespecified pairs:\n")
pre <- tests[tests$prespecified, c("readout", "sirna", "test", "n_set", "n_reference",
                                   "median_t_set", "median_t_reference", "p_ranksum", "survives")]
pre$test <- substr(pre$test, 1L, 44L)
print(pre[order(pre$sirna, pre$test, pre$readout), ], row.names = FALSE, digits = 4)

for (i in which(tests$prespecified)) {
  record(paste0("c_", tests$readout[i]), paste0(tests$sirna[i], ": ", tests$test[i]),
         tests$p_ranksum[i], detail = sprintf("median set %.3f vs reference %.3f, survives %s",
           tests$median_t_set[i], tests$median_t_reference[i], tests$survives[i]))
}

reproduction <- do.call(rbind, check_rows)
print(reproduction, row.names = FALSE)

# ------------------------------------------------------------------ 8. figures
msp <- function(size = 7) {
  ggplot2::theme_classic(base_size = size, base_family = "Arial") +
    ggplot2::theme(axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      legend.key.size = grid::unit(3, "mm"),
      plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"),
      plot.title = ggplot2::element_text(size = size, face = "plain"))
}
heat_frame <- function(M, label) {
  data.frame(matrix = label, arm_1 = rep(colnames(M), ncol(M)),
             arm_2 = rep(colnames(M), each = ncol(M)), r = as.vector(stats::cor(M)),
             stringsAsFactors = FALSE)
}
hf <- rbind(heat_frame(Y_raw, sprintf("Round 2 (%d lipids)", nrow(Y_raw))),
            heat_frame(E_raw, sprintf("Five-enzyme panel (%d lipids)", nrow(E_raw))))
p_a <- ggplot2::ggplot(hf, ggplot2::aes(arm_1, arm_2, fill = r)) +
  ggplot2::geom_tile(colour = "white", linewidth = .3) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r)), size = 2, colour = "grey15") +
  ggplot2::facet_wrap(~ matrix, scales = "free") +
  ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                limits = c(-1, 1), name = "Pearson r") +
  ggplot2::labs(x = NULL, y = NULL, title = "Shared structure between knockdown arms (limma t across lipids)") +
  msp(7) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                          axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
ggplot2::ggsave(file.path(OUT, "Task2_shared_structure.pdf"), p_a, width = 174, height = 72,
                units = "mm", device = grDevices::cairo_pdf)

decision$readout_label <- factor(unname(READOUTS[decision$readout]), levels = unname(READOUTS))
p_b <- ggplot2::ggplot(decision, ggplot2::aes(x = readout_label, y = own_gene_residual,
                                              group = gene, colour = gene)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = .25) +
  ggplot2::geom_line(linewidth = .4) +
  ggplot2::geom_point(ggplot2::aes(shape = gene_specific_by_rule), size = 1.6) +
  ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "BH q < 0.05") +
  ggplot2::labs(x = NULL, y = "Own-gene double-centred ULM residual", colour = NULL,
                title = "Task 2b: own-gene specificity before and after removing the shared response") +
  msp(7)
ggplot2::ggsave(file.path(OUT, "Task2_ulm_raw_vs_residual.pdf"), p_b, width = 120, height = 72,
                units = "mm", device = grDevices::cairo_pdf)

pre_plot <- tests[tests$prespecified, ]
pre_plot$readout_label <- factor(unname(READOUTS[pre_plot$readout]), levels = unname(READOUTS))
pre_plot$label <- paste0(pre_plot$sirna, ": ", sub(" vs .*", "", pre_plot$test))
p_c <- ggplot2::ggplot(pre_plot, ggplot2::aes(x = readout_label, y = -log10(p_ranksum), group = label, colour = label)) +
  ggplot2::geom_hline(yintercept = -log10(.05), linetype = "dashed", colour = "grey60", linewidth = .25) +
  ggplot2::geom_line(linewidth = .4) + ggplot2::geom_point(size = 1.6) +
  ggplot2::labs(x = NULL, y = expression(-log[10]~"rank-sum p"), colour = NULL,
                title = "Task 2c: prespecified set tests of the five-enzyme panel") +
  msp(7)
ggplot2::ggsave(file.path(OUT, "Task2_prespecified_tests.pdf"), p_c, width = 150, height = 72,
                units = "mm", device = grDevices::cairo_pdf)

# ------------------------------------------------------------------ 9. outputs
w <- function(d, name) utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
w(do.call(rbind, inventory), "input_inventory.csv")
w(reproduction, "reproduction_check.csv")
w(cor_round2, "round2_arm_correlations.csv")
w(pca_round2$table, "round2_pca.csv")
w(cor_enzyme, "enzyme_arm_correlations.csv")
w(pca_enzyme$table, "enzyme_pca.csv")
w(long_scores("global"), "scores_global_long.csv")
w(long_scores("zonal"), "scores_zonal_long.csv")
w(do.call(rbind, lapply(names(score_blocks), function(r) {
  S <- score_blocks[[r]]$design; R <- score_blocks[[r]]$design_resid
  data.frame(readout = r, knockdown = rep(rownames(S), ncol(S)),
             network_gene = rep(colnames(S), each = nrow(S)),
             nominating_figure = rep(unname(DESIGN_FIGURE[DESIGN[colnames(S)]]), each = nrow(S)),
             ulm_score = as.vector(S), double_centred_residual = as.vector(R), stringsAsFactors = FALSE)
})), "scores_5x5_design.csv")
w(decision[, setdiff(names(decision), "readout_label")], "own_gene_specificity_readouts.csv")
w(tests, "prespecified_tests_readouts.csv")
w(do.call(rbind, stats_rows), "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("\nWrote Task 2 outputs to ", OUT, "\n", sep = "")
