#!/usr/bin/env Rscript
# Revision control, Task 1: knockdown x network cross-scoring (specificity).
#
# The manuscript concedes that the Mtmr11 lipid response is not unique to the
# MTMR11 network. This script quantifies that concession: it scores every one of
# the five round-2 knockdowns against every in vivo gene-lipid set the paper
# defines, double-centres the resulting matrix to remove "this knockdown moves a
# lot of lipids" and "this network is easy to move", and asks whether what is
# left on the diagonal is bigger than the off-diagonal of the same row.
#
# Run from the repository root:
#   Rscript scripts/workflows/35_knockdown_network_cross_scoring.R \
#     [--output=results/revision_controls/task01_knockdown_cross_scoring] \
#     [--permutations=10000] [--seed=20261219]
#
# PRESPECIFIED PLAN (fixed before any result was printed; see REPORT.md)
#
# 1. ULM definition. The paper's score is decoupleR::run_ulm with .mor set to
#    the in vivo gene-lipid Pearson r, run on the 661-lipid knockdown limma t
#    matrix (scripts/core/validation_fig3fg.R, scripts/core/validation_global.R).
#    decoupleR fits the readout on the weight vector over ALL features of the
#    matrix, with weight 0 for lipids outside the set; the score is the slope's
#    t value. This script reimplements that with closed-form OLS so that 10,000
#    permutations are affordable, and verifies the reimplementation against the
#    two tracked decoupleR outputs before using it (max |difference| must be
#    below 1e-6 or the run aborts).
#
# 2. Two networks, because no single one holds all five knockdown genes.
#    Zonal: the 173 sex-polarised zonation-biased genes, each with its complete
#      1,251-lipid correlation vector in its own gonad x zone context network
#      (the context the paper itself scores it in). Holds Cyp2b9, Mtmr11,
#      Sult3a1 -- not Cyp2c38 or Cyp2d9.
#    Global: the Figure 3 hepatocyte gene-lipid network, 769 genes x 827 lipids.
#      Holds Cyp2b9, Cyp2c38, Cyp2d9 -- not Mtmr11 or Sult3a1.
#    Each network is analysed separately end to end. The 5 x 5 matrices are
#    submatrices of the two full matrices and carry NA where the gene has no set
#    in that network. Six arms have an own-gene set in total.
#
# 3. Double-centring, within each network:
#       S_resid[k, g] = S[k, g] - rowmean(k) - colmean(g) + grandmean
#    Own-gene residual = S_resid at the diagonal cell. z and rank are taken
#    against the off-diagonal entries of that knockdown's own row.
#
# 4. Permutation null. 10,000 draws. Each draw applies ONE permutation of the
#    lipid labels to the whole knockdown t matrix (all five knockdowns share the
#    permutation), which preserves the between-knockdown correlation -- the
#    shared transfection response -- and breaks only the gene-lipid pairing.
#    The full S matrix is recomputed and double-centred inside every draw, so
#    the null is a null for the residual, not for the raw score.
#
# 5. DECISION RULE, FIXED NOW. The direction is one-sided NEGATIVE: the paper's
#    validation claim is that a knockdown reverses its gene's in vivo lipid
#    associations (Figure 3F/3G Cyp2d9 -0.37 and Cyp2c38 -4.27, Figure 5F
#    Mtmr11 -6.79 are all stated as negative scores). A gene-lipid link counts
#    as gene-specific if its own-gene residual has one-sided permutation
#    p < 0.05 after Benjamini-Hochberg across the six arms tested. Two-sided p
#    is reported alongside but is not the criterion.
#
# 6. Every negative is reported in full: all 5 x 173 and 5 x 769 scores are
#    written out, and every arm appears in the decision table whatever its
#    outcome.
#
# Outputs, in --output:
#   reproduction_check.csv          this script's ULM against tracked decoupleR
#   scores_zonal_long.csv           5 x 173, long, raw and double-centred
#   scores_zonal_wide.csv           5 x 173, knockdowns as rows
#   scores_global_long.csv          5 x 769, long, raw and double-centred
#   scores_global_wide.csv          5 x 769, knockdowns as rows
#   scores_5x5_zonal.csv            5 x 5 submatrix, raw and residual
#   scores_5x5_global.csv           5 x 5 submatrix, raw and residual
#   own_gene_specificity.csv        the decision table (headline)
#   all_statistics.csv              one tidy row per statistic reported
#   Task1_cross_scoring_heatmap.pdf heatmaps of both residual matrices
#   Task1_5x5_heatmaps.pdf          the two 5 x 5 blocks
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task01_knockdown_cross_scoring")
NPERM <- as.integer(opt("permutations", "10000"))
SEED <- as.integer(opt("seed", "20261219"))
stopifnot(is.finite(NPERM), NPERM >= 100L, is.finite(SEED))

KD <- c("cyp2b9", "cyp2c38", "cyp2d9", "mtmr11", "sult3a1")
KD_GENE <- c(cyp2b9 = "Cyp2b9", cyp2c38 = "Cyp2c38", cyp2d9 = "Cyp2d9",
             mtmr11 = "Mtmr11", sult3a1 = "Sult3a1")

P_KD   <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv"
P_GLOB <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv"
P_ZDIR <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"
P_T13  <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv"
P_ZREF <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv"
P_GREF <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv"

CONTEXT <- c("Ovaries pericentral" = "ova_central", "Ovaries periportal" = "Ovaries_portal",
             "Testes pericentral" = "testes_central", "Testes periportal" = "testes_portal")

# ---------------------------------------------------------------- 0. inventory
inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size)
  path
}
need(P_KD, "knockdown lipid limma t (661 lipids x 5 knockdowns)")
need(P_GLOB, "Figure 3 global gene-lipid network (in vivo Pearson r)")
need(P_T13, "the 173 sex-polarised zonation-biased genes and their contexts")
need(P_ZREF, "tracked decoupleR zonal ULM scores, for the reproduction check")
need(P_GREF, "tracked decoupleR global ULM scores, for the reproduction check")
for (ctx in CONTEXT) need(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)),
                          sprintf("zonal gene-lipid network, %s", ctx))

t_table <- utils::read.csv(P_KD, check.names = FALSE)
stopifnot(!anyDuplicated(t_table$ID), all(KD %in% names(t_table)))
LIPID <- t_table$ID
Y <- as.matrix(t_table[, KD, drop = FALSE])
rownames(Y) <- LIPID
NL <- nrow(Y)

cat(sprintf("Knockdown t matrix: %d lipids x %d knockdowns\n", NL, ncol(Y)))

# ------------------------------------------------- 1. weight matrices per net
# W[g, l] = in vivo Pearson r of gene g with lipid l, 0 where the set omits it.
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
stopifnot(nrow(t13) == 173L, all(t13$category %in% names(CONTEXT)))
gene_context <- stats::setNames(CONTEXT[t13$category], t13$gene)

W_zonal <- matrix(0, nrow = nrow(t13), ncol = NL, dimnames = list(t13$gene, LIPID))
n_set_zonal <- integer(nrow(t13)); names(n_set_zonal) <- t13$gene
for (ctx in unique(gene_context)) {
  genes <- names(gene_context)[gene_context == ctx]
  sif <- utils::read.csv(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)))
  block <- weights_from_sif(sif, genes, "weight")
  W_zonal[genes, ] <- block
  n_set_zonal[genes] <- rowSums(block != 0)
}

sif_g <- utils::read.csv(P_GLOB)
glob_genes <- sort(unique(sif_g$node1[grepl("[(]", sif_g$node2)]))
W_global <- weights_from_sif(sif_g, glob_genes, "mor")
n_set_global <- rowSums(W_global != 0)
cat(sprintf("Zonal network: %d genes (contexts %s); global network: %d genes\n",
            nrow(W_zonal), paste(sort(unique(gene_context)), collapse = ", "), nrow(W_global)))

# ------------------------------------------------------------- 2. the ULM core
# decoupleR's ULM score is the t value of the slope of lm(readout ~ weights)
# over every feature of the matrix. Closed form, vectorised over genes and
# knockdowns: S[g, k] = beta / SE(beta).
ulm_scores <- function(W, Y) {
  n <- ncol(W)
  Wc <- W - rowMeans(W)
  Yc <- Y - rep(colMeans(Y), each = nrow(Y))
  Sxx <- rowSums(Wc * Wc)
  Syy <- colSums(Yc * Yc)
  Sxy <- Wc %*% Yc
  beta <- Sxy / Sxx
  rss <- rep(Syy, each = nrow(W)) - beta * Sxy
  se <- sqrt((rss / (n - 2)) / Sxx)
  beta / se
}
ulm_p <- function(S, n) 2 * stats::pt(abs(S), df = n - 2, lower.tail = FALSE)

S_zonal <- ulm_scores(W_zonal, Y)
S_global <- ulm_scores(W_global, Y)

# ------------------------------------------- 3. reproduction against decoupleR
check_rows <- list()
ref_z <- utils::read.csv(P_ZREF)
ref_z$gene <- names(gene_context)[match(tolower(ref_z$source), tolower(names(gene_context)))]
ok <- !is.na(ref_z$gene)
mine <- S_zonal[cbind(match(ref_z$gene[ok], rownames(S_zonal)),
                      match(ref_z$condition[ok], colnames(S_zonal)))]
check_rows[[1L]] <- data.frame(network = "zonal", n_compared = sum(ok),
                               max_abs_difference = max(abs(mine - ref_z$score[ok])))
ref_g <- utils::read.csv(P_GREF)
ok_g <- ref_g$source %in% rownames(S_global)
mine_g <- S_global[cbind(match(ref_g$source[ok_g], rownames(S_global)),
                         match(ref_g$condition[ok_g], colnames(S_global)))]
check_rows[[2L]] <- data.frame(network = "global", n_compared = sum(ok_g),
                               max_abs_difference = max(abs(mine_g - ref_g$score[ok_g])))
reproduction <- do.call(rbind, check_rows)
print(reproduction, row.names = FALSE)
if (max(reproduction$max_abs_difference) > 1e-6) {
  stop("This script's ULM does not reproduce the tracked decoupleR scores; refusing to continue.")
}

# -------------------------------------------------------- 4. double-centring
double_centre <- function(S) {
  S - rowMeans(S)[row(S)] - colMeans(S)[col(S)] + mean(S)
}
# S is genes x knockdowns here; transpose so rows are knockdowns, as reported.
R_zonal <- t(double_centre(S_zonal))
R_global <- t(double_centre(S_global))
Sz <- t(S_zonal); Sg <- t(S_global)

own_gene <- function(S_t) {
  g <- intersect(unname(KD_GENE), colnames(S_t))
  stats::setNames(names(KD_GENE)[match(g, KD_GENE)], g)
}
own_z <- own_gene(Sz)   # gene -> knockdown, zonal
own_g <- own_gene(Sg)   # gene -> knockdown, global
cat("Own-gene sets available -- zonal: ", paste(names(own_z), collapse = ", "),
    "; global: ", paste(names(own_g), collapse = ", "), "\n", sep = "")

# ------------------------------------------------------- 5. permutation null
set.seed(SEED)
perm_null <- function(W, own_map, nperm) {
  genes <- names(own_map); kds <- unname(own_map)
  null <- matrix(NA_real_, nrow = nperm, ncol = length(genes),
                 dimnames = list(NULL, genes))
  for (i in seq_len(nperm)) {
    Yp <- Y[sample.int(NL), , drop = FALSE]      # one lipid relabelling, shared by all knockdowns
    Rp <- t(double_centre(ulm_scores(W, Yp)))
    null[i, ] <- Rp[cbind(match(kds, rownames(Rp)), match(genes, colnames(Rp)))]
  }
  null
}
cat(sprintf("Permutations: %d draws per network (seed %d)\n", NPERM, SEED))
null_z <- perm_null(W_zonal, own_z, NPERM)
null_g <- perm_null(W_global, own_g, NPERM)

# ------------------------------------------------------- 6. decision table
arm_row <- function(network, S_t, R_t, null, own_map, n_set, context_of) {
  do.call(rbind, lapply(names(own_map), function(gene) {
    kd <- own_map[[gene]]
    own_raw <- S_t[kd, gene]; own_res <- R_t[kd, gene]
    off <- R_t[kd, setdiff(colnames(R_t), gene)]
    nd <- null[, gene]
    data.frame(
      network = network, knockdown = KD_GENE[[kd]], own_gene = gene,
      context = context_of(gene), n_lipids_in_set = unname(n_set[gene]),
      n_genes_in_network = ncol(R_t),
      own_ULM_raw = own_raw,
      own_ULM_nominal_p = ulm_p(own_raw, NL),
      own_residual = own_res,
      offdiag_mean = mean(off), offdiag_sd = stats::sd(off),
      z_vs_offdiagonal = (own_res - mean(off)) / stats::sd(off),
      rank_in_row_most_negative_first = sum(R_t[kd, ] <= own_res),
      n_more_negative_than_own = sum(off < own_res),
      perm_p_one_sided_negative = (sum(nd <= own_res) + 1) / (length(nd) + 1),
      perm_p_two_sided = (sum(abs(nd) >= abs(own_res)) + 1) / (length(nd) + 1),
      perm_null_mean = mean(nd), perm_null_sd = stats::sd(nd),
      n_permutations = length(nd),
      stringsAsFactors = FALSE)
  }))
}
decision <- rbind(
  arm_row("zonal (173 sex-polarised zonation genes)", Sz, R_zonal, null_z, own_z,
          n_set_zonal, function(g) unname(gene_context[g])),
  arm_row("global (769-gene Figure 3 network)", Sg, R_global, null_g, own_g,
          n_set_global, function(g) "global"))
decision$BH_q_one_sided <- stats::p.adjust(decision$perm_p_one_sided_negative, "BH")
decision$gene_specific_by_rule <- decision$BH_q_one_sided < 0.05
decision <- decision[order(decision$network, decision$own_gene), ]

# ----------------------------------------------------------------- 7. outputs
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) utils::write.csv(x, file.path(OUT, f), row.names = FALSE)

w(do.call(rbind, inventory), "input_inventory.csv")
w(reproduction, "reproduction_check.csv")

long <- function(S_t, R_t, network, n_set, context_of) {
  g <- colnames(S_t)
  data.frame(network = network,
             knockdown = rep(KD_GENE[rownames(S_t)], times = length(g)),
             gene_set = rep(g, each = nrow(S_t)),
             context = rep(context_of(g), each = nrow(S_t)),
             n_lipids_in_set = rep(unname(n_set[g]), each = nrow(S_t)),
             ULM_score = as.vector(S_t),
             nominal_p = as.vector(ulm_p(S_t, NL)),
             ULM_double_centred = as.vector(R_t),
             is_own_gene = as.vector(outer(KD_GENE[rownames(S_t)], g, "==")),
             stringsAsFactors = FALSE)
}
lz <- long(Sz, R_zonal, "zonal", n_set_zonal, function(g) unname(gene_context[g]))
lg <- long(Sg, R_global, "global", n_set_global, function(g) rep("global", length(g)))
w(lz, "scores_zonal_long.csv")
w(lg, "scores_global_long.csv")
wide <- function(S_t, f) {
  d <- data.frame(knockdown = KD_GENE[rownames(S_t)], S_t, check.names = FALSE)
  utils::write.csv(d, file.path(OUT, f), row.names = FALSE)
}
wide(Sz, "scores_zonal_wide.csv"); wide(Sg, "scores_global_wide.csv")
wide(R_zonal, "scores_zonal_wide_double_centred.csv")
wide(R_global, "scores_global_wide_double_centred.csv")

five <- function(S_t, R_t, network) {
  g <- unname(KD_GENE)
  have <- g %in% colnames(S_t)
  raw <- res <- matrix(NA_real_, 5L, 5L, dimnames = list(KD_GENE[rownames(S_t)], g))
  raw[, have] <- S_t[, g[have], drop = FALSE]
  res[, have] <- R_t[, g[have], drop = FALSE]
  rbind(data.frame(network = network, quantity = "ULM score", knockdown = rownames(raw), raw, check.names = FALSE),
        data.frame(network = network, quantity = "double-centred", knockdown = rownames(res), res, check.names = FALSE))
}
w(five(Sz, R_zonal, "zonal"), "scores_5x5_zonal.csv")
w(five(Sg, R_global, "global"), "scores_5x5_global.csv")
w(decision, "own_gene_specificity.csv")

tidy <- rbind(
  data.frame(task = "1", network = decision$network, arm = decision$knockdown,
             statistic = "own-gene ULM score", value = decision$own_ULM_raw,
             p_or_q = decision$own_ULM_nominal_p, note = "nominal ULM p"),
  data.frame(task = "1", network = decision$network, arm = decision$knockdown,
             statistic = "own-gene double-centred residual", value = decision$own_residual,
             p_or_q = decision$perm_p_one_sided_negative, note = "one-sided permutation p"),
  data.frame(task = "1", network = decision$network, arm = decision$knockdown,
             statistic = "z of own-gene residual vs off-diagonal of its row",
             value = decision$z_vs_offdiagonal, p_or_q = decision$BH_q_one_sided,
             note = "BH across the six arms tested"))
w(tidy, "all_statistics.csv")

# ------------------------------------------------------------------ 8. figures
source("scripts/config/plotting_themes.R", local = TRUE)
msp <- function(size = 8) {
  ggplot2::theme_classic(base_size = size, base_family = "Arial") +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"),
      axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      legend.key.size = grid::unit(3, "mm"),
      plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"))
}
heat <- function(long_df, title, order_by_context) {
  d <- long_df
  ord <- if (order_by_context) {
    o <- order(d$context[!duplicated(d$gene_set)], tapply(d$ULM_double_centred, d$gene_set, min)[unique(d$gene_set)])
    unique(d$gene_set)[o]
  } else {
    names(sort(tapply(d$ULM_double_centred, d$gene_set, min)))
  }
  d$gene_set <- factor(d$gene_set, levels = ord)
  d$knockdown <- factor(d$knockdown, levels = unname(KD_GENE))
  lim <- max(abs(d$ULM_double_centred))
  own <- d[d$is_own_gene, ]
  p <- ggplot2::ggplot(d, ggplot2::aes(gene_set, knockdown, fill = ULM_double_centred)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_gradient2(low = "#4173d8", mid = "white", high = "#e54141",
      midpoint = 0, limits = c(-lim, lim), name = "ULM, double-centred") +
    ggplot2::labs(title = title, x = "In vivo gene-lipid set", y = "Knockdown") +
    msp() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   legend.position = "bottom")
  if (nrow(own)) {
    p <- p + ggplot2::geom_tile(data = own, fill = NA, colour = "black", linewidth = .4) +
      ggrepel::geom_text_repel(data = own, ggplot2::aes(label = gene_set),
        inherit.aes = TRUE, colour = "black", size = 6, size.unit = "pt",
        min.segment.length = 0, segment.size = .2, nudge_y = .6, seed = 1)
  }
  p
}
pdf_ok <- requireNamespace("ggrepel", quietly = TRUE)
if (!pdf_ok) cat("NOTE: ggrepel missing; own-gene labels omitted from the heatmaps.\n")
ph <- patchwork::wrap_plots(
  heat(lz, sprintf("Zonal networks: %d knockdowns x %d sex-polarised zonation genes", nrow(Sz), ncol(Sz)), TRUE),
  heat(lg, sprintf("Global network: %d knockdowns x %d genes", nrow(Sg), ncol(Sg)), FALSE),
  ncol = 1)
ggplot2::ggsave(file.path(OUT, "Task1_cross_scoring_heatmap.pdf"), ph,
                width = 7.2, height = 5.0, device = cairo_pdf, bg = "white")

five_long <- function(S_t, R_t, network) {
  g <- intersect(unname(KD_GENE), colnames(R_t))
  d <- expand.grid(knockdown = KD_GENE[rownames(R_t)], gene_set = g, stringsAsFactors = FALSE)
  d$value <- R_t[cbind(match(d$knockdown, KD_GENE[rownames(R_t)]), match(d$gene_set, colnames(R_t)))]
  d$raw <- S_t[cbind(match(d$knockdown, KD_GENE[rownames(S_t)]), match(d$gene_set, colnames(S_t)))]
  d$network <- network
  d
}
f5 <- rbind(five_long(Sz, R_zonal, "Zonal (own context)"), five_long(Sg, R_global, "Global network"))
f5$knockdown <- factor(f5$knockdown, levels = unname(KD_GENE))
lim5 <- max(abs(f5$value))
p5 <- ggplot2::ggplot(f5, ggplot2::aes(gene_set, knockdown, fill = value)) +
  ggplot2::geom_tile(colour = "white", linewidth = .4) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", raw)), size = 6, size.unit = "pt") +
  ggplot2::facet_wrap(~ network, scales = "free_x") +
  ggplot2::scale_fill_gradient2(low = "#4173d8", mid = "white", high = "#e54141",
    midpoint = 0, limits = c(-lim5, lim5), name = "ULM, double-centred") +
  ggplot2::labs(x = "In vivo gene-lipid set", y = "Knockdown",
                title = "Cell labels are raw ULM scores; fill is the double-centred residual") +
  msp() + ggplot2::theme(legend.position = "bottom",
                         axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
ggplot2::ggsave(file.path(OUT, "Task1_5x5_heatmaps.pdf"), p5,
                width = 6.6, height = 3.4, device = cairo_pdf, bg = "white")

writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))

cat("\n--- 5 x 5, zonal (rows knockdown, cols gene set; raw ULM) ---\n")
print(round(Sz[, intersect(unname(KD_GENE), colnames(Sz)), drop = FALSE], 3))
cat("\n--- 5 x 5, global ---\n")
print(round(Sg[, intersect(unname(KD_GENE), colnames(Sg)), drop = FALSE], 3))
cat("\n--- own-gene specificity ---\n")
print(decision[, c("network", "knockdown", "context", "n_lipids_in_set", "own_ULM_raw",
                   "own_residual", "z_vs_offdiagonal", "rank_in_row_most_negative_first",
                   "perm_p_one_sided_negative", "BH_q_one_sided", "gene_specific_by_rule")],
      row.names = FALSE, digits = 4)
cat("\nWritten to ", OUT, "\n", sep = "")
