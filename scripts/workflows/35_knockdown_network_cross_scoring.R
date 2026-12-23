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
# NOTE, 23 December 2026: the plan below keeps the lipid and gene counts it was fixed with (19-20 December).
# After the lipid re-run of 22 December the round-2 matrix has 554 lipids, the five-enzyme panel 744, and the
# global network 766 genes x 706 lipids. The rules did not change.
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
# 2. Two networks, because the round-2 experiment was designed to follow up BOTH
#    the Figure 3 network and the Figure 5 network. The split is the design, not
#    a gap: docs/workflow_plans/07_validation_experiments.md records it as
#    "Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive candidates are
#    Sult3a1/Mtmr11 when available."
#    Global (Figure 3): hepatocyte gene-lipid network, 769 genes x 827 lipids.
#      Design network for Cyp2b9, Cyp2c38 and Cyp2d9.
#    Zonal (Figure 5): the 173 sex-polarised zonation-biased genes, each with its
#      complete 1,251-lipid correlation vector in its own gonad x zone context.
#      Design network for Mtmr11 and Sult3a1.
#    Each knockdown is scored against EVERY gene set in BOTH networks, so the
#    5 x 5 design matrix -- each column taken from that gene's design network --
#    has a complete diagonal. Cyp2b9 also has a zonal set; that arm is reported
#    as off-design and is not the arm of record.
#
# 3. Double-centring:
#       S_resid[k, g] = S[k, g] - rowmean(k) - colmean(g) + grandmean
#    applied twice, for two different questions.
#    (i) Within the 5 x 5 design matrix, which is what the task asks to print.
#        With only four off-diagonal entries per row this is a description, not
#        a test.
#    (ii) Within each gene's design network background (769 or 173 columns),
#        which is where z, rank and the permutation p come from. Own-gene
#        residual = the diagonal cell of that background matrix.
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
#    p < 0.05 after Benjamini-Hochberg across the FIVE DESIGN ARMS. The
#    off-design Cyp2b9 zonal arm is reported but excluded from the BH family,
#    because adding an arm the experiment was not designed around would change
#    the other five genes' q values. Two-sided p is reported alongside but is
#    not the criterion.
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

# The round-2 design. docs/workflow_plans/07_validation_experiments.md:
# "Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive candidates are
# Sult3a1/Mtmr11 when available." Each gene's set is taken from the network that
# nominated it; that is what makes the 5 x 5 diagonal complete.
DESIGN <- c(Cyp2b9 = "global", Cyp2c38 = "global", Cyp2d9 = "global",
            Mtmr11 = "zonal", Sult3a1 = "zonal")
DESIGN_FIGURE <- c(global = "Figure 3", zonal = "Figure 5")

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
need(P_KD, "knockdown lipid limma t (lipids x 5 knockdowns)")
need(P_GLOB, "Figure 3 global gene-lipid network (in vivo Pearson r)")
need(P_T13, "the Table S13 sex-polarised zonation-biased genes and their contexts")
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
# Table S13: 173 genes at threshold 4.4
stopifnot(nrow(t13) > 1L, all(t13$category %in% names(CONTEXT)))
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
stopifnot(all(names(DESIGN)[DESIGN == "global"] %in% names(own_g)),
          all(names(DESIGN)[DESIGN == "zonal"] %in% names(own_z)))

# ----------------------------- 5a. the 5 x 5 design matrix, complete diagonal
# Column g is taken from the network that nominated g, so every knockdown is
# scored against every round-2 gene's own in vivo set.
GENES5 <- unname(KD_GENE)
S_design <- matrix(NA_real_, 5L, 5L, dimnames = list(GENES5, GENES5))
for (g in GENES5) {
  S_design[, g] <- if (DESIGN[[g]] == "global") Sg[KD, g] else Sz[KD, g]
}
R_design5 <- double_centre(S_design)     # double-centred within the 5 x 5 itself
stopifnot(!anyNA(S_design))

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
    net_key <- if (startsWith(network, "zonal")) "zonal" else "global"
    data.frame(
      network = network, knockdown = KD_GENE[[kd]], own_gene = gene,
      design_network = DESIGN[[gene]],
      nominated_by = unname(DESIGN_FIGURE[[DESIGN[[gene]]]]),
      arm_of_record = DESIGN[[gene]] == net_key,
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
  arm_row(sprintf("zonal (%d sex-polarised zonation genes)", nrow(t13)), Sz, R_zonal, null_z, own_z,
          n_set_zonal, function(g) unname(gene_context[g])),
  arm_row(sprintf("global (%d-gene Figure 3 network)", ncol(Sg)), Sg, R_global, null_g, own_g,
          n_set_global, function(g) "global"))
# BH over the five design arms only; the off-design arm is reported but is not
# allowed to move the other genes' q values.
rec <- decision$arm_of_record
stopifnot(sum(rec) == 5L, sum(!rec) == 1L)
decision$BH_q_one_sided <- NA_real_
decision$BH_q_one_sided[rec] <- stats::p.adjust(decision$perm_p_one_sided_negative[rec], "BH")
decision$gene_specific_by_rule <- ifelse(rec, decision$BH_q_one_sided < 0.05, NA)
decision <- decision[order(!decision$arm_of_record, decision$design_network, decision$own_gene), ]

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
w(rbind(
  data.frame(quantity = "ULM score", knockdown = rownames(S_design), S_design, check.names = FALSE),
  data.frame(quantity = "double-centred within the 5 x 5", knockdown = rownames(R_design5), R_design5, check.names = FALSE),
  data.frame(quantity = "set taken from", knockdown = "-",
             as.data.frame(t(setNames(paste0(DESIGN_FIGURE[DESIGN[GENES5]], " (", DESIGN[GENES5], ")"), GENES5)),
                           check.names = FALSE), check.names = FALSE)),
  "scores_5x5_design.csv")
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

d5 <- expand.grid(knockdown = GENES5, gene_set = GENES5, stringsAsFactors = FALSE)
d5$raw <- S_design[cbind(match(d5$knockdown, rownames(S_design)), match(d5$gene_set, colnames(S_design)))]
d5$value <- R_design5[cbind(match(d5$knockdown, rownames(R_design5)), match(d5$gene_set, colnames(R_design5)))]
d5$knockdown <- factor(d5$knockdown, levels = rev(GENES5))
d5$gene_set <- factor(d5$gene_set, levels = GENES5)
d5$own <- as.character(d5$knockdown) == as.character(d5$gene_set)
lim_d <- max(abs(d5$value))
p_design <- ggplot2::ggplot(d5, ggplot2::aes(gene_set, knockdown, fill = value)) +
  ggplot2::geom_tile(colour = "white", linewidth = .4) +
  ggplot2::geom_tile(data = d5[d5$own, ], fill = NA, colour = "black", linewidth = .6) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", raw)), size = 7, size.unit = "pt") +
  ggplot2::scale_fill_gradient2(low = "#4173d8", mid = "white", high = "#e54141",
    midpoint = 0, limits = c(-lim_d, lim_d), name = "ULM, double-centred within the 5 x 5") +
  ggplot2::scale_x_discrete(position = "top", labels = function(x)
    sprintf("%s\n(%s)", x, DESIGN_FIGURE[DESIGN[x]])) +
  ggplot2::labs(x = "In vivo gene-lipid set, from the network that nominated the gene",
                y = "Knockdown",
                title = "Round-2 design matrix: cells are raw ULM scores, outline marks the own-gene cell") +
  msp() + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(OUT, "Task1_design_5x5.pdf"), p_design,
                width = 5.0, height = 3.8, device = cairo_pdf, bg = "white")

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

cat("\n--- 5 x 5 DESIGN matrix (each column from the network that nominated the gene) ---\n")
cat("    set from: ", paste(sprintf("%s=%s", GENES5, DESIGN_FIGURE[DESIGN[GENES5]]), collapse = "  "), "\n")
print(round(S_design, 3))
cat("\n--- the same, double-centred within the 5 x 5 ---\n")
print(round(R_design5, 3))
cat("\n--- 5 x 5, zonal block (rows knockdown, cols gene set; raw ULM) ---\n")
print(round(Sz[, intersect(unname(KD_GENE), colnames(Sz)), drop = FALSE], 3))
cat("\n--- 5 x 5, global block ---\n")
print(round(Sg[, intersect(unname(KD_GENE), colnames(Sg)), drop = FALSE], 3))
cat("\n--- own-gene specificity (z, rank and p from the design network background) ---\n")
print(decision[, c("knockdown", "nominated_by", "arm_of_record", "context", "n_lipids_in_set",
                   "own_ULM_raw", "own_residual", "z_vs_offdiagonal",
                   "rank_in_row_most_negative_first", "n_genes_in_network",
                   "perm_p_one_sided_negative", "BH_q_one_sided", "gene_specific_by_rule")],
      row.names = FALSE, digits = 4)
cat("\nWritten to ", OUT, "\n", sep = "")
