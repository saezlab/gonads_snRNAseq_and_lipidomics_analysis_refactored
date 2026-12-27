#!/usr/bin/env Rscript
# Revision control, Task 5: are the gene-lipid correlations coupling, or shared
# sex bias?
#
# Every edge of the Figure 4 network is a Pearson correlation across 43 FCG
# animals whose dominant axis of variation is gonadal sex. A gene that is high
# in males and a lipid that is high in males will correlate strongly whether or
# not they have anything to do with each other. This workflow recomputes every
# edge within each sex and as a partial correlation adjusting for gonadal sex,
# and decomposes each edge's covariance into its between-sex and within-sex
# parts.
#
# Run from the repository root:
#   Rscript scripts/workflows/39_within_sex_gene_lipid_correlations.R \
#     [--output=results/revision_controls/task05_within_sex_correlations]
#
# PRESPECIFIED PLAN (fixed before any result was printed; see REPORT.md)
#
# 1. The edges are the tracked ones, not new ones. The gene and lipid rosters
#    come from the tracked Figure 4 network; this workflow only recomputes the
#    coefficient on each existing edge, from the same two tracked matrices that
#    Workflow 04 used (hepatocyte pseudobulk scaled_RNA and the cleaned FCG
#    lipid table). The pooled recomputation must return the tracked coefficient
#    to within 1e-10 or the run stops, so the within-sex numbers are known to be
#    the same quantity measured in a subset.
#
# 2. (a) Four coefficients per edge:
#      pooled   all 43 animals, the published quantity;
#      female   the 21 gonadal females;
#      male     the 22 gonadal males;
#      partial  all 43, both variables residualised on the gonadal-sex
#               indicator first. With a binary covariate this is the
#               sex-adjusted (pooled within-sex) correlation.
#
# 3. (a) The Figure 6 zonal networks are reported, not recomputed. They are
#    built within one gonad type and one zone already
#    (scripts/core/engines/05_zonation_analysis_legacy.R correlates
#    scaled_RNA[, "Pericentral_Ovaries"] against the lipids of those same
#    animals), so "recompute them within sex" has no content: they are already
#    within-sex. The workflow verifies that claim by reproducing one of them and
#    reports the check rather than asserting the design.
#
# 4. (b) Edges at |r| >= 0.65 (the threshold Workflow 05 uses for a displayed
#    network) in each stratum; the Pearson correlation between the pooled
#    coefficient and each within-sex coefficient across all edges; and the share
#    of edges whose within-sex coefficient lies within +/- 0.2 of zero.
#
# 5. (c) The ULM validation scores of Figures 4G and 5G recomputed against the
#    female, male and partial networks, using the repository's own matched-lipid
#    function so that the only thing that changes is the weight vector. All five
#    round-2 arms are reported, not only the two the figures show.
#
# 6. (d) Per edge, the covariance is split exactly:
#      cov_total = within + between,
#      within  = (1/N) sum_g sum_{i in g} (x_i - xbar_g)(y_i - ybar_g)
#      between = (1/N) sum_g n_g (xbar_g - xbar)(ybar_g - ybar)
#    The between share is between / cov_total. It is summarised by lipid class,
#    the token before "(" in the lipid name.
#
# 7. DECISION RULE, FIXED NOW. The pooled network is judged to rest on shared
#    sex bias rather than within-sex coupling if BOTH of the following hold over
#    the edges the published network would display (pooled |r| >= 0.65):
#      (i)  the median |within-sex r|, pooling the two sexes, is below 0.3; and
#      (ii) fewer than 25% of those edges keep |r| >= 0.65 in both sexes.
#    If only one holds, the result is reported as mixed. No threshold is revised
#    after the numbers are seen.
#
# 8. Every number is reported whatever it shows, including the edges and arms
#    that behave as the paper assumes.
#
# Outputs, in --output:
#   input_inventory.csv          every file read, with size
#   reproduction_check.csv       recomputed vs tracked coefficients
#   edge_coefficients.csv.gz     one row per edge: the four coefficients and the
#                                covariance decomposition (headline table)
#   stratum_summary.csv          (b) edges past 0.65, agreement, near-zero share
#   undefined_edges.csv          edges with no coefficient in a stratum, and why
#   class_summary.csv            (d) the covariance split by lipid class
#   ulm_validation_by_network.csv (c) the arms scored against each network
#   zonal_network_check.csv      (a) the Figure 6 reproduction check
#   all_statistics.csv           one tidy row per statistic reported
#   Task5_within_sex.pdf         pooled against within-sex r, and the class split
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task05_within_sex_correlations")
EDGE_THRESHOLD <- as.numeric(opt("threshold", "0.65"))
NEAR_ZERO <- as.numeric(opt("near-zero", "0.2"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

A3 <- "results/current/03_gonadal_sex_biased_regulatory_circuitry"
A5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions"
P_GLOB <- file.path(A3, "mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv")
P_RNA <- paste0("data/RNA/scaled_RNA_", 1:3, ".csv")
P_LIP <- "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"
P_META <- "data/RNA/meta_data_df.csv"
P_KDT <- file.path(A3, "in_vitro_validation/knockdown_t_table.csv")
P_FIG <- file.path(A3, "in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv")
P_T13 <- file.path(A5, "supplementary_tables/TableS13_selected_zonation_genes.csv")
P_ZONAL <- file.path(A5, "fcg05/networks/cormat_ova_central_full_SIF.csv")
P_PB <- "data/RNA/pseudobulk_csv/current_fcg_zonation/counts_part001.csv"

inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size, stringsAsFactors = FALSE)
  path
}
need(P_GLOB, "Figure 3 global gene-lipid network: the edge roster and the published coefficient")
for (p in P_RNA) need(p, "hepatocyte pseudobulk scaled RNA (split file)")
need(P_LIP, "cleaned FCG lipid table, one row per mouse")
need(P_META, "RNA sample metadata: gonadal type per sample")
need(P_KDT, "round-2 knockdown lipid t-table, for the ULM rescoring")
need(P_FIG, "tracked Figure 4F / 3G matched-lipid ULM, for reproduction")
need(P_T13, "the sex-polarised zonation-biased genes and their contexts")
need(P_ZONAL, "one Figure 6 zonal network, for the within-sex-by-construction check")
need(P_PB, "FCG zone pseudobulk counts, to recompute that network inside one gonad type")

stats_rows <- list()
record <- function(part, quantity, value, detail = NA_character_) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = value, detail = detail, stringsAsFactors = FALSE)
  invisible(NULL)
}
w <- function(d, name, gz = FALSE) {
  path <- file.path(OUT, name)
  if (gz) { con <- gzfile(path, "wt"); utils::write.csv(d, con, row.names = FALSE); close(con) }
  else utils::write.csv(d, path, row.names = FALSE)
}

source("scripts/core/validation_fig3fg.R", local = TRUE)   # fig3fg_matched_ulm

# ------------------------------------------------------------- 1. the roster
sif <- utils::read.csv(P_GLOB, stringsAsFactors = FALSE)
names(sif) <- c("gene", "lipid", "r_tracked")
GENES <- unique(sif$gene)
cat(sprintf("Tracked Figure 4 network: %d edges, %d genes, %d targets\n",
            nrow(sif), length(GENES), length(unique(sif$lipid))))

# ---------------------------------------------------- 2. the two tracked matrices
read_rna <- function(paths, genes) {
  pieces <- lapply(paths, function(p) {
    d <- utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
    stopifnot(identical(names(d)[1L], "gene"))
    d[d$gene %in% genes, , drop = FALSE]
  })
  stopifnot(length(unique(lapply(pieces, function(x) x$gene))) == 1L)
  Reduce(function(x, y) merge(x, y, by = "gene", sort = FALSE), pieces)
}
rna <- read_rna(P_RNA, GENES)
hepatocyte <- names(rna)[grepl("_Hepatocytes_", names(rna), fixed = TRUE)]
stopifnot(length(hepatocyte) == 43L)
mouse <- gsub("-", "_", gsub("_Hepatocytes|_Testes|_Ovaries", "", hepatocyte))
stopifnot(!anyDuplicated(mouse))
X <- as.matrix(rna[, hepatocyte, drop = FALSE])
rownames(X) <- rna$gene
colnames(X) <- mouse
X <- X[intersect(GENES, rownames(X)), , drop = FALSE]
stopifnot(nrow(X) == length(GENES), all(is.finite(X)))

meta_raw <- utils::read.csv(P_META, check.names = FALSE, stringsAsFactors = FALSE)
meta_raw <- meta_raw[meta_raw$cell_type == "Hepatocytes", , drop = FALSE]
k <- match(hepatocyte, meta_raw$sample)
stopifnot(!anyNA(k))
sex <- meta_raw$gonadal_type[k]
stopifnot(identical(gsub("-", "_", meta_raw$sample_name[k]), mouse),
          sum(sex == "Ovaries") == 21L, sum(sex == "Testes") == 22L)

lipid_table <- utils::read.csv(P_LIP, check.names = FALSE, stringsAsFactors = FALSE)
lipid_ids <- gsub("-", "_", gsub("-0", "-", lipid_table[["Unnamed: 0"]], fixed = TRUE))
mi <- match(mouse, lipid_ids)
stopifnot(!anyNA(mi))
LIPIDS <- intersect(unique(sif$lipid), names(lipid_table))
cat(sprintf("Targets present in the lipid table: %d of %d\n",
            length(LIPIDS), length(unique(sif$lipid))))
values <- as.matrix(lipid_table[mi, LIPIDS, drop = FALSE])
stopifnot(all(is.finite(values)), all(values > 0))
Y <- t(log2(values))
dimnames(Y) <- list(LIPIDS, mouse)

edges <- sif[sif$lipid %in% LIPIDS, , drop = FALSE]
gi <- match(edges$gene, rownames(X))
li <- match(edges$lipid, rownames(Y))
record("roster", "edges recomputed", nrow(edges),
       sprintf("%d genes x %d lipid targets over 43 paired animals",
               length(unique(edges$gene)), length(LIPIDS)))

# --------------------------------------- 3. the four coefficients, per edge
#' Correlations for every (gene, lipid) pair in the roster, over a set of mice.
pair_r <- function(keep) {
  A <- X[, keep, drop = FALSE]; B <- Y[, keep, drop = FALSE]
  Ac <- A - rowMeans(A); Bc <- B - rowMeans(B)
  sa <- sqrt(rowSums(Ac^2)); sb <- sqrt(rowSums(Bc^2))
  # A gene with no variance inside a stratum has no correlation there. Those
  # edges are carried as NA and counted, never dropped silently.
  sa[sa <= .Machine$double.eps] <- NA_real_
  sb[sb <= .Machine$double.eps] <- NA_real_
  rowSums(Ac[gi, , drop = FALSE] * Bc[li, , drop = FALSE]) / (sa[gi] * sb[li])
}
#' The same after residualising both variables on the gonadal-sex indicator,
#' which for a binary covariate is the sex-adjusted partial correlation.
pair_partial <- function() {
  centre <- function(M) {
    out <- M
    for (s in unique(sex)) {
      j <- sex == s
      out[, j] <- M[, j, drop = FALSE] - rowMeans(M[, j, drop = FALSE])
    }
    out
  }
  A <- centre(X); B <- centre(Y)
  sa <- sqrt(rowSums(A^2)); sb <- sqrt(rowSums(B^2))
  sa[sa <= .Machine$double.eps] <- NA_real_
  sb[sb <= .Machine$double.eps] <- NA_real_
  rowSums(A[gi, , drop = FALSE] * B[li, , drop = FALSE]) / (sa[gi] * sb[li])
}
female <- sex == "Ovaries"; male <- sex == "Testes"
edges$r_pooled <- pair_r(rep(TRUE, length(sex)))
edges$r_female <- pair_r(female)
edges$r_male <- pair_r(male)
edges$r_partial <- pair_partial()

undefined <- data.frame(
  stratum = c("pooled", "female (21)", "male (22)", "partial, sex adjusted (43)"),
  n_undefined = c(sum(is.na(edges$r_pooled)), sum(is.na(edges$r_female)),
                  sum(is.na(edges$r_male)), sum(is.na(edges$r_partial))),
  stringsAsFactors = FALSE)
undefined$genes_with_no_variance <- c(
  length(unique(edges$gene[is.na(edges$r_pooled)])),
  length(unique(edges$gene[is.na(edges$r_female)])),
  length(unique(edges$gene[is.na(edges$r_male)])),
  length(unique(edges$gene[is.na(edges$r_partial)])))
cat("\nEdges with no defined coefficient (a gene with no variance in that stratum):\n")
print(undefined, row.names = FALSE)
for (i in seq_len(nrow(undefined))) {
  record("undefined_edges", paste0(undefined$stratum[i], ": edges with no defined r"),
         undefined$n_undefined[i],
         sprintf("%d genes carry no variance in that stratum", undefined$genes_with_no_variance[i]))
}
stopifnot(!anyNA(edges$r_pooled))
repro_max <- max(abs(edges$r_pooled - edges$r_tracked))
cat(sprintf("\nReproduction of the tracked Figure 3 coefficients: max |difference| = %s over %d edges\n",
            format(repro_max, digits = 3), nrow(edges)))
if (!is.finite(repro_max) || repro_max > 1e-10) {
  stop("Task 5 does not reproduce the tracked Figure 3 coefficients; max |difference| = ",
       format(repro_max, digits = 16))
}
record("reproduction", "max |difference|, recomputed vs tracked Figure 3 coefficients",
       repro_max, sprintf("%d edges", nrow(edges)))

# ----------------------------------------- 4. (d) covariance decomposition
decompose <- function() {
  n <- length(sex); groups <- unique(sex)
  Xg <- vapply(groups, function(g) rowMeans(X[, sex == g, drop = FALSE]), numeric(nrow(X)))
  Yg <- vapply(groups, function(g) rowMeans(Y[, sex == g, drop = FALSE]), numeric(nrow(Y)))
  Xa <- rowMeans(X); Ya <- rowMeans(Y)
  within <- numeric(nrow(edges)); between <- numeric(nrow(edges))
  for (g in groups) {
    j <- sex == g
    Ac <- X[, j, drop = FALSE] - Xg[, g]; Bc <- Y[, j, drop = FALSE] - Yg[, g]
    within <- within + rowSums(Ac[gi, , drop = FALSE] * Bc[li, , drop = FALSE])
    between <- between + sum(j) * (Xg[gi, g] - Xa[gi]) * (Yg[li, g] - Ya[li])
  }
  list(within = within / n, between = between / n,
       total = rowSums((X[gi, , drop = FALSE] - rowMeans(X)[gi]) *
                       (Y[li, , drop = FALSE] - rowMeans(Y)[li])) / n)
}
dec <- decompose()
stopifnot(max(abs(dec$within + dec$between - dec$total)) < 1e-8)
edges$cov_total <- dec$total
edges$cov_within_sex <- dec$within
edges$cov_between_sex <- dec$between
edges$between_share <- dec$between / dec$total
edges$lipid_class <- sub("[(].*", "", edges$lipid)

# ------------------------------------------------------- 5. (b) the summary
displayed <- abs(edges$r_pooled) >= EDGE_THRESHOLD
# What a median |r| looks like when nothing is going on, at that stratum's n.
# Under independence t ~ t(df) and r = t / sqrt(t^2 + df), so the median of |r|
# is the value at the upper quartile of t. Without it, a within-sex median is
# easy to read as a weakened signal when it is in fact the noise floor.
null_median_abs_r <- function(df) {
  t <- stats::qt(0.75, df)
  t / sqrt(t^2 + df)
}
stratum_summary <- do.call(rbind, lapply(
  list(c("pooled", "r_pooled", length(sex) - 2L),
       c("female (21)", "r_female", sum(female) - 2L),
       c("male (22)", "r_male", sum(male) - 2L),
       c("partial, sex adjusted (43)", "r_partial", length(sex) - 3L)),
  function(s) {
    r <- edges[[s[[2L]]]]
    df <- as.integer(s[[3L]])
    data.frame(stratum = s[[1L]], n_edges = length(r),
      n_defined = sum(!is.na(r)),
      edges_past_threshold = sum(abs(r) >= EDGE_THRESHOLD, na.rm = TRUE),
      share_past_threshold = mean(abs(r) >= EDGE_THRESHOLD, na.rm = TRUE),
      r_with_pooled = stats::cor(r, edges$r_pooled, use = "complete.obs"),
      share_near_zero = mean(abs(r) <= NEAR_ZERO, na.rm = TRUE),
      median_abs_r = stats::median(abs(r), na.rm = TRUE),
      median_abs_r_on_displayed_edges = stats::median(abs(r[displayed]), na.rm = TRUE),
      df = df, median_abs_r_under_independence = null_median_abs_r(df),
      stringsAsFactors = FALSE)
  }))
cat("\n(b) every edge of the tracked network, by stratum:\n")
print(stratum_summary, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(stratum_summary))) {
  record("b_stratum", paste0(stratum_summary$stratum[i], ": edges at |r| >= ", EDGE_THRESHOLD),
         stratum_summary$edges_past_threshold[i],
         sprintf("%.1f%% of %d edges; r with pooled %.3f; %.1f%% within +/-%.1f of zero; median |r| %.3f against %.3f expected under independence at df = %d",
                 100 * stratum_summary$share_past_threshold[i], stratum_summary$n_edges[i],
                 stratum_summary$r_with_pooled[i], 100 * stratum_summary$share_near_zero[i],
                 NEAR_ZERO, stratum_summary$median_abs_r[i],
                 stratum_summary$median_abs_r_under_independence[i], stratum_summary$df[i]))
}

both_sexes <- mean(abs(edges$r_female[displayed]) >= EDGE_THRESHOLD &
                   abs(edges$r_male[displayed]) >= EDGE_THRESHOLD, na.rm = TRUE)
median_within <- stats::median(abs(c(edges$r_female[displayed], edges$r_male[displayed])),
                               na.rm = TRUE)
verdict <- if (median_within < 0.3 && both_sexes < 0.25) {
  "shared sex bias"
} else if (median_within < 0.3 || both_sexes < 0.25) {
  "mixed"
} else {
  "within-sex coupling"
}
cat(sprintf("\nDecision rule on the %d displayed edges (pooled |r| >= %.2f):\n", sum(displayed), EDGE_THRESHOLD))
cat(sprintf("  median |within-sex r| = %.3f (rule: < 0.30)\n", median_within))
cat(sprintf("  kept in BOTH sexes    = %.1f%% (rule: < 25%%)\n", 100 * both_sexes))
cat(sprintf("  VERDICT: %s\n", verdict))
record("b_decision", "median |within-sex r| on the displayed edges", median_within,
       sprintf("%d displayed edges; rule < 0.30", sum(displayed)))
record("b_decision", "share of displayed edges kept at the threshold in BOTH sexes", both_sexes,
       sprintf("%d displayed edges; rule < 0.25; verdict: %s", sum(displayed), verdict))

# ------------------------------------------- 6. (c) ULM against each network
t_table <- utils::read.csv(P_KDT, check.names = FALSE, stringsAsFactors = FALSE)
arms <- setdiff(names(t_table), "ID")
ulm_rows <- list()
for (column in c("r_tracked", "r_pooled", "r_female", "r_male", "r_partial")) {
  net <- data.frame(source = edges$gene, target = edges$lipid, mor = edges[[column]],
                    stringsAsFactors = FALSE)
  for (a in arms) {
    gene <- paste0(toupper(substr(a, 1, 1)), substr(a, 2, nchar(a)))
    if (!any(net$source == gene)) next
    fit <- try(fig3fg_matched_ulm(t_table, net, gene, paste("Task 5", gene)), silent = TRUE)
    if (inherits(fit, "try-error")) next
    ulm_rows[[length(ulm_rows) + 1L]] <- data.frame(
      network = column, gene = gene, n_matched_lipids = fit$n_matched_lipids,
      ulm_score = fit$score, ulm_p = fit$p_value, stringsAsFactors = FALSE)
  }
}
ulm <- do.call(rbind, ulm_rows)
cat("\n(c) matched-lipid ULM of each round-2 arm against each version of the network:\n")
print(reshape(ulm[c("network", "gene", "ulm_score")], idvar = "gene",
              timevar = "network", direction = "wide"), row.names = FALSE, digits = 3)
fig <- utils::read.csv(P_FIG)
check <- merge(fig[c("gene", "ULM_score")],
               ulm[ulm$network == "r_tracked", c("gene", "ulm_score")], by = "gene")
stopifnot(nrow(check) == nrow(fig))
if (max(abs(check$ULM_score - check$ulm_score)) > 1e-8) {
  stop("Task 5 does not reproduce the tracked Figure 4F / 3G ULM scores.")
}
record("c_ulm_reproduction", "max |difference| against the tracked Figure 4F / 3G ULM",
       max(abs(check$ULM_score - check$ulm_score)), sprintf("%d values", nrow(check)))
for (i in seq_len(nrow(ulm))) {
  record("c_ulm", paste0(ulm$gene[i], " against the ", ulm$network[i], " network"),
         ulm$ulm_score[i], sprintf("n = %d matched lipids, p = %s", ulm$n_matched_lipids[i],
                                   format(ulm$ulm_p[i], digits = 3)))
}

# ------------------------------------------- 7. (d) summary by lipid class
class_summary <- do.call(rbind, lapply(split(edges, edges$lipid_class), function(d) {
  data.frame(lipid_class = d$lipid_class[1L], n_edges = nrow(d),
    n_lipids = length(unique(d$lipid)),
    median_between_share = stats::median(d$between_share, na.rm = TRUE),
    median_abs_r_pooled = stats::median(abs(d$r_pooled), na.rm = TRUE),
    median_abs_r_female = stats::median(abs(d$r_female), na.rm = TRUE),
    median_abs_r_male = stats::median(abs(d$r_male), na.rm = TRUE),
    median_abs_r_partial = stats::median(abs(d$r_partial), na.rm = TRUE),
    stringsAsFactors = FALSE)
}))
class_summary <- class_summary[order(-class_summary$median_between_share), ]
cat("\n(d) covariance split by lipid class (between-sex share of the total):\n")
print(head(class_summary, 15), row.names = FALSE, digits = 3)
for (i in seq_len(nrow(class_summary))) {
  record("d_class", paste0(class_summary$lipid_class[i], ": median between-sex share"),
         class_summary$median_between_share[i],
         sprintf("%d edges over %d lipids; median |r| pooled %.3f, female %.3f, male %.3f",
                 class_summary$n_edges[i], class_summary$n_lipids[i],
                 class_summary$median_abs_r_pooled[i], class_summary$median_abs_r_female[i],
                 class_summary$median_abs_r_male[i]))
}

# ---------------------------- 8. (a) the Figure 6 networks are already within-sex
zonal_check <- local({
  z <- utils::read.csv(P_ZONAL, stringsAsFactors = FALSE)
  names(z) <- c("gene", "target", "weight")
  z <- z[grepl("[(]", z$target) & z$target %in% rownames(Y), , drop = FALSE]
  # The published zonal networks were built from data/RNA/scaled_RNA_zonation.csv
  # (scripts/core/engines/05_zonation_analysis_legacy.R, line 83), which is NOT a
  # tracked file. They therefore cannot be reproduced exactly from the repository.
  # What can be checked is the claim that matters here: that the network is built
  # inside one gonad type. The same edges are recomputed from the tracked zone
  # pseudobulk counts over the 21 ovaries-pericentral animals alone; if the design
  # is what the code says, the recomputation should track the published weights
  # closely even though the normalisation differs.
  pb <- utils::read.csv(P_PB, check.names = FALSE, stringsAsFactors = FALSE)
  pbm <- as.matrix(pb[, -1L, drop = FALSE]); rownames(pbm) <- pb[[1L]]
  cols <- grep("_Pericentral_Ovaries$", colnames(pbm), value = TRUE)
  zm <- gsub("-", "_", sub("_Pericentral_Ovaries$", "", cols))
  stopifnot(length(cols) > 0L, all(zm %in% colnames(Y)))
  A <- log2(t(t(pbm[, cols, drop = FALSE]) / colSums(pbm[, cols, drop = FALSE])) * 1e6 + 1)
  colnames(A) <- zm
  zz <- z[z$gene %in% rownames(A), , drop = FALSE]
  B <- Y[, zm, drop = FALSE]
  r <- vapply(seq_len(nrow(zz)), function(i) {
    a <- A[zz$gene[i], ]
    if (stats::sd(a) == 0) return(NA_real_)
    stats::cor(a, B[zz$target[i], ])
  }, numeric(1L))
  ok <- is.finite(r)
  data.frame(
    check = "cormat_ova_central recomputed from the tracked zone pseudobulk",
    n_edges_in_network = nrow(z), n_compared = sum(ok),
    n_animals = length(zm),
    agreement_r = stats::cor(r[ok], zz$weight[ok]),
    median_abs_difference = stats::median(abs(r[ok] - zz$weight[ok])),
    note = paste("Exact reproduction is impossible: the published zonal networks were built from",
                 "data/RNA/scaled_RNA_zonation.csv, which is not a tracked file. The recomputation",
                 "uses the tracked zone pseudobulk counts over the ovaries-pericentral animals only,",
                 "which is the design the code describes."),
    stringsAsFactors = FALSE)
})
cat("\n(a) the Figure 6 zonal networks are built inside one gonad type:\n")
print(zonal_check[, setdiff(names(zonal_check), "note")], row.names = FALSE, digits = 3)
cat(strwrap(zonal_check$note, width = 78, prefix = "    "), sep = "\n")
record("a_zonal", "cormat_ova_central: agreement between the recomputation and the published weights",
       zonal_check$agreement_r,
       sprintf("%d edges over %d ovaries-pericentral animals; median |difference| %.3f; %s",
               zonal_check$n_compared, zonal_check$n_animals,
               zonal_check$median_abs_difference, zonal_check$note))

# ------------------------------------------------------------------ 9. figure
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
long <- rbind(
  data.frame(stratum = "females (21)", r_pooled = edges$r_pooled, r = edges$r_female),
  data.frame(stratum = "males (22)", r_pooled = edges$r_pooled, r = edges$r_male),
  data.frame(stratum = "partial, sex adjusted (43)", r_pooled = edges$r_pooled, r = edges$r_partial))
p1 <- ggplot2::ggplot(long, ggplot2::aes(r_pooled, r)) +
  ggplot2::geom_hline(yintercept = c(-EDGE_THRESHOLD, 0, EDGE_THRESHOLD),
                      colour = "grey80", linewidth = .25) +
  ggplot2::geom_vline(xintercept = c(-EDGE_THRESHOLD, EDGE_THRESHOLD),
                      colour = "grey80", linewidth = .25) +
  ggplot2::geom_hex(bins = 80) +
  ggplot2::scale_fill_viridis_c(trans = "log10", name = "edges") +
  ggplot2::facet_wrap(~ stratum) +
  ggplot2::coord_fixed() +
  ggplot2::labs(x = "Pearson r across all 43 animals (the published coefficient)",
                y = "Pearson r in the stratum",
                title = "Task 5: every Figure 3 edge, recomputed within sex") +
  msp(7)
top <- head(class_summary[class_summary$n_edges >= 500, ], 20)
p2 <- ggplot2::ggplot(top, ggplot2::aes(stats::reorder(lipid_class, median_between_share),
                                        median_between_share)) +
  ggplot2::geom_hline(yintercept = c(0, 1), colour = "grey80", linewidth = .25) +
  ggplot2::geom_col(fill = "grey35", width = .7) +
  ggplot2::coord_flip() +
  ggplot2::labs(x = NULL, y = "Median between-sex share of the edge covariance",
                title = "Task 5: how much of each class's covariance is the sex difference") +
  msp(7)
grDevices::cairo_pdf(file.path(OUT, "Task5_within_sex.pdf"), width = 180 / 25.4,
                     height = 150 / 25.4, onefile = TRUE)
print(p1); print(p2)
grDevices::dev.off()

# ------------------------------------------------------------------ 10. outputs
w(do.call(rbind, inventory), "input_inventory.csv")
w(data.frame(check = c("Figure 3 edge coefficients", "Figure 4F / 3G matched-lipid ULM"),
             n_compared = c(nrow(edges), nrow(check)),
             max_abs_difference = c(repro_max, max(abs(check$ULM_score - check$ulm_score)))),
  "reproduction_check.csv")
# 540,796 rows: written at six significant digits, which is far more than the
# analysis uses and keeps the file well inside the repository's size rule. The
# tracked coefficient is not repeated here; the reproduction check carries it.
edges_out <- edges[setdiff(names(edges), "r_tracked")]
numeric_columns <- vapply(edges_out, is.numeric, logical(1L))
edges_out[numeric_columns] <- lapply(edges_out[numeric_columns], signif, digits = 6L)
w(edges_out, "edge_coefficients.csv.gz", gz = TRUE)
w(stratum_summary, "stratum_summary.csv")
w(undefined, "undefined_edges.csv")
w(class_summary, "class_summary.csv")
w(ulm, "ulm_validation_by_network.csv")
w(zonal_check, "zonal_network_check.csv")
w(do.call(rbind, stats_rows), "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("\nWrote Task 5 outputs to ", OUT, "\n", sep = "")
