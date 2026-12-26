#!/usr/bin/env Rscript
# Revision control, Task 5b: is the sex axis the biology, and what can the
# correlation network identify on top of it?
#
# WHY THIS EXISTS. Task 5 (Workflow 39) showed that the Figure 3 edges largely
# vanish inside each gonad type, and its prespecified decision rule labelled the
# network "shared sex bias". That label answers a narrower question than it
# sounds like it does. Two readings survive Task 5:
#
#   READING A (shared bias)  gonadal sex raises gene G and, separately, raises
#     lipid L. G and L have nothing to do with each other. The pooled edge is an
#     artefact of contrasting two groups.
#
#   READING B (co-regulation) gonadal sex raises gene G, and G raises L. The
#     pooled edge is real and causal, and it is mediated by sex. It disappears
#     within a gonad because sex is where G's variance lives.
#
# A correlation cannot separate these. Both predict the same four coefficients
# that Task 5 reported. This workflow therefore stops asking whether the edges
# survive stratification and asks the two questions that can be answered:
#
#   (i)  how much information is in the pooled network beyond the two per-feature
#        sex-bias vectors, and
#   (ii) how much within-gonad variation in G there was to detect coupling with.
#
# Both readings are reported in full. Nothing here revises Task 5's verdict; its
# decision rule was fixed before its numbers were seen and stands as recorded.
# This is a labelled post-hoc extension, prompted on 19 December 2026 by the
# observation that co-regulation may be the biology rather than the confound.
#
# Run from the repository root:
#   Rscript scripts/workflows/39b_sex_axis_rank_and_identifiability.R \
#     [--output=results/revision_controls/task05b_sex_axis_rank]
#
# PRESPECIFIED PLAN (fixed before any result was printed; see REPORT.md)
#
# 0. CORRECTION OF RECORD. Task 5 recorded a repository gap: that the Figure 5
#    zonal networks were built from data/RNA/scaled_RNA_zonation.csv, which is
#    absent. That path is absent, but it is a stale path inside
#    scripts/core/engines/05_zonation_analysis_legacy.R line 83, left by the
#    2026-11-16 migration. The current matrix is tracked at
#    data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv. This workflow
#    recomputes cormat_ova_central_full from that tracked file and reports the
#    agreement. If it is exact, the gap is a broken path, not missing data, and
#    the Task 5 record is corrected accordingly.
#
# 1. THE RANK OF A TWO-GROUP CONTRAST. With two gonad groups the between-group
#    cross-product matrix is exactly rank one. Writing n1, n2, N for the group
#    sizes, D for a feature's between-group mean difference and S for its total
#    sum of squares, and lambda = (n1 n2 / N) D^2 / S for the share of a
#    feature's variance that lies between gonads,
#
#      r_axis = sign(Dx * Dy) * sqrt(lambda_x * lambda_y)
#
#    is the correlation the edge would have if the two features shared nothing
#    except their response to gonadal sex. It is a function of two per-feature
#    numbers and carries no pairwise information whatever. The exact split is
#
#      r_pooled = r_axis + r_within,
#
#    with r_within the within-gonad cross-product over the same total scale.
#    This is the same decomposition Task 5 reported as a covariance share, now
#    written on the correlation scale so it can be compared with the published
#    0.65 threshold directly.
#
# 2. (i) HOW MUCH DOES THE AXIS EXPLAIN? Across all tracked edges and across the
#    displayed edges (pooled |r| >= 0.65) report: the Pearson correlation and R^2
#    of r_pooled on r_axis; the median |r_within|; and the share of displayed
#    edges whose sign is already given by sign(Dx * Dy).
#
# 3. (i) CAN THE AXIS ALONE DRAW THE FIGURE? Rank every edge by |r_axis| and take
#    as many as the published network displays. Report the overlap with the
#    displayed set, as a count and as a Jaccard index, against the overlap
#    expected if the two rankings were independent. A high overlap means the
#    figure's topology is a function of the two sex-bias vectors and names no
#    gene-lipid pair that those vectors do not already name.
#
# 4. (ii) WAS THERE ANYTHING TO DETECT? For every gene and lipid report lambda
#    and the within-gonad standard deviation in log2 units. For the five arms
#    that were knocked down, compare the within-gonad standard deviation with
#    the knockdown's own effect size on that gene (Workflow 37's arm-minus-
#    control log2 fold changes, read from its tracked output where present).
#    A gene whose within-gonad variation is far smaller than the perturbation
#    that validated it was never testable within sex, and its within-sex null is
#    uninformative rather than negative.
#
# 5. THE SECOND FCG AXIS. The design varies sex chromosome complement
#    independently of gonad, so the four groups XXO, XYO, XXT, XYT give a
#    between-group structure of rank up to three. Compute the chromosomal
#    (XX vs XY) mean difference for every gene and lipid inside each gonad type,
#    form the corresponding axis correlation, and report how much of the pooled
#    correlation structure the gonadal and chromosomal axes explain together
#    against the gonadal axis alone. Report edges whose chromosomal co-variation
#    has the same sign in BOTH gonad types: those have a second, independent
#    line of support and are identifiable in a way the gonadal contrast is not.
#
# 6. NO THRESHOLD IS REVISED. Task 5's rule and verdict stand. This workflow
#    adds measurements; it does not re-adjudicate. Every number is reported
#    whatever it shows.
#
# Outputs, in --output:
#   input_inventory.csv          every file read, with size
#   zonal_reproduction.csv       (0) tracked matrix vs published zonal weights
#   edge_axis_decomposition.csv.gz  per edge: r_pooled, r_axis, r_within, signs
#   feature_variance.csv         (ii) lambda and within-gonad SD per feature
#   knockdown_range_comparison.csv (ii) within-sex range vs knockdown effect
#   axis_explained.csv           (i) how much the axis explains
#   topology_recovery.csv        (i) overlap of the axis ranking with the figure
#   chromosomal_axis.csv         (5) the second axis, and the two-axis fit
#   both_gonads_consistent.csv   (5) edges supported by the chromosomal axis
#   all_statistics.csv           one tidy row per statistic reported
#   Task5b_axis.pdf              r_pooled against r_axis, and the lambda spectrum
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task05b_sex_axis_rank")
EDGE_THRESHOLD <- as.numeric(opt("threshold", "0.65"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

A2 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression"
A3 <- "results/current/03_gonadal_sex_biased_regulatory_circuitry"
A5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions"
P_GLOB <- file.path(A3, "mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv")
P_RNA <- paste0("data/RNA/scaled_RNA_", 1:3, ".csv")
P_LIP <- "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"
P_META <- "data/RNA/meta_data_df.csv"
P_CHR <- file.path(A2, "fcg_gonad_chromosome/samples.csv")
P_ZONAL <- file.path(A5, "fcg05/networks/cormat_ova_central_full_SIF.csv")
P_ZRNA <- "data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv"
P_WF37 <- "results/revision_controls/task03_within_arm_dose_response/all_statistics.csv"

inventory <- list()
need <- function(path, what, optional = FALSE) {
  if (!file.exists(path)) {
    if (optional) return(NA_character_)
    stop("Missing required input: ", path)
  }
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size, stringsAsFactors = FALSE)
  path
}
need(P_GLOB, "Figure 3 global gene-lipid network: edge roster and published coefficient")
for (p in P_RNA) need(p, "hepatocyte pseudobulk scaled RNA (split file)")
need(P_LIP, "cleaned FCG lipid table, one row per mouse")
need(P_META, "RNA sample metadata: gonadal type per sample")
need(P_CHR, "FCG group per mouse: gonad and sex chromosome complement")
need(P_ZONAL, "published Figure 5 zonal network weights")
need(P_ZRNA, "tracked current FCG zone matrix, for the correction of record")
WF37 <- need(P_WF37, "Task 3 within-arm knockdown effect sizes", optional = TRUE)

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

# =====================================================================
# 0. CORRECTION OF RECORD: the zonal network from the tracked matrix
# =====================================================================
cat("\n== 0. Figure 5 zonal network from the tracked zone matrix ==\n")

zrna <- utils::read.csv(P_ZRNA, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(names(zrna)[1L], "gene"))
zmat <- as.matrix(zrna[, -1L, drop = FALSE])
rownames(zmat) <- zrna$gene
ova_central <- grep("Pericentral_Ovaries", colnames(zmat), value = TRUE)
cat(sprintf("Tracked zone matrix: %d genes x %d samples; %d ovaries-pericentral\n",
            nrow(zmat), ncol(zmat), length(ova_central)))

lip_raw <- utils::read.csv(P_LIP, check.names = FALSE, stringsAsFactors = FALSE)
lip_ids <- gsub("-", "_", gsub("-0", "-", lip_raw[["Unnamed: 0"]], fixed = TRUE))
lip_names <- setdiff(names(lip_raw), "Unnamed: 0")
LIPALL <- log2(as.matrix(lip_raw[, lip_names, drop = FALSE]))
rownames(LIPALL) <- lip_ids           # mice x lipids, log2

zpub <- utils::read.csv(P_ZONAL, stringsAsFactors = FALSE)
names(zpub) <- c("gene", "lipid", "weight_published")
zpub <- zpub[zpub$lipid %in% colnames(LIPALL) & zpub$gene %in% rownames(zmat), , drop = FALSE]

ova_mice <- sub("_Peri.*_Ovaries", "", ova_central)
stopifnot(all(ova_mice %in% rownames(LIPALL)))
Zg <- zmat[, ova_central, drop = FALSE]
Zl <- t(LIPALL[ova_mice, , drop = FALSE])     # lipids x mice, same mouse order

zg_i <- match(zpub$gene, rownames(Zg)); zl_i <- match(zpub$lipid, rownames(Zl))
cen <- function(M) M - rowMeans(M)
Zgc <- cen(Zg); Zlc <- cen(Zl)
zsa <- sqrt(rowSums(Zgc^2)); zsb <- sqrt(rowSums(Zlc^2))
zsa[zsa <= .Machine$double.eps] <- NA_real_; zsb[zsb <= .Machine$double.eps] <- NA_real_
zpub$weight_recomputed <- rowSums(Zgc[zg_i, , drop = FALSE] * Zlc[zl_i, , drop = FALSE]) /
  (zsa[zg_i] * zsb[zl_i])
zd <- abs(zpub$weight_recomputed - zpub$weight_published)
zmax <- max(zd, na.rm = TRUE); zmed <- stats::median(zd, na.rm = TRUE)
zcor <- stats::cor(zpub$weight_recomputed, zpub$weight_published, use = "complete.obs")
zexact <- zmax < 1e-10
cat(sprintf("Zonal weights: %d compared, max |difference| %.3g, median %.3g, r = %.6f -> %s\n",
            sum(!is.na(zd)), zmax, zmed, zcor,
            if (zexact) "EXACT: the gap was a stale path" else "NOT exact"))
w(zpub, "zonal_reproduction.csv")
record("0_correction", "zonal edges compared", sum(!is.na(zd)), P_ZRNA)
record("0_correction", "max absolute difference", zmax,
       if (zexact) "exact to 1e-10: tracked matrix reproduces the published weights"
       else "not exact: the published weights used a different matrix")
record("0_correction", "correlation with published weights", zcor, NA_character_)
rm(zmat, zrna, Zg, Zl, Zgc, Zlc); invisible(gc())

# =====================================================================
# the Figure 3 matrices, loaded exactly as Workflow 39 loads them
# =====================================================================
cat("\n== Figure 3 roster and matrices ==\n")
sif <- utils::read.csv(P_GLOB, stringsAsFactors = FALSE)
names(sif) <- c("gene", "lipid", "r_tracked")
GENES <- unique(sif$gene)

read_rna <- function(paths, genes) {
  pieces <- lapply(paths, function(p) {
    d <- utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
    stopifnot(identical(names(d)[1L], "gene"))
    d[d$gene %in% genes, , drop = FALSE]
  })
  Reduce(function(x, y) merge(x, y, by = "gene", sort = FALSE), pieces)
}
rna <- read_rna(P_RNA, GENES)
hepatocyte <- names(rna)[grepl("_Hepatocytes_", names(rna), fixed = TRUE)]
stopifnot(length(hepatocyte) == 43L)
mouse <- gsub("-", "_", gsub("_Hepatocytes|_Testes|_Ovaries", "", hepatocyte))
X <- as.matrix(rna[, hepatocyte, drop = FALSE])
rownames(X) <- rna$gene; colnames(X) <- mouse
X <- X[intersect(GENES, rownames(X)), , drop = FALSE]

meta_raw <- utils::read.csv(P_META, check.names = FALSE, stringsAsFactors = FALSE)
meta_raw <- meta_raw[meta_raw$cell_type == "Hepatocytes", , drop = FALSE]
k <- match(hepatocyte, meta_raw$sample)
stopifnot(!anyNA(k))
sex <- meta_raw$gonadal_type[k]
stopifnot(sum(sex == "Ovaries") == 21L, sum(sex == "Testes") == 22L)

chr_tab <- utils::read.csv(P_CHR, stringsAsFactors = FALSE)
ci <- match(mouse, chr_tab$mouse_id)
stopifnot(!anyNA(ci))
chrom <- chr_tab$chromosome[ci]
fcg_group <- chr_tab$group[ci]
stopifnot(identical(unname(chr_tab$gonad[ci]), unname(sex)))
cat("FCG groups: "); print(table(fcg_group))

LIPIDS <- intersect(unique(sif$lipid), colnames(LIPALL))
mi <- match(mouse, rownames(LIPALL))
stopifnot(!anyNA(mi))
Y <- t(LIPALL[mi, LIPIDS, drop = FALSE])
colnames(Y) <- mouse

edges <- sif[sif$lipid %in% LIPIDS, , drop = FALSE]
gi <- match(edges$gene, rownames(X)); li <- match(edges$lipid, rownames(Y))
cat(sprintf("Edges: %d over %d genes and %d lipids\n",
            nrow(edges), length(unique(edges$gene)), length(LIPIDS)))

# =====================================================================
# 1. the exact rank-one split of every edge
# =====================================================================
cat("\n== 1. the rank-one split ==\n")

#' Per-feature pieces of the two-group decomposition.
#' Returns the between-group mean difference D, the total sum of squares S,
#' the between share lambda, and the within-group standard deviation.
feature_pieces <- function(M, g) {
  lv <- sort(unique(g)); stopifnot(length(lv) == 2L)
  i1 <- g == lv[1L]; i2 <- g == lv[2L]
  n1 <- sum(i1); n2 <- sum(i2); N <- n1 + n2
  m1 <- rowMeans(M[, i1, drop = FALSE]); m2 <- rowMeans(M[, i2, drop = FALSE])
  D <- m2 - m1
  Mc <- M - rowMeans(M)
  S <- rowSums(Mc^2)
  Wn <- rowSums((M[, i1, drop = FALSE] - m1)^2) + rowSums((M[, i2, drop = FALSE] - m2)^2)
  B <- (n1 * n2 / N) * D^2
  lambda <- ifelse(S > 0, B / S, NA_real_)
  list(D = D, S = S, lambda = lambda, sd_within = sqrt(Wn / (N - 2L)),
       sd_total = sqrt(S / (N - 1L)), c_between = n1 * n2 / N,
       groups = lv, n1 = n1, n2 = n2, levels_label = paste(lv, collapse = " vs "))
}

gx <- feature_pieces(X, sex)
gy <- feature_pieces(Y, sex)
# the between-group cross product uses the same constant for both features
stopifnot(abs(gx$c_between - gy$c_between) < 1e-12)
cB <- gx$c_between

r_pooled <- {
  Xc <- X - rowMeans(X); Yc <- Y - rowMeans(Y)
  sa <- sqrt(rowSums(Xc^2)); sb <- sqrt(rowSums(Yc^2))
  sa[sa <= .Machine$double.eps] <- NA_real_; sb[sb <= .Machine$double.eps] <- NA_real_
  rowSums(Xc[gi, , drop = FALSE] * Yc[li, , drop = FALSE]) / (sa[gi] * sb[li])
}
chk <- abs(r_pooled - edges$r_tracked)
stopifnot(max(chk, na.rm = TRUE) < 1e-10)
cat(sprintf("Pooled recomputation matches the tracked network to %.3g\n", max(chk, na.rm = TRUE)))
record("reproduction", "max |recomputed - tracked| pooled r", max(chk, na.rm = TRUE),
       sprintf("%d edges", sum(!is.na(chk))))

Dx <- gx$D[gi]; Dy <- gy$D[li]
Sx <- gx$S[gi]; Sy <- gy$S[li]
r_axis <- sign(Dx * Dy) * sqrt(pmax(gx$lambda[gi], 0) * pmax(gy$lambda[li], 0))
# exact: the between cross-product over the total scale
r_axis_exact <- (cB * Dx * Dy) / sqrt(Sx * Sy)
stopifnot(max(abs(r_axis - r_axis_exact), na.rm = TRUE) < 1e-9)
r_within <- r_pooled - r_axis

dec <- data.frame(
  gene = edges$gene, lipid = edges$lipid,
  r_pooled = signif(r_pooled, 6), r_axis = signif(r_axis, 6),
  r_within = signif(r_within, 6),
  lambda_gene = signif(gx$lambda[gi], 6), lambda_lipid = signif(gy$lambda[li], 6),
  sign_axis = sign(Dx * Dy),
  displayed = abs(r_pooled) >= EDGE_THRESHOLD,
  stringsAsFactors = FALSE)
w(dec, "edge_axis_decomposition.csv.gz", gz = TRUE)

# =====================================================================
# 2. how much does the axis explain?
# =====================================================================
cat("\n== 2. how much the sex axis explains ==\n")
disp <- which(dec$displayed & !is.na(dec$r_axis))
allk <- which(!is.na(dec$r_axis) & !is.na(dec$r_pooled))

explain_rows <- list()
add_explain <- function(set, label) {
  rr <- stats::cor(dec$r_pooled[set], dec$r_axis[set])
  explain_rows[[length(explain_rows) + 1L]] <<- data.frame(
    edge_set = label, n_edges = length(set),
    cor_pooled_axis = rr, r_squared = rr^2,
    median_abs_r_pooled = stats::median(abs(dec$r_pooled[set])),
    median_abs_r_axis = stats::median(abs(dec$r_axis[set])),
    median_abs_r_within = stats::median(abs(dec$r_within[set])),
    median_axis_share = stats::median(abs(dec$r_axis[set]) / abs(dec$r_pooled[set])),
    sign_given_by_axis = mean(sign(dec$r_pooled[set]) == dec$sign_axis[set]),
    stringsAsFactors = FALSE)
}
add_explain(allk, "all tracked edges")
add_explain(disp, sprintf("displayed edges (|r| >= %.2f)", EDGE_THRESHOLD))
explain <- do.call(rbind, explain_rows)
print(explain)
w(explain, "axis_explained.csv")
for (i in seq_len(nrow(explain))) {
  record("2_axis_explains", "R^2 of pooled r on the sex axis", explain$r_squared[i], explain$edge_set[i])
  record("2_axis_explains", "median |r_within|", explain$median_abs_r_within[i], explain$edge_set[i])
  record("2_axis_explains", "share of edges whose sign the axis gives",
         explain$sign_given_by_axis[i], explain$edge_set[i])
}

# =====================================================================
# 3. can the axis alone draw the figure?
# =====================================================================
cat("\n== 3. topology recovery from the axis alone ==\n")
nd <- length(disp)
ord <- order(abs(dec$r_axis), decreasing = TRUE, na.last = NA)
top_axis <- ord[seq_len(nd)]
hit <- length(intersect(top_axis, disp))
jac <- hit / length(union(top_axis, disp))
expected <- nd * nd / length(allk)
topo <- data.frame(
  displayed_edges = nd, axis_top_n = nd, overlap = hit,
  overlap_fraction = hit / nd, jaccard = jac,
  expected_overlap_if_independent = expected,
  fold_over_expected = hit / expected,
  stringsAsFactors = FALSE)
print(topo)
w(topo, "topology_recovery.csv")
record("3_topology", "displayed edges recovered by the axis ranking", hit,
       sprintf("%.1f%% of %d; %.1f-fold over the %.0f expected by chance",
               100 * hit / nd, nd, hit / expected, expected))
record("3_topology", "Jaccard index, axis ranking vs displayed set", jac, NA_character_)

# =====================================================================
# 4. was there anything to detect within a gonad?
# =====================================================================
cat("\n== 4. within-gonad variation per feature ==\n")
feat <- rbind(
  data.frame(feature = rownames(X), kind = "gene",
             lambda = gx$lambda, sd_within_log2 = gx$sd_within,
             sd_total_log2 = gx$sd_total, mean_difference_log2 = gx$D,
             stringsAsFactors = FALSE),
  data.frame(feature = rownames(Y), kind = "lipid",
             lambda = gy$lambda, sd_within_log2 = gy$sd_within,
             sd_total_log2 = gy$sd_total, mean_difference_log2 = gy$D,
             stringsAsFactors = FALSE))
feat <- feat[order(-feat$lambda), ]
w(feat, "feature_variance.csv")
cat(sprintf("Genes: median lambda %.3f, %d of %d above 0.5\n",
            stats::median(gx$lambda, na.rm = TRUE), sum(gx$lambda > 0.5, na.rm = TRUE), nrow(X)))
cat(sprintf("Lipids: median lambda %.3f, %d of %d above 0.5\n",
            stats::median(gy$lambda, na.rm = TRUE), sum(gy$lambda > 0.5, na.rm = TRUE), nrow(Y)))
record("4_range", "median lambda, genes", stats::median(gx$lambda, na.rm = TRUE),
       sprintf("%d of %d genes above 0.5", sum(gx$lambda > 0.5, na.rm = TRUE), nrow(X)))
record("4_range", "median lambda, lipids", stats::median(gy$lambda, na.rm = TRUE),
       sprintf("%d of %d lipids above 0.5", sum(gy$lambda > 0.5, na.rm = TRUE), nrow(Y)))

ARMS <- c("Cyp2b9", "Cyp2c38", "Cyp2d9", "Mtmr11", "Sult3a1", "Cers6", "Scd1", "Sgms1", "Elovl1")
kd <- NULL
if (!is.na(WF37)) {
  w37 <- utils::read.csv(WF37, stringsAsFactors = FALSE)
  kd <- w37
}
arm_rows <- lapply(ARMS, function(g) {
  if (!g %in% rownames(X)) return(NULL)
  j <- match(g, rownames(X))
  data.frame(gene = g, in_figure3_network = g %in% GENES,
             lambda = gx$lambda[j], sd_within_log2 = gx$sd_within[j],
             between_sex_difference_log2 = gx$D[j],
             ratio_between_to_within = abs(gx$D[j]) / gx$sd_within[j],
             stringsAsFactors = FALSE)
})
arm_tab <- do.call(rbind, arm_rows)
if (!is.null(arm_tab)) {
  print(arm_tab)
  w(arm_tab, "knockdown_range_comparison.csv")
  for (i in seq_len(nrow(arm_tab))) {
    record("4_range", sprintf("%s: between-sex difference / within-sex SD", arm_tab$gene[i]),
           arm_tab$ratio_between_to_within[i],
           sprintf("lambda %.3f; within-sex SD %.3f log2", arm_tab$lambda[i], arm_tab$sd_within_log2[i]))
  }
}

# =====================================================================
# 5. the second FCG axis: sex chromosome complement
# =====================================================================
cat("\n== 5. the chromosomal axis ==\n")

#' Within one gonad type, the chromosomal (XX vs XY) axis correlation per edge,
#' computed on that gonad's own total scale.
chrom_axis <- function(gonad) {
  keep <- sex == gonad
  Xs <- X[, keep, drop = FALSE]; Ys <- Y[, keep, drop = FALSE]
  cg <- chrom[keep]
  px <- feature_pieces(Xs, cg); py <- feature_pieces(Ys, cg)
  ra <- (px$c_between * px$D[gi] * py$D[li]) / sqrt(px$S[gi] * py$S[li])
  Xc <- Xs - rowMeans(Xs); Yc <- Ys - rowMeans(Ys)
  sa <- sqrt(rowSums(Xc^2)); sb <- sqrt(rowSums(Yc^2))
  sa[sa <= .Machine$double.eps] <- NA_real_; sb[sb <= .Machine$double.eps] <- NA_real_
  rp <- rowSums(Xc[gi, , drop = FALSE] * Yc[li, , drop = FALSE]) / (sa[gi] * sb[li])
  list(r_axis = ra, r_total = rp, n = sum(keep), tab = table(cg),
       lambda_gene = px$lambda, lambda_lipid = py$lambda)
}
cov_o <- chrom_axis("Ovaries")
cov_t <- chrom_axis("Testes")
cat(sprintf("Ovaries: %d mice, %s\n", cov_o$n, paste(names(cov_o$tab), cov_o$tab, collapse = " ")))
cat(sprintf("Testes:  %d mice, %s\n", cov_t$n, paste(names(cov_t$tab), cov_t$tab, collapse = " ")))

chrom_tab <- data.frame(
  quantity = c("median lambda_chromosome, genes (ovaries)",
               "median lambda_chromosome, genes (testes)",
               "median lambda_chromosome, lipids (ovaries)",
               "median lambda_chromosome, lipids (testes)",
               "median lambda_gonad, genes",
               "median lambda_gonad, lipids",
               "correlation of the two chromosomal axes across edges",
               "correlation of the chromosomal (ovaries) and gonadal axes",
               "correlation of the chromosomal (testes) and gonadal axes"),
  value = c(stats::median(cov_o$lambda_gene, na.rm = TRUE),
            stats::median(cov_t$lambda_gene, na.rm = TRUE),
            stats::median(cov_o$lambda_lipid, na.rm = TRUE),
            stats::median(cov_t$lambda_lipid, na.rm = TRUE),
            stats::median(gx$lambda, na.rm = TRUE),
            stats::median(gy$lambda, na.rm = TRUE),
            stats::cor(cov_o$r_axis, cov_t$r_axis, use = "complete.obs"),
            stats::cor(cov_o$r_axis, r_axis, use = "complete.obs"),
            stats::cor(cov_t$r_axis, r_axis, use = "complete.obs")),
  stringsAsFactors = FALSE)
print(chrom_tab)
w(chrom_tab, "chromosomal_axis.csv")
for (i in seq_len(nrow(chrom_tab))) {
  record("5_chromosome", chrom_tab$quantity[i], chrom_tab$value[i], NA_character_)
}

# two-axis fit: does adding the chromosomal axes explain more of r_pooled?
fit_ok <- which(!is.na(r_pooled) & !is.na(r_axis) & !is.na(cov_o$r_axis) & !is.na(cov_t$r_axis))
m1 <- stats::lm(r_pooled[fit_ok] ~ r_axis[fit_ok])
m2 <- stats::lm(r_pooled[fit_ok] ~ r_axis[fit_ok] + cov_o$r_axis[fit_ok] + cov_t$r_axis[fit_ok])
cat(sprintf("R^2 gonadal axis alone %.4f; adding both chromosomal axes %.4f\n",
            summary(m1)$r.squared, summary(m2)$r.squared))
record("5_chromosome", "R^2 of pooled r on the gonadal axis alone", summary(m1)$r.squared,
       sprintf("%d edges", length(fit_ok)))
record("5_chromosome", "R^2 adding both chromosomal axes", summary(m2)$r.squared,
       sprintf("%d edges", length(fit_ok)))

# edges whose chromosomal co-variation agrees in sign across both gonads
agree <- !is.na(cov_o$r_total) & !is.na(cov_t$r_total) &
  sign(cov_o$r_total) == sign(cov_t$r_total) &
  abs(cov_o$r_total) >= 0.4 & abs(cov_t$r_total) >= 0.4
cat(sprintf("Edges with |within-gonad r| >= 0.4 and the same sign in BOTH gonads: %d of %d (%.2f%%)\n",
            sum(agree), length(agree), 100 * mean(agree, na.rm = TRUE)))
bg <- data.frame(gene = edges$gene[agree], lipid = edges$lipid[agree],
                 r_pooled = signif(r_pooled[agree], 6),
                 r_ovaries = signif(cov_o$r_total[agree], 6),
                 r_testes = signif(cov_t$r_total[agree], 6),
                 r_axis = signif(r_axis[agree], 6),
                 displayed = abs(r_pooled[agree]) >= EDGE_THRESHOLD,
                 stringsAsFactors = FALSE)
bg <- bg[order(-pmin(abs(bg$r_ovaries), abs(bg$r_testes))), ]
w(bg, "both_gonads_consistent.csv")
record("5_chromosome", "edges consistent in both gonads at |r| >= 0.4", sum(agree),
       sprintf("%d of them are displayed in Figure 3", sum(bg$displayed)))
cat(sprintf("  of those, %d are displayed edges; %d distinct genes\n",
            sum(bg$displayed), length(unique(bg$gene))))

# =====================================================================
# panels
# =====================================================================
msp <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        axis.ticks.length = unit(0.8, "mm"),
        legend.key.size = unit(3, "mm"),
        plot.margin = margin(2, 2, 2, 2))

set.seed(1)
samp <- sample(allk, min(60000L, length(allk)))
p1 <- ggplot(dec[samp, ], aes(r_axis, r_pooled)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(size = 0.15, alpha = 0.12, colour = "#2b5d8a") +
  labs(x = "r from the gonadal sex axis alone", y = "published pooled r",
       title = sprintf("Figure 3 edges: axis vs pooled (R2 = %.3f)",
                       explain$r_squared[explain$edge_set == "all tracked edges"])) +
  msp

lam <- rbind(data.frame(lambda = gx$lambda, kind = "genes"),
             data.frame(lambda = gy$lambda, kind = "lipids"))
p2 <- ggplot(lam[!is.na(lam$lambda), ], aes(lambda, fill = kind)) +
  geom_histogram(bins = 50, position = "identity", alpha = 0.6, linewidth = 0) +
  scale_fill_manual(values = c(genes = "#2b5d8a", lipids = "#c0504d")) +
  labs(x = "share of variance lying between gonads", y = "features", fill = NULL,
       title = "How much of each feature is gonadal sex") +
  msp

grDevices::cairo_pdf(file.path(OUT, "Task5b_axis.pdf"), width = 7, height = 3.2,
                     onefile = TRUE, family = "Arial")
print(p1); print(p2)
grDevices::dev.off()

# =====================================================================
w(do.call(rbind, inventory), "input_inventory.csv")
w(do.call(rbind, stats_rows), "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("\nDone. Outputs in ", OUT, "\n", sep = "")
