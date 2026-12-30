#!/usr/bin/env Rscript
# Workflow 56: mouse-label permutation null for the |r| >= 0.65 gene-lipid
# correlation threshold of Figure 6B-C (reviewer 1, point 3).
#
# The observed statistic is the one the manuscript reports. The 173
# sex-polarised zonation-biased genes of Workflow 05 are split by the context
# that selected them (TPC 93, TPP 39, OPC 17, OPP 24 genes), and within each
# gonad-by-zone context the genes of that context are correlated (Pearson,
# across the mice of that context: 22 testis-bearing, 21 ovary-bearing) with
# all 1,069 lipid species of the cleaned FCG liver matrix, log2 scale. This is
# exactly what scripts/core/engines/05_zonation_analysis_legacy.R does when it
# builds cormat_testes_portal / _central and cormat_Ovaries_portal /
# cormat_ova_central through make_cor_network(), and what
# lipid_species_zonation_association.csv records. Two statistics are counted at
# a threshold t:
#   pairs   gene-lipid pairs with |r| >= t, summed over the four contexts
#           (173 x 1,069 = 184,937 pairs are tested in all, each gene in the
#           one context that selected it);
#   lipids  distinct lipid species with at least one such pair in any context
#           (the Figure 6C membership statistic, 520 of 1,069 at t = 0.65).
#
# The null permutes the mouse labels of the lipid matrix against the RNA matrix
# INDEPENDENTLY WITHIN each context, so gene-gene and lipid-lipid correlation
# structure, the sample size and every marginal distribution are preserved and
# only the gene-lipid pairing is broken. Both statistics are recounted in every
# permutation at every threshold of the sweep.
#   empirical p    (1 + #{null >= observed}) / (1 + n_perm)
#   empirical FDR  mean null pairs / observed pairs at that threshold
#
# Run from the repository root:
#   Rscript scripts/workflows/56_gene_lipid_threshold_permutation_null.R \
#     [--permutations=10000] [--seed=20261230] [--output=<dir>]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(readr))

GL_RNA <- "data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv"
GL_LIPIDS <- "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"
GL_GENES <- file.path("results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05",
  "sex_specific_zonation_genes_summary.csv")
GL_OUTPUT <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05"
GL_THRESHOLDS <- c(0.5, 0.6, 0.65, 0.7, 0.8)
# Workflow 05 selection counts; a change here means the gene set moved, not the null.
GL_EXPECTED_GENES <- c(TPC = 93L, TPP = 39L, OPC = 17L, OPP = 24L)
GL_CONTEXTS <- list(
  TPC = c(pattern = "Pericentral_Testes", category = "Testes pericentral"),
  TPP = c(pattern = "Periportal_Testes", category = "Testes periportal"),
  OPC = c(pattern = "Pericentral_Ovaries", category = "Ovaries pericentral"),
  OPP = c(pattern = "Periportal_Ovaries", category = "Ovaries periportal"))

gl_value <- function(args, key, default) {
  x <- args[startsWith(args, paste0(key, "="))]
  if (length(x)) sub("^[^=]*=", "", x) else default
}

# The lipid matrix exactly as scripts/core/data_loading.R load_lipidomic_data()
# reads it for Workflow 05: transposed, log2, sample names "sx42-05" -> "sx42_5".
gl_lipidomic <- function(path = GL_LIPIDS) {
  x <- as.data.frame(read_csv(path, show_col_types = FALSE))
  rownames(x) <- x[[1]]
  x <- as.data.frame(t(x[, -1, drop = FALSE]))
  x <- log2(x)
  names(x) <- gsub("-", "_", gsub("-0", "-", names(x)))
  as.matrix(x)
}

gl_inputs <- function() {
  rna <- read.csv(GL_RNA, row.names = 1, check.names = FALSE)
  lipids <- gl_lipidomic()
  genes <- read.csv(GL_GENES, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(genes$gene), nrow(genes) == sum(GL_EXPECTED_GENES))
  contexts <- lapply(names(GL_CONTEXTS), function(k) {
    spec <- GL_CONTEXTS[[k]]
    cols <- grep(spec[["pattern"]], colnames(rna), value = TRUE)
    g <- genes$gene[genes$category == spec[["category"]]]
    stopifnot(length(g) == GL_EXPECTED_GENES[[k]], all(g %in% rownames(rna)))
    mice <- gsub("_Peri.*", "", cols)
    stopifnot(!anyDuplicated(mice), all(mice %in% colnames(lipids)))
    list(key = k, R = t(as.matrix(rna[g, cols, drop = FALSE])),
      L = t(lipids[, mice, drop = FALSE]), n_mice = length(mice))
  })
  names(contexts) <- names(GL_CONTEXTS)
  list(contexts = contexts, n_lipids = nrow(lipids), lipid_names = rownames(lipids),
    n_genes = nrow(genes))
}

# Both statistics at every threshold, from one set of per-context gene x lipid
# correlation matrices. Returns a thresholds x 2 matrix.
gl_count <- function(cors, thresholds, n_lipids) {
  out <- matrix(0, nrow = length(thresholds), ncol = 2L,
    dimnames = list(NULL, c("pairs", "lipids")))
  for (i in seq_along(thresholds)) {
    hit <- rep(FALSE, n_lipids)
    pairs <- 0
    for (C in cors) {
      pass <- abs(C) >= thresholds[i]
      pass[is.na(pass)] <- FALSE
      pairs <- pairs + sum(pass)
      hit <- hit | (colSums(pass) > 0L)
    }
    out[i, ] <- c(pairs, sum(hit))
  }
  out
}

gl_cors <- function(contexts, permute = FALSE) {
  lapply(contexts, function(ct) {
    L <- ct$L
    if (permute) L <- L[sample.int(nrow(L)), , drop = FALSE]
    suppressWarnings(cor(ct$R, L))
  })
}

gl_run <- function(args = commandArgs(TRUE)) {
  n_perm <- as.integer(gl_value(args, "--permutations", "10000"))
  seed <- as.integer(gl_value(args, "--seed", "20261230"))
  output <- gl_value(args, "--output", GL_OUTPUT)
  stopifnot(is.finite(n_perm), n_perm >= 1000L, is.finite(seed))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  inp <- gl_inputs()
  cat("Contexts:", paste(sprintf("%s %d genes x %d mice", names(inp$contexts),
    vapply(inp$contexts, function(x) ncol(x$R), 0L),
    vapply(inp$contexts, function(x) x$n_mice, 0L)), collapse = "; "), "\n")
  cat("Lipid species:", inp$n_lipids, "; genes:", inp$n_genes,
    "; pairs tested:", inp$n_genes * inp$n_lipids, "\n\n")

  observed <- gl_count(gl_cors(inp$contexts), GL_THRESHOLDS, inp$n_lipids)
  obs065 <- observed[match(0.65, GL_THRESHOLDS), ]
  cat("Observed at |r| >= 0.65:", obs065[["pairs"]], "pairs;",
    obs065[["lipids"]], "of", inp$n_lipids, "lipid species\n")
  # The manuscript's Figure 6C statistic. A mismatch is reported, never forced.
  if (obs065[["lipids"]] != 520L)
    warning("Figure 6C membership is 520 lipids in the manuscript; this run gives ",
      obs065[["lipids"]])

  set.seed(seed)
  draws <- array(0, dim = c(n_perm, length(GL_THRESHOLDS), 2L))
  started <- Sys.time()
  for (p in seq_len(n_perm)) {
    draws[p, , ] <- gl_count(gl_cors(inp$contexts, permute = TRUE),
      GL_THRESHOLDS, inp$n_lipids)
    if (p %% 500L == 0L) cat("  permutation", p, "of", n_perm, "\n")
  }
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  cat("\n", n_perm, "permutations in", round(elapsed, 1), "s\n\n")

  summary_rows <- do.call(rbind, lapply(seq_along(GL_THRESHOLDS), function(i) {
    do.call(rbind, lapply(seq_len(2L), function(s) {
      null <- draws[, i, s]
      obs <- observed[i, s]
      data.frame(threshold = GL_THRESHOLDS[i],
        statistic = c("pairs", "lipids")[s],
        observed = obs,
        null_mean = mean(null), null_sd = stats::sd(null),
        null_median = stats::median(null),
        null_q025 = unname(stats::quantile(null, 0.025)),
        null_q975 = unname(stats::quantile(null, 0.975)),
        null_max = max(null),
        n_null_ge_observed = sum(null >= obs),
        p_empirical = (1 + sum(null >= obs)) / (1 + length(null)),
        enrichment = obs / mean(null),
        empirical_fdr = if (obs > 0) mean(null) / obs else NA_real_,
        n_permutations = length(null), stringsAsFactors = FALSE)
    }))
  }))
  draw_rows <- data.frame(
    permutation = rep(seq_len(n_perm), times = length(GL_THRESHOLDS) * 2L),
    threshold = rep(GL_THRESHOLDS, each = n_perm, times = 2L),
    statistic = rep(c("pairs", "lipids"), each = n_perm * length(GL_THRESHOLDS)),
    count = as.vector(draws), stringsAsFactors = FALSE)

  f1 <- file.path(output, "gene_lipid_threshold_permutation_null.csv")
  f2 <- file.path(output, "gene_lipid_threshold_permutation_draws.csv")
  write.csv(summary_rows, f1, row.names = FALSE)
  write.csv(draw_rows, f2, row.names = FALSE)
  print(summary_rows[, c("threshold", "statistic", "observed", "null_mean",
    "null_q025", "null_q975", "p_empirical", "empirical_fdr")], row.names = FALSE)
  cat("\nWrote", f1, "and", f2, "\n")
  invisible(summary_rows)
}

if (sys.nframe() == 0L) gl_run()
