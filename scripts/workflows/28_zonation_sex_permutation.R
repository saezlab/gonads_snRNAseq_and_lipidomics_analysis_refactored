#!/usr/bin/env Rscript
# Workflow 28: sex-label permutation null for the 173 sex-polarised zonation
# genes (manuscript Results section 5, "empirical false discovery rate < 1% by
# sex-label permutation"; Figure S24A).
#
# The observed set uses the Workflow 05/17 rule on the current expanded-marker
# FCG zonation pseudobulks (data/RNA/zonation/current/fcg/, 43 mice x 2 zones):
#   blocked limma (duplicateCorrelation on mouse), contrasts
#     ova   = PP - PC in ovary-bearing mice
#     tes   = PP - PC in testis-bearing mice
#     inter = tes - ova   (Workflow 05 "testes_effect_zonation")
#   selected: |inter t| > 4.4 and |t| < 1 in the opposite gonadal group;
#   context from the group with the zonation effect and its sign.
# The null permutes gonadal type between mice (both zones of a mouse move
# together, group sizes fixed) and applies the same rule at the same fixed
# threshold. Empirical FDR = mean null count / observed count.
# The within-mouse correlation is re-estimated in every permutation unless
# --fixed-correlation is given.
# See docs/workflow_plans/28_zonation_sex_permutation.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
suppressPackageStartupMessages(library(limma))

ZP_RNA <- "data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv"
ZP_META <- "data/RNA/zonation/current/fcg/meta_data_df_zonation.csv"
ZP_LEVELS <- c("Pericentral_Ovaries", "Periportal_Ovaries", "Pericentral_Testes", "Periportal_Testes")
# Threshold from Workflow 05's symmetric-stability score on the deduplicated lipidome (4.7, 21 Dec
# 2026); 4.4 is the published value (one-sided score, pre-deduplication). --threshold= selects
# either; each has its expected selection so a run checks it reproduces Workflow 05.
ZP_THRESHOLD <- 4.7
ZP_EXPECTED_BY_THRESHOLD <- list("4.4" = c(TPC = 93L, TPP = 39L, OPC = 17L, OPP = 24L),
  "4.7" = c(TPC = 66L, TPP = 32L, OPC = 16L, OPP = 20L))

zp_inputs <- function() {
  x <- as.matrix(utils::read.csv(ZP_RNA, row.names = 1, check.names = FALSE))
  md <- utils::read.csv(ZP_META)
  stopifnot(identical(names(md), c("sample", "sample_name", "zonation_type", "gonadal_type")),
    all(md$sample %in% colnames(x)), all(table(md$sample_name) == 2L))
  g <- tapply(md$gonadal_type, md$sample_name, unique)
  stopifnot(is.character(g), length(g) == 43L)
  list(x = x[, md$sample], md = md, gonad = g)
}

zp_fit <- function(inp, gonad, correlation = NULL) {
  md <- inp$md
  cond <- factor(paste(md$zonation_type, gonad[md$sample_name], sep = "_"), levels = ZP_LEVELS)
  stopifnot(!anyNA(cond))
  des <- stats::model.matrix(~ 0 + cond)
  colnames(des) <- ZP_LEVELS
  if (is.null(correlation)) {
    correlation <- suppressWarnings(duplicateCorrelation(inp$x, des, block = md$sample_name))$consensus.correlation
  }
  fit <- lmFit(inp$x, des, block = md$sample_name, correlation = correlation)
  cm <- cbind(ova = c(-1, 1, 0, 0), tes = c(0, 0, -1, 1), inter = c(1, -1, -1, 1))
  rownames(cm) <- ZP_LEVELS
  e <- suppressWarnings(eBayes(contrasts.fit(fit, cm)))
  list(t = data.frame(gene = rownames(e$t), ova = e$t[, "ova"], tes = e$t[, "tes"], inter = e$t[, "inter"]),
    correlation = correlation)
}

zp_select <- function(t, threshold = ZP_THRESHOLD) {
  big <- abs(t$inter) > threshold
  testes <- big & abs(t$ova) < 1
  ovary <- big & abs(t$tes) < 1
  rbind(
    data.frame(t[testes, ], context = ifelse(t$tes[testes] > 0, "TPP", "TPC")),
    data.frame(t[ovary, ], context = ifelse(t$ova[ovary] > 0, "OPP", "OPC")))
}

zp_permutations <- function(inp, n, seed, correlation) {
  set.seed(seed)
  mice <- names(inp$gonad)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    g <- stats::setNames(sample(unname(inp$gonad)), mice)
    s <- zp_select(zp_fit(inp, g, correlation)$t, ZP_THRESHOLD)
    out[[i]] <- data.frame(permutation = i, n_selected = nrow(s),
      n_relabelled = sum(g != inp$gonad), TPC = sum(s$context == "TPC"), TPP = sum(s$context == "TPP"),
      OPC = sum(s$context == "OPC"), OPP = sum(s$context == "OPP"))
    if (i %% 10L == 0L) message("permutation ", i, "/", n)
  }
  do.call(rbind, out)
}

run_zonation_permutation <- function(args = commandArgs(TRUE)) {
  usage <- paste("Rscript scripts/workflows/28_zonation_sex_permutation.R",
    "--validate-only | --output=FRESH_DIR [--threshold=4.7] [--permutations=200] [--seed=20261212] [--fixed-correlation]")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- identical(args, "--validate-only")
  opt <- function(key, default) {
    v <- args[startsWith(args, paste0(key, "="))]
    if (length(v)) sub("^[^=]*=", "", v) else default
  }
  known <- grepl("^--(output|permutations|seed|threshold)=.+$", args) | args %in% c("--validate-only", "--fixed-correlation")
  if (!all(known) || (!validate && !any(startsWith(args, "--output=")))) stop(usage, call. = FALSE)
  ZP_THRESHOLD <<- as.numeric(opt("--threshold", ZP_THRESHOLD))
  expected <- ZP_EXPECTED_BY_THRESHOLD[[format(ZP_THRESHOLD)]]
  if (is.null(expected)) stop("No expected selection recorded for threshold ", ZP_THRESHOLD, call. = FALSE)
  inp <- zp_inputs()
  obs <- zp_fit(inp, inp$gonad)
  sel <- zp_select(obs$t, ZP_THRESHOLD)
  counts <- table(factor(sel$context, levels = names(expected)))
  print(counts)
  if (nrow(sel) != sum(expected) || !all(counts[names(expected)] == expected))
    stop("Observed ", sum(expected), "-gene selection at |t| > ", ZP_THRESHOLD, " no longer reproduces", call. = FALSE)
  message("Observed: ", nrow(sel), " genes at |t| > ", ZP_THRESHOLD, " (", paste(names(expected), expected, collapse = ", "),
    "); within-mouse correlation ", round(obs$correlation, 4))
  if (validate) return(invisible(sel))

  output <- analysis_assert_not_approved_output(opt("--output", NA))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  n <- as.integer(opt("--permutations", "200"))
  seed <- as.integer(opt("--seed", "20261212"))
  fixed <- "--fixed-correlation" %in% args
  perm <- zp_permutations(inp, n, seed, if (fixed) obs$correlation else NULL)
  summary <- data.frame(
    id = c("observed_selected", "permutations", "null_mean_selected", "null_median_selected", "null_max_selected",
      "empirical_fdr", "permutations_at_or_above_observed", "permutation_p"),
    value = c(nrow(sel), n, mean(perm$n_selected), stats::median(perm$n_selected), max(perm$n_selected),
      mean(perm$n_selected) / nrow(sel), sum(perm$n_selected >= nrow(sel)),
      (1 + sum(perm$n_selected >= nrow(sel))) / (n + 1)))
  print(summary, row.names = FALSE)

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  w <- function(x, f) utils::write.csv(x, file.path(staging, "tables", f), row.names = FALSE)
  w(sel, "observed_selected_genes.csv")
  w(perm, "permutation_counts.csv")
  w(summary, "permutation_summary.csv")
  w(data.frame(setting = c("threshold", "permutations", "seed", "correlation", "observed_correlation"),
    value = c(ZP_THRESHOLD, n, seed, if (fixed) "fixed at observed" else "re-estimated per permutation", obs$correlation)),
    "settings.csv")
  paths <- c(ZP_RNA, ZP_META)
  utils::write.csv(data.frame(path = paths, sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the sex-label permutation null to ", output)
}

if (sys.nframe() == 0L) run_zonation_permutation()
