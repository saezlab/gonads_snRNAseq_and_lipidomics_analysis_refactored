# Zonation marker counts and within-nucleus ranks of the FCG hepatocyte nuclei, written by
# scripts/maintenance/export_fcg_marker_nuclei.R. The counts of a marker divided by umis give its
# normalised expression; the ranks give any UCell score over a subset of the markers.
FMN_DIR <- "data/cohorts/fcg"
FMN_SCORES <- file.path(FMN_DIR, "zonation_score_per_nucleus.csv.gz")
FMN_COUNTS <- file.path(FMN_DIR, "zonation_marker_counts_per_nucleus.csv.gz")
FMN_RANKS <- file.path(FMN_DIR, "zonation_marker_ranks_per_nucleus.csv.gz")
FMN_GENES_IN_LAYER <- 20123L   # genes ranked in each nucleus
FMN_MAX_RANK <- 1659L          # median number of genes detected per nucleus

fmn_read <- function(folder = FMN_DIR, cells = NULL) {
  read <- function(file) {
    d <- utils::read.csv(file.path(folder, basename(file)), check.names = FALSE, na.strings = "")
    if (!is.null(cells)) {
      stopifnot(!anyDuplicated(d$cell), all(cells %in% d$cell))
      d <- d[match(cells, d$cell), ]
    }
    d
  }
  sparse <- function(d) {
    m <- t(as.matrix(d[setdiff(names(d), c("cell", "genes_detected", "umis"))]))
    m[is.na(m)] <- 0
    colnames(m) <- d$cell
    Matrix::Matrix(m, sparse = TRUE)
  }
  counts <- read(FMN_COUNTS)
  ranks <- read(FMN_RANKS)
  stopifnot(identical(counts$cell, ranks$cell))
  if (is.null(cells)) stopifnot(round(stats::median(counts$genes_detected)) == FMN_MAX_RANK)
  list(counts = sparse(counts), ranks = sparse(ranks), genes_detected = counts$genes_detected,
    umis = counts$umis)
}

# UCell scores of `features` (named list of marker subsets), one row per nucleus. This is the U
# statistic of UCell::ScoreSignatures_UCell with maxRank FMN_MAX_RANK: a rank that is not stored
# counts as maxRank. ScoreSignatures_UCell(precalc.ranks = ) would take maxRank from the stored
# ranks of the markers alone.
fmn_score <- function(ranks, features) {
  stopifnot(all(unlist(features) %in% rownames(ranks)), max(ranks) < FMN_MAX_RANK)
  score <- vapply(features, function(genes) {
    r <- ranks[genes, , drop = FALSE]
    n <- length(genes)
    lowest <- n * (n + 1) / 2
    total <- Matrix::colSums(r) + FMN_MAX_RANK * (n - Matrix::colSums(r > 0))
    1 - (total - lowest) / (n * FMN_MAX_RANK - lowest)
  }, numeric(ncol(ranks)))
  dimnames(score) <- list(colnames(ranks), paste0(names(features), "_UCell"))
  score
}
