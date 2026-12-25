#!/usr/bin/env Rscript
# Reproduce the number and identity of the CF453 nuclei and hepatocytes in Figure 6.
#
# Workflow 00d keeps the nuclei that have a label in cell_metadata.csv and counts
# in imported.rds, and takes those labelled "Hep". This script repeats that
# selection by nucleus (sample and barcode) and stops if a number or a nucleus
# differs.
#
# Default: uses the two files in data/cohorts/cf453/. The analysed hepatocytes
# are those in zonation_score_per_nucleus.csv.gz.
# Full:    --imported=PATH/imported.rds repeats the match against the counts
#          (needs Seurat and about 20 GB of memory).
# Optional: --output=NEW.csv.gz writes every labelled nucleus and its status.
# Usage: Rscript scripts/reports/verify_cf453_hepatocytes.R [--imported=FILE] [--output=FILE]
args <- commandArgs(TRUE)
option <- function(name) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]+=", "", hit[[1L]]) else NULL
}
if (!all(grepl("^--(imported|output)=.+$", args))) stop("Usage: [--imported=FILE] [--output=FILE]", call. = FALSE)
root <- "data/cohorts/cf453"
barcode <- function(x) {
  pattern <- "[A-Z][0-9]{2}_[A-Z][0-9]{2}_LIG[0-9]+_P[0-9]+-[A-Z][0-9]+$"
  stopifnot(all(grepl(pattern, x)))
  regmatches(x, regexpr(pattern, x))
}
check <- function(label, observed, expected) {
  cat(sprintf("%-46s %9s\n", label, format(observed, big.mark = ",")))
  if (observed != expected) stop(label, ": expected ", expected, ", found ", observed, call. = FALSE)
}

labels <- utils::read.csv(file.path(root, "cell_metadata.csv"), row.names = 1, stringsAsFactors = FALSE)
labels$key <- paste0(labels$sample, "|", barcode(rownames(labels)))
hep <- labels$cell_type_scanvi == "Hep"
scores <- utils::read.csv(gzfile(file.path(root, "zonation_score_per_nucleus.csv.gz")), row.names = 1, stringsAsFactors = FALSE)
scores$key <- paste0(scores$sample_name, "|", barcode(rownames(scores)))
stopifnot(!anyDuplicated(labels$key), !anyDuplicated(scores$key))

check("Labelled nuclei", nrow(labels), 293481L)
check("Mice", length(unique(labels$sample)), 28L)
check("Labelled hepatocytes", sum(hep), 239337L)
check("Hepatocytes analysed", nrow(scores), 239051L)
check("  of these, labelled Hep", sum(scores$key %in% labels$key[hep]), 239051L)
check("  assigned pericentral", sum(scores$zonation_type_score == "Pericentral", na.rm = TRUE), 112382L)
check("  assigned periportal", sum(scores$zonation_type_score == "Periportal", na.rm = TRUE), 100765L)
check("  without a zone", sum(is.na(scores$zonation_type_score)), 25904L)

labels$analysed_hepatocyte <- labels$key %in% scores$key
imported <- option("imported")
if (!is.null(imported)) {
  object <- readRDS(imported)
  keys <- paste0(object$sample_name, "|", colnames(object))
  labels$in_count_matrix <- labels$key %in% keys
  check("Labelled nuclei found in the counts", sum(labels$in_count_matrix), 293189L)
  if (!setequal(labels$key[hep & labels$in_count_matrix], scores$key))
    stop("The hepatocytes found in the counts are not the analysed hepatocytes", call. = FALSE)
  cat("Hepatocyte identities match, nucleus by nucleus\n")
}
output <- option("output")
if (!is.null(output)) {
  if (file.exists(output)) stop("Choose a new output file: ", output, call. = FALSE)
  connection <- gzfile(output, "w")
  utils::write.csv(labels, connection)
  close(connection)
}
cat("CF453 nucleus and hepatocyte check passed\n")
