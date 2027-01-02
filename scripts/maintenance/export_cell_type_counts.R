#!/usr/bin/env Rscript
# Export the raw counts layer of the FCG and GDX cell-type pseudobulks as CSV.
#
# The declared pseudobulk transports (export_pseudobulk_csv.R) carry
# zone-level and diet-study profiles. The enzyme-panel analysis (Workflow 26)
# needs the whole-cell-type FCG profiles (5 cell types x 43 mice) and the
# gonadectomy hepatocyte profiles (22 vehicle mice) as raw counts, so that
# edgeR filterByExpr, TMM and voom can be rerun. Only the counts layer is
# exported: `data` and `scale.data` derive from it and would add ~250 MB.
#
# The two eight-group roles are the hormone replacement arm of the gonadectomy
# cohort (38 mice; Workflow 33), a different cohort from gdx_cell_types, which
# holds the 22 vehicle mice only: never substitute one for the other.
# `gdx_hormone_zonation` and `gdx_zonation` (22 vehicle mice, original
# alignment) are zone-level, with a pericentral and a periportal profile per
# mouse. The two-marker roles hold the zones assigned by Cyp2e1 and Cyp2f2
# alone (Figure S14B, Table S23). The P14 and ploidy roles hold the cohorts of
# Workflows 00f and 00g.
#
# Sources are local, untracked Seurat objects; set FCGL_ROOT to the folder
# holding fcg_sci/ and gdx_sci/ (default: the fcgl_paper misc/data folder).
#   Rscript scripts/maintenance/export_cell_type_counts.R             # write if missing, then verify
#   Rscript scripts/maintenance/export_cell_type_counts.R --validate-only
# Verification reads the CSVs back and requires the integer matrix, gene and
# profile order and metadata to be identical to the source object.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
if (is.na(script)) stop("Run with Rscript from this repository")
setwd(normalizePath(file.path(dirname(script), "../.."), mustWork = TRUE))
source("scripts/core/cell_type_counts.R")

args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% "--validate-only")) stop("Usage: export_cell_type_counts.R [--validate-only]")
root <- Sys.getenv("FCGL_ROOT", "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data")
sources <- c(fcg_cell_types = "fcg_sci/fcg_pseudobulks.rds", gdx_cell_types = "gdx_sci/gdx_pseudobulks.rds",
  gdx_zonation = "gdx_sci/gdx_zonation_pseudobulks_score.rds",
  fcg_two_marker_zonation = "fcg_sci/fcg_zonation_pseudobulks.rds",
  gdx_two_marker_zonation = "gdx_sci/gdx_zonation_pseudobulks.rds",
  p14_cell_types = "p14_sci/p14_pseudobulks.rds",
  ploidy_cell_types = "ploidy_sci/ploidy_pseudobulks.rds",
  ploidy_zonation = "ploidy_sci/ploidy_zonation_pseudobulks_score.rds",
  gdx_hormone_cell_types = "gdx_sci/hormone_arms/gdx_pseudobulks_8group.rds",
  gdx_hormone_zonation = "gdx_sci/hormone_arms/gdx_zonation_pseudobulks_score_8group.rds")

source_counts <- function(path) {
  o <- readRDS(path)
  counts <- SeuratObject::LayerData(o, assay = "RNA", layer = "counts")
  counts <- as.matrix(counts)
  storage.mode(counts) <- "integer"
  md <- o@meta.data
  stopifnot(identical(rownames(md), colnames(counts)))
  md <- data.frame(profile_id = rownames(md), md, row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  list(counts = counts, profiles = md)
}

for (role in names(sources)) {
  rds <- file.path(root, sources[[role]])
  stopifnot(file.exists(rds))
  out <- file.path(CTC_ROOT, role)
  src <- source_counts(rds)
  if (!file.exists(file.path(out, "manifest.json"))) {
    if ("--validate-only" %in% args) stop("Transport missing: ", out)
    ctc_write(src$counts, src$profiles, out, recorded_source = file.path("$FCGL_ROOT", sources[[role]]),
      source_sha256 = digest::digest(rds, file = TRUE, algo = "sha256"))
  }
  back <- ctc_read(role)
  stopifnot(identical(back$counts, src$counts), identical(back$profiles, src$profiles),
    identical(ctc_manifest(role)$source_sha256, digest::digest(rds, file = TRUE, algo = "sha256")))
  cat(role, ":", nrow(back$counts), "genes x", ncol(back$counts), "profiles; exact round trip\n")
}
