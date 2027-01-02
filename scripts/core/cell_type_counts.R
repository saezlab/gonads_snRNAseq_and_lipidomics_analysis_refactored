# Read and write the counts-only cell-type pseudobulk transports in
# data/RNA/cell_type_counts/<role>/: counts.csv (gene x profile integers),
# profiles.csv (one row per profile, in column order) and manifest.json
# (source identity, matrix digest and per-file hashes). Written by
# scripts/maintenance/export_cell_type_counts.R.

CTC_ROOT <- "data/RNA/cell_type_counts"

ctc_matrix_digest <- function(counts) digest::digest(list(dimnames(counts), as.vector(counts)), algo = "sha256")

ctc_write <- function(counts, profiles, output, recorded_source, source_sha256) {
  stopifnot(is.integer(counts), !anyNA(counts), all(counts >= 0L), identical(profiles$profile_id, colnames(counts)),
    !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  tab <- data.frame(gene = rownames(counts), counts, check.names = FALSE, stringsAsFactors = FALSE)
  utils::write.csv(tab, file.path(output, "counts.csv"), row.names = FALSE)
  utils::write.csv(profiles, file.path(output, "profiles.csv"), row.names = FALSE)
  files <- c("counts.csv", "profiles.csv")
  paths <- file.path(output, files)
  stopifnot(all(file.size(paths) < 50000000))
  manifest <- list(format = "cell_type_counts_csv", format_version = 1L, layer = "counts",
    recorded_source = recorded_source, source_sha256 = source_sha256,
    n_genes = nrow(counts), n_profiles = ncol(counts), counts_digest = ctc_matrix_digest(counts),
    profile_columns = names(profiles),
    files = lapply(seq_along(files), function(i) list(file = files[[i]], bytes = file.size(paths[[i]]),
      sha256 = digest::digest(paths[[i]], file = TRUE, algo = "sha256"))))
  jsonlite::write_json(manifest, file.path(output, "manifest.json"), pretty = TRUE, auto_unbox = TRUE, digits = NA)
  invisible(output)
}

ctc_manifest <- function(role) jsonlite::read_json(file.path(CTC_ROOT, role, "manifest.json"), simplifyVector = TRUE)

ctc_read <- function(role, root = CTC_ROOT) {
  dir <- file.path(root, role)
  m <- jsonlite::read_json(file.path(dir, "manifest.json"), simplifyVector = TRUE)
  for (i in seq_len(nrow(m$files))) {
    p <- file.path(dir, m$files$file[[i]])
    if (!identical(digest::digest(p, file = TRUE, algo = "sha256"), m$files$sha256[[i]])) stop("Hash mismatch: ", p)
  }
  tab <- utils::read.csv(file.path(dir, "counts.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  counts <- as.matrix(tab[, -1L, drop = FALSE])
  storage.mode(counts) <- "integer"
  rownames(counts) <- tab$gene
  profiles <- utils::read.csv(file.path(dir, "profiles.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(identical(names(profiles), m$profile_columns), identical(profiles$profile_id, colnames(counts)),
    identical(ctc_matrix_digest(counts), m$counts_digest))
  list(counts = counts, profiles = profiles, manifest = m)
}

# Counts and profile metadata of one transport, named by its counts.csv, or of the Seurat object
# (.rds) that the preprocessing workflows write.
ctc_counts_and_metadata <- function(path) {
  if (basename(path) == "counts.csv") {
    folder <- dirname(normalizePath(path, mustWork = TRUE))
    x <- ctc_read(basename(folder), root = dirname(folder))
    metadata <- x$profiles
    rownames(metadata) <- metadata$profile_id
    return(list(counts = x$counts, metadata = metadata))
  }
  object <- readRDS(path)
  counts <- as.matrix(SeuratObject::LayerData(object, assay = "RNA", layer = "counts"))
  metadata <- object[[]]
  stopifnot(identical(rownames(metadata), colnames(counts)))
  list(counts = counts, metadata = metadata)
}
