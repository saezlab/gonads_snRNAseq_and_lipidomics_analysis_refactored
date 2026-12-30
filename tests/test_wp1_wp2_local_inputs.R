# Verify the frozen imported bytes without requiring the sibling source archive.
# Run from the repository root; the original archive remains a provenance record.
source("scripts/support_functions.R")
source("scripts/config/analysis_release.R")
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
if (!requireNamespace("digest", quietly = TRUE)) stop("Missing package: digest")
manifest <- utils::read.csv("data/wp1_wp2_input_migration_manifest.csv",
                            check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(manifest) == 6L,
          !anyDuplicated(manifest$destination_relative_to_repository),
          all(toupper(as.character(manifest$source_archive_preserved)) == "TRUE"),
          all(manifest$source_sha256 == manifest$destination_sha256))
# The two aggregate RDS objects are not distributed. Their CSV exports under data/RNA/pseudobulk_csv/ record the frozen
# object's SHA256, and analysis_verify_inputs() checks every exported file against them; without such an export it
# requires the frozen object itself. The other four files are compared byte for byte.
rds <- grepl("[.]rds$", manifest$destination_relative_to_repository)
stopifnot(sum(rds) == 2L)
# The whole-hepatocyte transport was rebuilt after the import and is checked against the object it records.
hepatocytes <- manifest$destination_relative_to_repository == "data/RNA/wdsd/wdsd_hep_pseudobulks.rds"
transport <- jsonlite::read_json("data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json")
stopifnot(sum(hepatocytes) == 1L,
          transport$source$path == manifest$destination_relative_to_repository[hepatocytes])
expected <- replace(manifest$destination_sha256, hepatocytes, transport$source$sha256)
verified <- analysis_verify_inputs(manifest$destination_relative_to_repository[rds], expected[rds])
stopifnot(nrow(verified) == 2L, all(verified$verified))
for (i in which(rds)) {
  local_copy <- analysis_resolve_recorded_path(manifest$destination_relative_to_repository[i])
  if (file.exists(local_copy) &&
      digest::digest(local_copy, file = TRUE, algo = "sha256") != manifest$destination_sha256[i])
    cat("Note: the local", manifest$destination_relative_to_repository[i], "is a later build, not the frozen import.\n")
}
files <- manifest[!rds, ]
actual_paths <- analysis_resolve_recorded_path(files$destination_relative_to_repository, mustWork = TRUE)
actual_sha <- vapply(actual_paths,
                     digest::digest, character(1L), file = TRUE, algo = "sha256")
stopifnot(identical(unname(actual_sha), files$destination_sha256),
          identical(as.numeric(file.info(actual_paths)$size),
                    as.numeric(files$bytes)))
stopifnot(sum(manifest$bytes) == 30965755,
          all(grepl("^(data/(RNA|metabolomics)/|docs/reference_figures/)",
                    manifest$destination_relative_to_repository)))
cat("WP1/WP2 repository inputs verified:", nrow(files), "files by SHA256 and byte count, two RDS objects by",
    paste(unique(verified$verification), collapse = " and "), "\n")
