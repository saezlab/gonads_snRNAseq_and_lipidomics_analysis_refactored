## Path helpers for the figure scripts (added 2026-12-12).
##
## The figure scripts used to name their inputs by absolute path under
## /omics/odcf/analysis/OE0538_projects/DO-0012/. The analysis files they read are now
## tracked in this repository; `fcgl_ported_paths.csv` maps each old path (relative to
## DO-0012, with `fcgl_paper/misc/data/` written as `fcgl_paper/`) to its repository
## copy. Provenance (origin path, SHA-256) is in
## docs/provenance/offrepo_data_import_20261212.csv.
##
##   FCGL_REPO            repository root (two levels above this folder)
##   fcgl_path(...)       joins its arguments like file.path(); if the joined old path
##                        is in the map, returns the repository copy; otherwise returns
##                        the local location (FCGL_ROOT for fcgl_paper/..., else
##                        FCGL_DO_ROOT/...). Only cohort objects (.rds), panel output
##                        folders and a few raw inputs are still local; see
##                        scripts/figures/README.md.
##
## Environment overrides: FCGL_DO_ROOT, FCGL_ROOT.
## Requires FCGL_FIGDIR (set by the block at the top of each script).

if (!exists("FCGL_REPO")) {
  FCGL_REPO <- normalizePath(file.path(FCGL_FIGDIR, "..", ".."), mustWork = FALSE)
  FCGL_DO_ROOT <- Sys.getenv("FCGL_DO_ROOT", "/omics/odcf/analysis/OE0538_projects/DO-0012")
  FCGL_ROOT <- Sys.getenv("FCGL_ROOT", file.path(FCGL_DO_ROOT, "fcgl_paper", "misc", "data"))
  .fcgl_map <- utils::read.csv(file.path(FCGL_FIGDIR, "fcgl_ported_paths.csv"),
                               stringsAsFactors = FALSE)

  fcgl_path <- function(...) {
    rel <- gsub("/+", "/", file.path(...))
    vapply(rel, function(r) {
      hit <- match(r, .fcgl_map$old_path)
      if (!is.na(hit)) return(file.path(FCGL_REPO, .fcgl_map$repo_path[hit]))
      if (startsWith(r, "fcgl_paper/")) return(file.path(FCGL_ROOT, sub("^fcgl_paper/", "", r)))
      file.path(FCGL_DO_ROOT, r)
    }, "", USE.NAMES = FALSE)
  }
}

## Read a published spreadsheet sheet from its tracked CSV conversion. The CSVs hold
## the sheet's cells as text (no header row); this mirrors
## readxl::read_excel(path, sheet, skip, col_names) for the calls in these scripts:
## blank leading rows are dropped, `skip` rows are removed, the next row becomes the
## header when col_names = TRUE (else columns are named ...1, ...2), and column
## types are guessed with readr::type_convert().
if (!exists("fcgl_read_sheet")) {
  fcgl_read_sheet <- function(path, sheet = NULL, skip = 0, col_names = TRUE) {
    if (grepl("<sheet>", path, fixed = TRUE))
      path <- sub("<sheet>", gsub(" ", "_", sheet), path, fixed = TRUE)
    x <- utils::read.csv(path, header = FALSE, colClasses = "character",
                         na.strings = "", check.names = FALSE, encoding = "UTF-8")
    blank <- rowSums(!is.na(x)) == 0
    if (any(!blank)) x <- x[seq(which(!blank)[1], nrow(x)), , drop = FALSE]
    if (skip > 0) x <- x[-seq_len(skip), , drop = FALSE]
    if (col_names) {
      nm <- unlist(x[1, ], use.names = FALSE)
      nm[is.na(nm)] <- paste0("...", which(is.na(nm)))
      x <- x[-1, , drop = FALSE]
      names(x) <- nm
    } else {
      names(x) <- paste0("...", seq_along(x))
    }
    rownames(x) <- NULL
    tibble::as_tibble(readr::type_convert(x, col_types = readr::cols(), na = c("", "NA")))
  }
}
