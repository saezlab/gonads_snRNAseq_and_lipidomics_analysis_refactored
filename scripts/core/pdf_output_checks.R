#' Fail loudly when a PDF this repository just wrote contains no page
#'
#' R's `pdf()` device closes happily on a file where nothing was ever drawn. The
#' result is a structurally valid PDF -- xref, trailer and `%%EOF` all present --
#' whose page tree reads `/Type /Pages /Kids [ ] /Count 0`. At 8 x 10 inches that
#' is exactly 3,611 bytes of device preamble and no figure. Nothing downstream
#' complains: the file opens, hashes, copies and commits like any other.
#'
#' This has bitten the repository twice, both times the same way. `pheatmap()`
#' called unqualified while `ComplexHeatmap` is attached resolves to
#' `ComplexHeatmap::pheatmap()`, which returns a `HeatmapList` and draws only
#' when that object is printed. A `source()`d script does not auto-print, and a
#' call inside a braced block is not auto-printed even at the console, so the
#' value is discarded and the device receives nothing:
#'
#'   * `variance_explained_pheatmap.pdf` (Workflow 04) was empty from the day it
#'     entered the repository in December 2025 until December 2026 -- through a
#'     layout freeze and three whole-repository re-runs. See
#'     `docs/corrections/2026-12-23_variance_explained_pheatmap_no_page.md`,
#'     which closes by noting that "no validator in the repository opens a
#'     committed PDF" and that a page-count assertion would have caught it.
#'   * `lipid_only_summary_heatmap.pdf` (Workflow 06) was written empty hours
#'     later, on 23 December 2026, by the same mechanism.
#'
#' Call this straight after `dev.off()`, so a figure that failed to draw stops
#' the run where it was written instead of being promoted into `results/current/`.
#'
#' @param path Path to the PDF that has just been closed.
#' @param what Optional human-readable name used in the error message.
#' @return `path`, invisibly, when the file holds at least one page.
assert_pdf_has_page <- function(path, what = NULL) {
  label <- if (is.null(what)) basename(path) else what

  if (!file.exists(path)) {
    stop("No PDF was written for ", label, ": ", path, call. = FALSE)
  }

  size <- file.info(path)$size
  if (is.na(size) || size == 0) {
    stop("The PDF written for ", label, " is empty (0 bytes): ", path,
         call. = FALSE)
  }

  bytes <- readBin(path, what = "raw", n = min(size, 64e6))
  # rawToChar() refuses embedded nuls, which binary PDF streams are full of.
  bytes[bytes == as.raw(0L)] <- as.raw(32L)
  text <- rawToChar(bytes)
  Encoding(text) <- "bytes"

  if (!grepl("%PDF", substr(text, 1L, 1024L), fixed = TRUE)) {
    stop("The file written for ", label, " is not a PDF: ", path, call. = FALSE)
  }

  tree <- regexpr("/Type\\s*/Pages\\b[^>]*", text, perl = TRUE)
  if (tree > 0L) {
    dict <- regmatches(text, tree)
    count <- regmatches(dict, regexpr("/Count\\s+[0-9]+", dict, perl = TRUE))
    if (length(count) == 1L && as.integer(sub("\\D+", "", count)) == 0L) {
      stop("The PDF written for ", label, " has no page (/Count 0): ", path,
           "\n  Nothing was drawn on the device between pdf() and dev.off().",
           "\n  If this is a pheatmap, call it as pheatmap::pheatmap(): an",
           "\n  unqualified pheatmap() resolves to ComplexHeatmap's version,",
           "\n  which draws only when its return value is printed.",
           call. = FALSE)
    }
  } else if (!grepl("/Type\\s*/Page\\b", text, perl = TRUE) &&
             !grepl("/ObjStm|/XRef", text, perl = TRUE)) {
    stop("The PDF written for ", label, " has no page tree: ", path,
         call. = FALSE)
  }

  invisible(path)
}
