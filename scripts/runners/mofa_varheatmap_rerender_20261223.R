#' 23 Dec 2026: re-render variance_explained_pheatmap.pdf, which was committed with no page.
#'
#' de63f2d fixed the producer (ComplexHeatmap masks pheatmap() with a version that draws only
#' when printed, so the unqualified call left a PDF with /Count 0) but said in its own message
#' that "the tracked PDF still needs re-rendering". This does that re-render, into a directory
#' given on the command line; promote_run_20261222.py then copies it over the release file.
#'
#' The figure is NOT redrawn from a copy of the plotting code. Workflow 04 cannot be pointed at
#' another output directory, and running it in place would rewrite the rest of the 03_* release,
#' so this evaluates the producer's own lines out of the workflow source, with only the
#' hard-coded output path redirected. Two consequences that are the point of doing it this way:
#' the drawing code cannot drift from the workflow's, and the ComplexHeatmap attach that caused
#' the bug is still in the evaluated range, so a return of the masking would again produce an
#' empty PDF here rather than passing silently.
#'
#' Usage (repository root):
#'   Rscript scripts/runners/mofa_varheatmap_rerender_20261223.R OUT_DIR [MODEL_DIR]
#' OUT_DIR receives factor_analysis/variance_explained_pheatmap.pdf, laid out as the release is.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: mofa_varheatmap_rerender_20261223.R OUT_DIR [MODEL_DIR]")
out_dir <- normalizePath(args[1], mustWork = TRUE)
model_dir <- if (length(args) >= 2L) args[2] else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/RNA"

workflow <- "scripts/workflows/04_mofa_integration.R"
# Section 5b of the workflow, from the ComplexHeatmap attach to the dev.off() that closes the
# pheatmap device: the library calls, the R2 matrix preparation and the pheatmap call itself.
src <- readLines(workflow)
first <- grep("^    library\\(ComplexHeatmap\\)$", src)
last <- grep("^    # Compute gonadal enrichment using decoupleR$", src)
stopifnot(length(first) == 1L, length(last) == 1L, first < last)
block <- src[first:(last - 1L)]
# Trailing part of the block after the pheatmap device is closed is not ours to run.
end <- tail(grep("^    dev\\.off\\(\\)$", block), 1L)
stopifnot(length(end) == 1L)
block <- block[seq_len(end)]
stopifnot(
  any(grepl("pheatmap::pheatmap\\(r2_per_factor,", block)),
  sum(grepl("^    pdf\\(", block)) == 1L
)

released <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/factor_analysis/variance_explained_pheatmap.pdf"
target <- file.path(out_dir, "factor_analysis", "variance_explained_pheatmap.pdf")
dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
stopifnot(sum(grepl(released, block, fixed = TRUE)) == 1L)
block <- sub(released, target, block, fixed = TRUE)

cat("Workflow:", workflow, "lines", first, "-", first + end - 1L, "\n")
cat("Model dir:", model_dir, "\n")
cat("Output:   ", target, "\n\n")

suppressPackageStartupMessages({
  library(MOFA2)
  library(pheatmap)
})
model <- load_model(file.path(model_dir, "mofa_res_12factor.hdf5"))
cat("Model loaded: factors", get_dimensions(model)$K, "views",
    paste(views_names(model), collapse = ", "), "\n\n")

eval(parse(text = paste(block, collapse = "\n")), envir = environment())

size <- file.info(target)$size
# A PDF is binary and contains nul bytes, so the page check works on the raw vector.
# This is the defect being fixed: the committed file had /Count 0, no /Type /Page and no
# /Contents, which is what an undrawn pheatmap() leaves behind.
bytes <- readBin(target, "raw", size)
count <- grepRaw("/Count [1-9]", bytes, value = TRUE)
pages <- length(grepRaw("/Type /Page /", bytes, all = TRUE))
contents <- length(grepRaw("/Contents ", bytes, all = TRUE))
cat("\nWrote", target, size, "bytes;", rawToChar(count),
    "; /Type /Page objects:", pages, "; /Contents:", contents, "\n")
if (!length(count) || pages < 1L || contents < 1L) {
  stop("re-render produced a PDF with no page")
}
