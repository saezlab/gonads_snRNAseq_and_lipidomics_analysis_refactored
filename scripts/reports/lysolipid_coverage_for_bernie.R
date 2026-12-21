# Lysolipid coverage across every primary-hepatocyte lipidomics run, 2025 and 2026.
#
# NOT a manuscript panel. Made for Bernie, who asked whether Mariana's earlier extractions
# gave better coverage of LPS and other polar lysolipids than the 2026 runs, which use the
# same biphasic protocol. Output therefore goes to misc/, never to results/figure_panels/.
#
# Counts annotated species per lysolipid class in each delivery, and the share of total signal
# they carry. Species counts, not intensities, are compared between runs: these are different
# experiments on different cells, and slide-scanner-style absolute comparison would be wrong.
#
# Usage: Rscript scripts/reports/lysolipid_coverage_for_bernie.R [output_dir]

suppressPackageStartupMessages({ library(ggplot2) })

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else "../misc/records/bernie_lysolipid_coverage_20261221"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

M <- "data/metabolomics"
LYSO <- c("LPC", "LPE", "LPI", "LPS", "LPG", "LPA")

lipid_class <- function(name) {
  n <- sub("\\|.*$", "", as.character(name))
  n <- trimws(sub("\\*$", "", n))
  sub("^([A-Za-z0-9]+(?: [OP]-)?)[ (].*$", "\\1", n)
}

read_msdial <- function(path) {
  if (!file.exists(path)) return(NULL)
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  cls <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
  tab <- utils::read.delim(text = lines[-(1:4)], check.names = FALSE, quote = "",
                           stringsAsFactors = FALSE)
  tab <- tab[nzchar(tab[["Metabolite name"]]) & !startsWith(tab[["Metabolite name"]], "IS"), , drop = FALSE]
  first <- match("MS/MS spectrum", names(tab)) + 1L
  keep <- which(seq_along(cls) >= first & !(cls %in% c("", "QC", "Blank")))
  v <- suppressWarnings(as.matrix(tab[, intersect(keep, seq_len(ncol(tab))), drop = FALSE]))
  storage.mode(v) <- "double"
  list(name = tab[["Metabolite name"]], values = v)
}

read_mariana <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  v <- suppressWarnings(as.matrix(d[, -1L, drop = FALSE])); storage.mode(v) <- "double"
  list(name = d[["Metabolite name"]], values = v)
}

tally <- function(x, dataset, mode) {
  if (is.null(x)) return(NULL)
  cl <- lipid_class(x$name)
  tot <- median(colSums(x$values, na.rm = TRUE))
  do.call(rbind, lapply(LYSO, function(k) {
    m <- cl == k
    data.frame(dataset = dataset, mode = mode, class = k, n_species = sum(m),
      share_pct = if (tot > 0) 100 * median(colSums(x$values[m, , drop = FALSE], na.rm = TRUE)) / tot else NA_real_,
      total_features = length(x$name), stringsAsFactors = FALSE)
  }))
}

rows <- list()
for (f in c("20250319", "20250325", "20250423")) {
  p <- file.path(M, sprintf("lipidomics_%stransfections.csv", f))
  rows[[length(rows) + 1L]] <- tally(read_mariana(p), paste("Mariana", f), "pos+neg")
}
runs <- list(
  c("Exp1 sorted (2026-11-06)", file.path(M, "spatial_sorting/20261106_Lipidomics_Hepatocytes_Exp1")),
  c("Exp2 CSB334 (2026-11-11)", file.path(M, "enzyme_knockdown/20261111_Lipidomics_Hepatocytes_Exp2")),
  c("Exp3 CSB335 (2026-11-13)", file.path(M, "lipid_treatment/20261113_Lipidomics_Hepatocytes_Exp3")),
  c("Exp4 CSB336 (2026-11-19)", file.path(M, "enzyme_knockdown/20261119_Lipidomics_Hepatocytes_Exp4")))
for (r in runs) for (mode in c("neg", "pos")) {
  p <- file.path(r[2], mode, "RawData/RawData_curated_raw.txt")
  rows[[length(rows) + 1L]] <- tally(read_msdial(p), r[1], mode)
}
cov <- do.call(rbind, rows)
stopifnot(nrow(cov) > 0)
write.csv(cov, file.path(out_dir, "lysolipid_coverage.csv"), row.names = FALSE)

cov$class <- factor(cov$class, levels = LYSO)
cov$label <- ifelse(cov$mode == "pos+neg", cov$dataset, paste0(cov$dataset, " [", cov$mode, "]"))
cov$label <- factor(cov$label, levels = rev(unique(cov$label)))

p1 <- ggplot(cov, aes(class, label, fill = n_species)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = n_species), size = 2.6,
            colour = ifelse(cov$n_species > max(cov$n_species) / 2, "white", "black")) +
  scale_fill_gradient(low = "grey92", high = "grey20", guide = "none") +
  labs(x = NULL, y = NULL, title = "Annotated lysolipid species per delivery",
       subtitle = "Primary mouse hepatocytes; same biphasic extraction throughout") +
  theme_minimal(base_size = 8) +
  theme(panel.grid = element_blank(), plot.title = element_text(size = 9, face = "bold"),
        plot.subtitle = element_text(size = 7.5))

sub <- cov[cov$class %in% c("LPS", "LPI", "LPG"), ]
p2 <- ggplot(sub, aes(class, share_pct)) +
  geom_col(fill = "grey45", width = 0.65) +
  facet_wrap(~ label, nrow = 2) +
  labs(x = NULL, y = "share of total signal (%)",
       title = "Polar lysolipid classes: share of signal") +
  theme_minimal(base_size = 8) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 6.5),
        plot.title = element_text(size = 9, face = "bold"))

pdf(file.path(out_dir, "lysolipid_coverage.pdf"), width = 7.1, height = 9.4)
print(p1); print(p2)
dev.off()

cat("deliveries:", length(unique(cov$dataset)), "\n")
print(xtabs(n_species ~ dataset + class, cov))
cat("\nWrote ", normalizePath(out_dir), "/lysolipid_coverage.pdf\n", sep = "")
