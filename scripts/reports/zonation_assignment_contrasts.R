#!/usr/bin/env Rscript
# Compare the zonation contrasts of the two hepatocyte assignments: Cyp2e1/Cyp2f2 (original) and the
# 57-marker score (alternate). Writes B1_contrast_comparison.csv and B1_per_gene_tstats.csv.gz for
# the FCG, gonadectomy and CF453 diet cohorts; the FCG files are the source of Figure S14B and Table S23.
#
#   Rscript scripts/reports/zonation_assignment_contrasts.R --output=FRESH_DIR
#
# Inputs: zone-level pseudobulk counts in data/RNA/cell_type_counts/ and data/RNA/pseudobulk_csv/.
args <- commandArgs(TRUE)
if (length(args) != 1L || !grepl("^--output=.+", args)) stop("Usage: --output=FRESH_DIR")
output <- sub("^--output=", "", args)
if (file.exists(output)) stop("Choose a fresh output directory: ", output)
suppressPackageStartupMessages({ library(edgeR); library(limma); library(dplyr); library(tibble) })
source("scripts/core/cell_type_counts.R")

FDR <- 0.05

cohorts <- list(
  fcg = c(original = "cell_type_counts/fcg_two_marker_zonation", alternate = "pseudobulk_csv/current_fcg_zonation"),
  gdx = c(original = "cell_type_counts/gdx_two_marker_zonation", alternate = "pseudobulk_csv/current_gdx_zonation"),
  cf453 = c(original = "pseudobulk_csv/historical_wdsd_zonation", alternate = "pseudobulk_csv/current_wdsd_zonation"))

zone_counts <- function(folder) {
  folder <- file.path("data/RNA", folder)
  if (file.exists(file.path(folder, "counts_part001.csv"))) {
    counts <- utils::read.csv(file.path(folder, "counts_part001.csv"), check.names = FALSE)
    profiles <- utils::read.csv(file.path(folder, "metadata_part001.csv"), check.names = FALSE)
    stopifnot(identical(names(counts)[-1L], profiles$.profile_id))
    genes <- counts[[1L]]
    counts <- as.matrix(counts[, -1L])
    rownames(counts) <- genes
  } else {
    x <- ctc_read(basename(folder))
    counts <- x$counts
    profiles <- x$profiles
  }
  id <- intersect(c("sample_name", "cf453_id"), names(profiles))
  group <- intersect(c("gonadal_type", "group"), names(profiles))
  list(counts = counts, id = as.character(profiles[[id]]),
    zone = factor(profiles$zonation_type, levels = c("Periportal", "Pericentral")), grp = gsub("_", "-", profiles[[group]]))
}

# Zonation, group and their interaction, with the animal as the blocking factor.
fit_pb <- function(d) {
  # keep only animals contributing both compartments, so the block structure is
  # balanced and duplicateCorrelation is estimable
  keep <- d$id %in% names(which(table(d$id) == 2))
  if (!all(keep)) message("  dropping ", sum(!keep), " unpaired profiles")
  d$counts <- d$counts[, keep, drop = FALSE]
  d$id     <- d$id[keep]
  d$zone   <- droplevels(d$zone[keep])
  d$grp    <- d$grp[keep]

  # group labels go into design column names, so they must be syntactically
  # valid - a "-" would otherwise be read as subtraction by makeContrasts
  glab <- make.names(d$grp)
  stopifnot(!anyDuplicated(unique(data.frame(d$grp, glab))$glab))   # no label collision

  grp_cell <- factor(paste(as.character(d$zone), glab, sep = "_"))
  design <- model.matrix(~ 0 + grp_cell)
  colnames(design) <- levels(grp_cell)

  y <- DGEList(d$counts); y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  v  <- voom(y, design)
  cr <- duplicateCorrelation(v, design, block = d$id)
  v  <- voom(y, design, block = d$id, correlation = cr$consensus)
  cr <- duplicateCorrelation(v, design, block = d$id)
  fit <- lmFit(v, design, block = d$id, correlation = cr$consensus)

  G    <- sort(unique(glab))
  cell <- function(z, g) paste(z, g, sep = "_")
  stopifnot(all(c(cell("Pericentral", G), cell("Periportal", G)) %in% colnames(design)))

  # makeContrasts uses non-standard evaluation, so the contrasts are built as
  # strings and passed through `contrasts =`
  ctr <- c(zonation = sprintf("(%s)/%d - (%s)/%d",
                              paste(cell("Periportal",  G), collapse = " + "), length(G),
                              paste(cell("Pericentral", G), collapse = " + "), length(G)))
  for (g in G) {
    ctr[paste0("zonation_", g)] <- sprintf("%s - %s", cell("Periportal", g), cell("Pericentral", g))
  }
  for (p in utils::combn(G, 2, simplify = FALSE)) {
    a <- p[1]; b <- p[2]; tag <- paste0(b, "_vs_", a)
    ctr[tag] <- sprintf("(%s + %s)/2 - (%s + %s)/2",
                        cell("Pericentral", b), cell("Periportal", b),
                        cell("Pericentral", a), cell("Periportal", a))
    ctr[paste0(tag, "_in_PC")] <- sprintf("%s - %s", cell("Pericentral", b), cell("Pericentral", a))
    ctr[paste0(tag, "_in_PP")] <- sprintf("%s - %s", cell("Periportal",  b), cell("Periportal",  a))
    ctr[paste0(tag, "_interaction")] <- sprintf("(%s - %s) - (%s - %s)",
                                                cell("Periportal", b), cell("Pericentral", b),
                                                cell("Periportal", a), cell("Pericentral", a))
  }

  cm <- makeContrasts(contrasts = ctr, levels = design)
  colnames(cm) <- names(ctr)

  f2 <- eBayes(contrasts.fit(fit, cm))
  setNames(lapply(colnames(cm),
                  function(k) topTable(f2, coef = k, number = Inf, sort.by = "none")),
           colnames(cm))
}

for (cohort in names(cohorts)) {
  original <- fit_pb(zone_counts(cohorts[[cohort]][["original"]]))
  alternate <- fit_pb(zone_counts(cohorts[[cohort]][["alternate"]]))
  stopifnot(identical(names(original), names(alternate)))
  summary <- bind_rows(lapply(names(original), function(k) {
    a <- original[[k]]
    b <- alternate[[k]]
    g <- intersect(rownames(a), rownames(b))
    sa <- rownames(a)[a$adj.P.Val < FDR]
    sb <- rownames(b)[b$adj.P.Val < FDR]
    tibble(contrast = k, n_tested_old = nrow(a), n_tested_new = nrow(b), n_shared_tested = length(g),
      n_sig_old = length(sa), n_sig_new = length(sb), n_sig_both = length(intersect(sa, sb)),
      jaccard = round(length(intersect(sa, sb)) / max(length(union(sa, sb)), 1), 3),
      r_t = round(cor(a[g, "t"], b[g, "t"]), 3), r_logFC = round(cor(a[g, "logFC"], b[g, "logFC"]), 3),
      sign_agreement = round(mean(sign(a[g, "t"]) == sign(b[g, "t"])), 3))
  }))
  per_gene <- bind_rows(lapply(names(original), function(k) {
    a <- original[[k]]
    b <- alternate[[k]]
    g <- intersect(rownames(a), rownames(b))
    tibble(gene = g, contrast = k, t_original = a[g, "t"], t_alternate = b[g, "t"],
      fdr_original = a[g, "adj.P.Val"], fdr_alternate = b[g, "adj.P.Val"])
  }))
  folder <- file.path(output, "04_pericentral_and_periportal_hepatocyte_bias/zonation_assignment_comparison", cohort)
  dir.create(folder, recursive = TRUE)
  utils::write.csv(summary, file.path(folder, "B1_contrast_comparison.csv"), row.names = FALSE)
  utils::write.csv(per_gene, gzfile(file.path(folder, "B1_per_gene_tstats.csv.gz")), row.names = FALSE)
}
