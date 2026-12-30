#!/usr/bin/env Rscript
# Workflow 55: do the Four Core Genotypes (FCG) results recur in the other cohorts of the paper?
#
# Lipid sex effects, gene and transcription factor sex effects, the enrichment of
# lipid-metabolic enzymes among sex-biased features, and zonation with its sex dependence, each
# in every adult cohort that has the measurement. Feature sets and thresholds are fixed from FCG,
# and every p value permutes samples. Rules and limits: docs/workflow_plans/55_cross_cohort_conservation.md.
#
# Usage: Rscript scripts/workflows/55_cross_cohort_conservation.R [--output=results/current] [--cores=8]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(limma))
source("scripts/core/lipid_crosswalk.R")
source("scripts/core/lipid_classes.R")
source("scripts/core/cyp2c38_models.R")
source("scripts/core/cyp2c38_protein_pairing.R")

args <- commandArgs(TRUE)
if (length(args) && !all(grepl("^--(output|cores)=.+$", args))) stop("Usage: [--output=DIR] [--cores=N]", call. = FALSE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub("^--[a-z]+=", "", hit[[1L]]) else default
}
ROOT <- opt("output", "results/current")
CORES <- as.integer(opt("cores", "8"))
FDR <- 0.05
STRONG_T <- 5.4
MIN_REGULON <- 20L
CUR <- "results/current"
SECTIONS <- c(lipids = "01_gonadal_sex_and_hepatic_lipid_homeostasis",
  genes = "02_gonadal_sex_and_hepatocyte_gene_expression",
  enzymes = "03_gonadal_sex_biased_regulatory_circuitry",
  zonation = "04_pericentral_and_periportal_hepatocyte_bias")
section_path <- function(key, ...) file.path(CUR, SECTIONS[[key]], ...)
write_out <- function(d, key, name) {
  dir <- file.path(ROOT, SECTIONS[[key]], "cross_cohort_conservation")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  numeric_columns <- vapply(d, is.double, logical(1L))
  d[numeric_columns] <- lapply(d[numeric_columns], signif, digits = 6L)
  utils::write.csv(d, file.path(dir, name), row.names = FALSE)
  message("wrote ", file.path(dir, name), " (", nrow(d), " rows)")
}
run <- function(x, f) {
  out <- parallel::mclapply(x, f, mc.cores = CORES)
  failed <- vapply(out, inherits, logical(1L), "try-error")
  if (any(failed)) stop(names(x)[failed][1L], ": ", out[failed][[1L]], call. = FALSE)
  out
}

# ---------------------------------------------------------------- permutation machinery --
# Every way of choosing which samples are male, the observed one first.
relabellings <- function(male) {
  sets <- utils::combn(length(male), sum(male))
  m <- matrix(0, length(male), ncol(sets))
  m[cbind(as.vector(sets), rep(seq_len(ncol(sets)), each = sum(male)))] <- 1
  observed <- which(colSums(m == as.integer(male)) == length(male))
  stopifnot(length(observed) == 1L)
  cbind(m[, observed], m[, -observed, drop = FALSE])
}

# The two-group limma fit, as its observed statistics and as a function giving the moderated t of
# any set of relabellings at once. Weights are those of the observed fit; NA has weight zero. The
# variance prior is that of the observed fit, which leaves the first column equal to limma's own t.
two_group <- function(y, male, weights = NULL) {
  fit <- eBayes(lmFit(y, stats::model.matrix(~ as.integer(male)), weights = weights))
  w <- if (is.null(weights)) matrix(1, nrow(y), ncol(y)) else weights
  w[is.na(y)] <- 0
  y0 <- y
  y0[is.na(y)] <- 0
  wy <- w * y0
  total_w <- rowSums(w); total_wy <- rowSums(wy); total_wyy <- rowSums(wy * y0)
  df <- fit$df.residual; prior <- fit$df.prior
  t_of <- function(labels) {
    w1 <- w %*% labels; w0 <- total_w - w1
    m1 <- (wy %*% labels) / w1; m0 <- (total_wy - wy %*% labels) / w0
    rss <- pmax(total_wyy - w1 * m1^2 - w0 * m0^2, 0)
    s2 <- if (all(is.infinite(prior))) fit$s2.prior else (prior * fit$s2.prior + rss) / (prior + df)
    out <- (m1 - m0) / sqrt(s2 * (1 / w1 + 1 / w0))
    out[!is.finite(out)] <- NA
    out
  }
  usable <- is.finite(fit$t[, 2L])
  first <- t_of(matrix(as.numeric(male)))[, 1L]
  stopifnot("the permutation statistic is not limma's own moderated t" =
    max(abs(first[usable] - fit$t[usable, 2L])) < 1e-6)
  list(table = data.frame(id = rownames(y), effect = fit$coefficients[, 2L], t = fit$t[, 2L],
    p = fit$p.value[, 2L], fdr = stats::p.adjust(fit$p.value[, 2L], "BH"), row.names = NULL), t_of = t_of)
}

# A statistic (named vector per column of t) over every relabelling, in blocks.
permute <- function(fit, male, statistic, block = 200L) {
  labels <- relabellings(male)
  blocks <- split(seq_len(ncol(labels)), ceiling(seq_len(ncol(labels)) / block))
  do.call(cbind, lapply(blocks, function(j) statistic(fit$t_of(labels[, j, drop = FALSE]))))
}
null_summary <- function(row) c(chance = mean(row), chance_low = unname(stats::quantile(row, .025)),
  chance_high = unname(stats::quantile(row, .975)), p = mean(row >= row[1L] - 1e-12), relabellings = length(row))
NO_NULL <- c(chance = NA, chance_low = NA, chance_high = NA, p = NA, relabellings = NA)
agreement <- function(t, reference) colMeans(sign(t) == sign(reference), na.rm = TRUE)

# One comparison with FCG: set size, agreement, its chance level, and the correlation over all.
compare <- function(cohort, measure, set, x, reference, in_set, null = NO_NULL) {
  ok <- is.finite(x) & is.finite(reference)
  use <- ok & in_set
  data.frame(cohort = cohort, measure = measure, set = set, n_matched = sum(ok), n_set = sum(use),
    n_same = sum(sign(x[use]) == sign(reference[use])), pct_same = 100 * mean(sign(x[use]) == sign(reference[use])),
    chance_pct = 100 * null[["chance"]], chance_low_pct = 100 * null[["chance_low"]],
    chance_high_pct = 100 * null[["chance_high"]], p_permutation = null[["p"]], relabellings = null[["relabellings"]],
    r_all = stats::cor(x[ok], reference[ok]), r_set = stats::cor(x[use], reference[use]))
}

# ------------------------------------------------------------------------------- A. lipids --
# Sample columns of each lipid table, by sex. Two columns of one mouse (sorted fractions) are averaged.
LIPID_COHORTS <- list(
  "B6 38 wk" = c("b6_38wk_liver_csb343", "_male$", "_female$"),
  "Cyp2c38 WT" = c("cyp2c38ko_liver_20260609", "_M-Ctrl$", "_F-Ctrl$"),
  "Pnpla3 WT" = c("pnpla3ko_liver_20250424", "_Male-Ctrl$", "_Female-Ctrl$"),
  "GDX sham" = c("gdx_hormone_csb177", "_m_s_v$", "_f_s_v$"),
  "Sorted hepatocytes" = c("sorted_hepatocytes_exp1_20261106", "_M[1-5]_P[CP]$", "_M([6-9]|10)_P[CP]$"),
  "CF453 SD" = c("cf453_liver_diet_20260617", "_M-SD$", "_F-SD$"),
  "CF453 WD" = c("cf453_liver_diet_20260617", "_M-WD$", "_F-WD$"))

load_object <- function(path, name) { e <- new.env(); load(path, envir = e); e[[name]] }
fcg_lipids <- load_object(section_path("lipids", "lipidomic/ttop_full_list.RData"), "ttop_full_list")[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
stopifnot("FCG no longer has 648 sex-biased lipids of 1,069" = nrow(fcg_lipids) == 1069L && sum(fcg_lipids$adj.P.Val <= FDR) == 648L)
fcg_lipids$class <- harmonised_lipid_class(fcg_lipids$ID)
crosswalk <- lipid_crosswalk_table()

read_lipids <- function(spec) {
  d <- utils::read.csv(sprintf("data/metabolomics/%s_merged.csv", spec[1L]), check.names = FALSE)
  columns <- names(d)[(which(names(d) == "n_features_merged") + 1L):ncol(d)]
  columns <- columns[grepl(spec[2L], columns) | grepl(spec[3L], columns)]
  x <- as.matrix(d[, columns])
  keep <- d$qc_cv_percent <= 30 & rowSums(!is.finite(x) | x <= 0) == 0L
  x <- log2(x[keep, , drop = FALSE])
  rownames(x) <- lipid_crosswalk_names(spec[1L], d$lipid[keep], cw = crosswalk)
  mouse <- sub("_P[CP]$", "", sub("^[0-9]+_(M[0-9]+_P[CP])$", "\\1", columns))
  male <- tapply(grepl(spec[2L], columns), mouse, all)
  x <- vapply(names(male), function(m) rowMeans(x[, mouse == m, drop = FALSE]), numeric(nrow(x)))
  list(x = x, male = as.vector(male))
}

lipid_run <- run(LIPID_COHORTS, function(spec) {
  z <- read_lipids(spec)
  z$x <- z$x[rownames(z$x) %in% fcg_lipids$ID, , drop = FALSE]
  reference <- fcg_lipids[match(rownames(z$x), fcg_lipids$ID), ]
  biased <- reference$adj.P.Val <= FDR
  fit <- two_group(z$x, z$male)
  null <- permute(fit, z$male, function(t) rbind(agreement(t[biased, , drop = FALSE], reference$logFC[biased])))
  list(male = z$male, reference = reference, biased = biased, table = fit$table, null = null_summary(null[1L, ]))
})
lipid_summary <- do.call(rbind, lapply(names(lipid_run), function(k) with(lipid_run[[k]], {
  row <- compare(k, "lipid sex effect (log2FC)", "FCG FDR <= 0.05", table$effect, reference$logFC, biased, null)
  members <- table(reference$class)
  shown <- names(members)[members >= 5L]
  by_class <- function(v) vapply(shown, function(cl) mean(v[reference$class == cl]), 0)
  a <- by_class(table$effect); b <- by_class(reference$logFC)
  cbind(row, males = sum(male), females = sum(!male), cohort_significant = sum(table$fdr <= FDR),
    n_classes = length(shown), classes_same = sum(sign(a) == sign(b)), r_classes = stats::cor(a, b))
})))
lipid_points <- do.call(rbind, lapply(names(lipid_run), function(k) with(lipid_run[[k]],
  data.frame(cohort = k, lipid = reference$ID, class = reference$class, fcg_log2fc = reference$logFC,
    fcg_fdr = reference$adj.P.Val, cohort_log2fc = table$effect, cohort_t = table$t, cohort_fdr = table$fdr))))
write_out(lipid_summary, "lipids", "lipid_summary.csv")
write_out(lipid_points, "lipids", "lipid_points.csv")
print(lipid_summary[c("cohort", "n_matched", "n_set", "pct_same", "chance_low_pct", "chance_high_pct", "p_permutation", "r_all", "classes_same", "n_classes")], digits = 3)

# ------------------------------------------------------------------- B, C. genes and proteins --
read_counts <- function(path, id) {
  d <- utils::read.csv(path, check.names = FALSE)
  m <- as.matrix(d[, names(d) != id]); rownames(m) <- d[[id]]; m
}
voom_fit <- function(counts, male) {
  design <- stats::model.matrix(~ male)
  y <- edgeR::DGEList(counts)
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE])
  v <- voom(y, design)
  w <- v$weights; dimnames(w) <- dimnames(v$E)
  c(two_group(v$E, male, w), list(male = male))
}
sorted_counts <- function() {
  d <- utils::read.delim("data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv", check.names = FALSE)
  rowsum(as.matrix(d[, -(1:2)]), d$gene_name)
}
load_gene_cohort <- list(
  "GDX sham" = function() {
    m <- read_counts("data/RNA/cell_type_counts/gdx_cell_types/counts.csv", "gene")
    m <- m[, grepl("_Hepatocytes_[mf]-s-v$", colnames(m))]
    voom_fit(m, grepl("_m-s-v$", colnames(m)))
  },
  "Sorted hepatocytes" = function() {
    m <- sorted_counts()
    m <- t(rowsum(t(m), sub("_P[CP]$", "", colnames(m))))
    voom_fit(m, colnames(m) %in% paste0("M", 1:5))
  },
  "CF453 SD" = function() cf453_genes("sd"),
  "CF453 WD" = function() cf453_genes("wd"),
  "Pnpla3 WT" = function() {
    d <- utils::read.csv(section_path("zonation", "pnpla3_zonation/sex_contrast_controls_hepatocytes.csv"))
    list(table = data.frame(id = d$gene, effect = d$logFC, t = d$t, p = d$P.Value, fdr = d$adj.P.Val))
  },
  "TMT proteome" = function() {
    d <- utils::read.csv("data/proteomics/wt_liver_proteomics.csv")
    d <- d[!grepl("contam", d$protein), ]
    d <- d[!d$gene %in% d$gene[duplicated(d$gene)], ]
    x <- as.matrix(d[, grep("^(male|female)_rep|^no_sample_", names(d))]); rownames(x) <- d$gene
    x[x == 0] <- NA
    x <- suppressMessages(vsn::predict(vsn::vsnMatrix(x), x))
    x <- x[, grepl("^(male|female)_rep", colnames(x))]
    c(two_group(x, startsWith(colnames(x), "male")), list(male = startsWith(colnames(x), "male"),
      saved = utils::read.csv(section_path("genes", "pseudobulk/proteomics_differential_results.csv"))[c("ID", "t")]))
  },
  "Cyp2c38 WT proteome" = function() {
    z <- wp1_pairing_protein()
    key <- z$key[z$key$genotype == "WT", ]
    y <- z$y[, key$sample_id]; male <- key$sex == "M"
    y <- y[rowMeans(!is.na(y[, male])) >= .75 | rowMeans(!is.na(y[, !male])) >= .75, ]
    c(two_group(y, male), list(male = male,
      saved = utils::read.csv("results/revision_controls/enzyme_protein_second_proteome/p4562_wt_differential.csv")[c("ID", "t")]))
  })
cf453_genes <- function(diet) {
  m <- read_counts("data/RNA/pseudobulk_csv/wdsd_hepatocytes/counts_part001.csv", ".feature_id")
  m <- m[, grepl(paste0("male-", diet, "$"), colnames(m))]
  voom_fit(m, grepl(paste0("_male-", diet, "$"), colnames(m)))
}

fcg_genes <- utils::read.csv(section_path("genes", "pseudobulk/ttop_full_long.csv"))
fcg_genes <- fcg_genes[fcg_genes$contrast == "Testes vs Ovaries" & fcg_genes$cell_type == "Hepatocytes", ]
fcg_t <- utils::read.csv(section_path("genes", "pseudobulk/tval_full_df.csv"), check.names = FALSE)
fcg_genes$t <- fcg_t[["Testes vs Ovaries_tval_Hepatocytes"]][match(fcg_genes$gene, fcg_t$ID)]
stopifnot("FCG no longer has 4,103 sex-biased hepatocyte genes" = sum(fcg_genes$adj.P.Val < FDR) == 4103L,
  !anyNA(fcg_genes$t), all(sign(fcg_genes$t) == sign(fcg_genes$logFC)))
background <- utils::read.csv(section_path("enzymes", "enzyme_panel_expanded/source_data/enzyme_sex_bias_by_group_background.csv"))
stopifnot(nrow(background) == 13827L, sum(background$in_panel) == 324L)
panel <- background$gene[background$in_panel]

# Regulons as the Methods give them: CollecTRI, with the curated ESR1 and AR target sets.
hormone <- utils::read.csv("support/Gonadal_Hormone_Genes.csv")
hormone$source <- gsub("AR", "Ar", gsub("ESR1", "Esr1", gsub("_spec", "", hormone$source)))
regulons <- load_object("support/TF_regulons.RData", "TF_regulons")
regulons <- regulons[stats::complete.cases(regulons) & !regulons$source %in% c("Ar", "Esr1"), ]
regulons <- rbind(regulons, hormone[names(regulons)])
regulons <- regulons[!duplicated(regulons[c("source", "target")]), ]
regulon_matrix <- function(genes) {
  r <- regulons[regulons$target %in% genes, ]
  r <- r[r$source %in% names(which(table(r$source) >= MIN_REGULON)), ]
  m <- matrix(0, length(genes), length(unique(r$source)), dimnames = list(genes, sort(unique(r$source))))
  m[cbind(r$target, r$source)] <- r$mor
  scale(m)
}
# decoupleR's univariate linear model: the t statistic of the slope of the gene statistic on the
# regulon weight, computed for many columns at once from the correlation.
ulm_scores <- function(m, t) {
  r <- crossprod(m, scale(t)) / (nrow(t) - 1)
  r * sqrt((nrow(t) - 2) / (1 - r^2))
}
fcg_matrix <- matrix(fcg_genes$t, dimnames = list(fcg_genes$gene, "FCG"))
fcg_regulons <- regulon_matrix(fcg_genes$gene)
fcg_tf <- ulm_scores(fcg_regulons, fcg_matrix)[, 1L]
check <- decoupleR::run_ulm(fcg_matrix, regulons, minsize = MIN_REGULON)
stopifnot("the fast score is not decoupleR's own" = max(abs(fcg_tf[check$source] - check$score)) < 1e-6)
fcg_tf_fdr <- stats::p.adjust(2 * stats::pt(-abs(fcg_tf), nrow(fcg_genes) - 2), "BH")

gene_run <- run(load_gene_cohort, function(load) {
  fit <- load()
  d <- fit$table[is.finite(fit$table$t), ]
  if (!is.null(fit$saved)) {
    both <- merge(d, fit$saved, by.x = "id", by.y = "ID")
    stopifnot("a proteome fit no longer matches the saved one" = nrow(both) > 6000L && stats::cor(both$t.x, both$t.y) > .999)
  }
  shared <- d$id %in% fcg_genes$gene
  g <- fcg_genes[match(d$id[shared], fcg_genes$gene), ]
  biased <- g$adj.P.Val < FDR; strong <- biased & abs(g$t) > STRONG_T
  effect_05 <- biased & abs(g$logFC) > .5   # the 1,708-gene set of the 29 December check, for comparison only
  # Regulons are scored on every gene of the cohort; a protein never seen in one sex has no t.
  m <- regulon_matrix(d$id)
  tfs <- intersect(colnames(m), names(fcg_tf))
  tf <- ulm_scores(m[, tfs], as.matrix(d$t))[, 1L]
  tf_set <- fcg_tf_fdr[match(tfs, names(fcg_tf))] < FDR
  null <- NULL
  if (!is.null(fit$t_of)) {
    rows <- match(d$id, fit$table$id)
    null <- permute(fit, fit$male, function(t) {
      t <- t[rows, , drop = FALSE]
      filled <- t; filled[is.na(filled)] <- 0
      rbind(all = agreement(t[shared, , drop = FALSE][biased, , drop = FALSE], g$t[biased]),
        strong = agreement(t[shared, , drop = FALSE][strong, , drop = FALSE], g$t[strong]),
        effect_05 = agreement(t[shared, , drop = FALSE][effect_05, , drop = FALSE], g$t[effect_05]),
        tf = agreement(ulm_scores(m[, tfs], filled)[tf_set, , drop = FALSE], fcg_tf[tfs][tf_set]))
    })
  }
  n <- function(k) if (is.null(null)) NO_NULL else null_summary(null[k, ])
  sexes <- if (is.null(fit$male)) c(NA_integer_, NA_integer_) else c(sum(fit$male), sum(!fit$male))
  list(table = d, males = sexes[1L], females = sexes[2L], tf = data.frame(tf = tfs, fcg = fcg_tf[tfs], cohort = tf, in_set = tf_set),
    genes = data.frame(gene = d$id[shared], t = d$t[shared]),
    comparisons = function(k) rbind(
      compare(k, "gene", "FCG FDR < 0.05", d$t[shared], g$t, biased, n("all")),
      compare(k, "gene", "FCG |t| > 5.4", d$t[shared], g$t, strong, n("strong")),
      compare(k, "gene", "FCG FDR < 0.05 and |effect| > 0.5", d$t[shared], g$t, effect_05, n("effect_05")),
      compare(k, "TF activity", "FCG FDR < 0.05", tf, fcg_tf[tfs], tf_set, n("tf"))), fit = fit)
})
sex_counts <- vapply(gene_run, function(z) c(z$males, z$females), integer(2L))
gene_summary <- do.call(rbind, lapply(names(gene_run), function(k) gene_run[[k]]$comparisons(k)))
gene_summary$males <- sex_counts[1L, gene_summary$cohort]; gene_summary$females <- sex_counts[2L, gene_summary$cohort]
gene_summary$layer <- ifelse(grepl("proteome", gene_summary$cohort), "protein", "RNA")
gene_points <- data.frame(gene = fcg_genes$gene, FCG = fcg_genes$t, FCG_fdr = fcg_genes$adj.P.Val)
for (k in names(gene_run)) gene_points[[k]] <- gene_run[[k]]$genes$t[match(gene_points$gene, gene_run[[k]]$genes$gene)]
gene_points <- gene_points[rowSums(!is.na(gene_points[names(gene_run)])) > 0L, ]
tf_points <- do.call(rbind, lapply(names(gene_run), function(k) cbind(cohort = k, gene_run[[k]]$tf)))
write_out(gene_summary, "genes", "gene_and_tf_summary.csv")
write_out(gene_points, "genes", "gene_t.csv")
write_out(tf_points, "genes", "tf_activity.csv")
print(gene_summary[c("cohort", "measure", "set", "n_set", "pct_same", "chance_low_pct", "chance_high_pct", "p_permutation", "r_all")], digits = 3)

# Enzymes: one row per layer and universe.
fcg_layer <- data.frame(id = background$gene, t = background$sex_t, fdr = background$sex_FDR)
layers <- c(list(FCG = fcg_layer), lapply(gene_run, function(z) z$table[c("id", "t", "fdr")]))
shared_genes <- Reduce(intersect, lapply(layers, `[[`, "id"))
enrich <- function(d, k, universe) {
  inside <- d$id %in% panel; hit <- d$fdr < FDR
  f <- stats::fisher.test(factor(inside, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE)))
  data.frame(cohort = k, layer = if (grepl("proteome", k)) "protein" else "RNA", universe = universe, n_universe = nrow(d),
    enzymes = sum(inside), enzymes_biased = sum(inside & hit), others_biased = sum(!inside & hit), others = sum(!inside),
    odds_ratio = unname(f$estimate), ci_low = f$conf.int[1L], ci_high = f$conf.int[2L], p_fisher = f$p.value)
}
enzyme_summary <- do.call(rbind, unlist(lapply(names(layers), function(k) list(
  enrich(layers[[k]], k, "own"), enrich(layers[[k]][layers[[k]]$id %in% shared_genes, ], k, "shared"))), recursive = FALSE))
# Threshold-free: how often a panel enzyme has a larger |t| than another gene, on both universes.
larger_t <- function(t, inside) apply(abs(t), 2L, function(v) {
  v[is.na(v)] <- 0
  k <- rank(v); n <- sum(inside); (sum(k[inside]) - n * (n + 1) / 2) / (n * sum(!inside)) })
ranked <- run(layers, function(d) lapply(c(own = "own", shared = "shared"), function(u) {
  d <- if (u == "own") d else d[d$id %in% shared_genes, ]
  larger_t(as.matrix(d$t), d$id %in% panel)
}))
ranked_null <- run(gene_run, function(z) if (!is.null(z$fit$t_of)) {
  ids <- z$fit$table$id; own <- ids %in% z$table$id; shared <- ids %in% shared_genes
  null <- permute(z$fit, z$fit$male, function(t) rbind(own = larger_t(t[own, , drop = FALSE], ids[own] %in% panel),
    shared = larger_t(t[shared, , drop = FALSE], ids[shared] %in% panel)))
  c(own = null_summary(null["own", ])[["p"]], shared = null_summary(null["shared", ])[["p"]])
} else c(own = NA_real_, shared = NA_real_))
enzyme_summary$larger_t_probability <- mapply(function(k, u) ranked[[k]][[u]], enzyme_summary$cohort, enzyme_summary$universe)
enzyme_summary$p_larger_t_permutation <- mapply(function(k, u) if (k == "FCG") NA_real_ else ranked_null[[k]][[u]], enzyme_summary$cohort, enzyme_summary$universe)
write_out(enzyme_summary, "enzymes", "enzyme_enrichment.csv")
print(enzyme_summary[c("cohort", "universe", "n_universe", "enzymes", "enzymes_biased", "others_biased", "odds_ratio", "ci_low", "ci_high", "p_fisher", "larger_t_probability", "p_larger_t_permutation")], digits = 3)

# --------------------------------------------------------------------------- D. zonation --
zone_reference <- utils::read.csv(section_path("zonation", "supplementary_tables/TableS10_zonation_differential_results.csv"))
ZONE_CONTRASTS <- c(female = "portalova_vs_centralova", male = "portaltestes_vs_centraltestes", interaction = "testes_effect_zonation")
zone_reference <- lapply(ZONE_CONTRASTS, function(k) zone_reference[zone_reference$contrast == k, ])
markers <- trimws(utils::read.csv("data/RNA/zonation/current/Zonation_Genes.csv", fileEncoding = "UTF-8-BOM")[[1L]])

# Per-mouse periportal minus pericentral log2 CPM. `pc`, `pp` are matched columns of the count matrix.
zone_difference <- function(counts, pc, pp) {
  y <- edgeR::DGEList(counts[, c(pc, pp)])
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, group = rep(c("PC", "PP"), c(length(pc), length(pp)))), , keep.lib.sizes = FALSE])
  z <- edgeR::cpm(y, log = TRUE, prior.count = 3)
  d <- z[, pp] - z[, pc]
  structure(d[!rownames(d) %in% markers, ], level = rowMeans(z)[!rownames(d) %in% markers])
}
nuclei_zones <- function(path, id, male, female) {
  m <- read_counts(path, id)
  pc <- grep(paste0("_Pericentral_(", male, "|", female, ")$"), colnames(m), value = TRUE)
  list(d = zone_difference(m, pc, sub("Pericentral", "Periportal", pc)), male = grepl(paste0("_", male, "$"), pc))
}
CF453_ZONES <- "data/RNA/pseudobulk_csv/current_wdsd_zonation/counts_part001.csv"
load_zone_cohort <- list(
  "GDX sham" = function() nuclei_zones("data/RNA/cell_type_counts/gdx_zonation/counts.csv", "gene", "m-s-v", "f-s-v"),
  "Sorted hepatocytes" = function() {
    m <- sorted_counts()
    list(d = zone_difference(m, paste0("M", 1:10, "_PC"), paste0("M", 1:10, "_PP")), male = 1:10 <= 5)
  },
  "CF453 SD" = function() nuclei_zones(CF453_ZONES, ".feature_id", "male-sd", "female-sd"),
  "CF453 WD" = function() nuclei_zones(CF453_ZONES, ".feature_id", "male-wd", "female-wd"))
MEASURES <- c(female = "zonation in females", male = "zonation in males", interaction = "sex x zone interaction")

zone_run <- run(load_zone_cohort, function(load) {
  z <- load()
  design <- cbind(female = as.numeric(!z$male), male = as.numeric(z$male))
  fit <- contrasts.fit(lmFit(z$d, design), cbind(female = c(1, 0), male = c(0, 1), interaction = c(-1, 1)))
  fit$Amean <- attr(z$d, "level")
  fit <- eBayes(fit, trend = TRUE)
  # Sign flips of each mouse of one sex (zone labels swapped), or relabelled sexes; identity first.
  flips <- function(n) t(as.matrix(expand.grid(rep(list(c(1, -1)), n)))) / n
  labels <- relabellings(z$male)
  weights <- list(female = flips(sum(!z$male)), male = flips(sum(z$male)), interaction = labels / sum(z$male) - (1 - labels) / sum(!z$male))
  columns <- list(female = !z$male, male = z$male, interaction = rep(TRUE, length(z$male)))
  list(t = fit$t, effect = fit$coefficients, males = sum(z$male), females = sum(!z$male),
    comparisons = function(k) do.call(rbind, lapply(names(MEASURES), function(m) {
      ref <- zone_reference[[m]][match(rownames(z$d), zone_reference[[m]]$gene), ]
      do.call(rbind, lapply(c("FCG FDR < 0.05", "FCG |t| > 5.4"), function(s) {
        use <- !is.na(ref$t) & if (s == "FCG FDR < 0.05") ref$adj.P.Val < FDR else abs(ref$t) > STRONG_T
        null <- agreement(z$d[use, columns[[m]], drop = FALSE] %*% weights[[m]], ref$t[use])
        compare(k, MEASURES[[m]], s, fit$t[, m], ref$t, use, null_summary(null))
      }))
    })))
})
# Pnpla3 WT: the saved interaction is pericentral minus periportal, the reverse of FCG's.
pn <- utils::read.csv(section_path("zonation", "pnpla3_zonation/sex_contrast_controls_by_zone.csv"))
stopifnot("sex_by_zone" %in% pn$contrast)
by_zone <- function(k) { d <- pn[pn$contrast == k, ]; d[!d$gene %in% markers, ] }
pn_i <- by_zone("sex_by_zone"); at_gene <- function(k) by_zone(k)$logFC[match(pn_i$gene, by_zone(k)$gene)]
stopifnot("the saved Pnpla3 interaction is no longer pericentral minus periportal" =
  stats::cor(pn_i$logFC, at_gene("sex_pericentral") - at_gene("sex_periportal"), use = "complete.obs") > .9)
pn_t <- -pn_i$t
ref <- zone_reference$interaction[match(pn_i$gene, zone_reference$interaction$gene), ]
pn_rows <- rbind(compare("Pnpla3 WT", MEASURES[["interaction"]], "FCG FDR < 0.05", pn_t, ref$t, !is.na(ref$t) & ref$adj.P.Val < FDR),
  compare("Pnpla3 WT", MEASURES[["interaction"]], "FCG |t| > 5.4", pn_t, ref$t, !is.na(ref$t) & abs(ref$t) > STRONG_T))
zone_summary <- rbind(do.call(rbind, lapply(names(zone_run), function(k)
  cbind(zone_run[[k]]$comparisons(k), males = zone_run[[k]]$males, females = zone_run[[k]]$females))), cbind(pn_rows, males = NA, females = NA))
zone_points <- do.call(rbind, lapply(names(MEASURES), function(m) {
  ref <- zone_reference[[m]]
  d <- data.frame(measure = MEASURES[[m]], gene = ref$gene, FCG = ref$t, FCG_fdr = ref$adj.P.Val)
  for (k in names(zone_run)) d[[k]] <- zone_run[[k]]$t[match(ref$gene, rownames(zone_run[[k]]$t)), m]
  d[["Pnpla3 WT"]] <- if (m == "interaction") pn_t[match(ref$gene, pn_i$gene)] else NA_real_
  d[d$FCG_fdr < FDR & !ref$gene %in% markers, ]
}))
write_out(zone_summary, "zonation", "gene_zonation_summary.csv")
write_out(zone_points, "zonation", "gene_zonation_t.csv")
print(zone_summary[c("cohort", "measure", "set", "n_set", "pct_same", "chance_low_pct", "chance_high_pct", "p_permutation", "r_all", "r_set")], digits = 3)

# Lipid zonation. FCG has no zonal lipidome, so the comparison is between the two assays that do:
# sorted fractions (5 M 5 F) against MALDI-MS imaging of liver cores (3 M 3 F), over the ions of
# Figures 5G and S15F. The per-mouse sorted values are re-read, found by their saved zonation.
ions <- utils::read.csv(section_path("zonation", "sorted_fractions/source_data/FigureS15F_sorted_maldi_ions.csv"))
imaging <- utils::read.csv(section_path("zonation", "maldi_msi/tables/TableS26_expt4_ion_statistics.csv"))
imaging <- imaging[match(ions$maldi_id, imaging$id), ]
sorted_zones <- lapply(c(neg = "neg", pos = "pos"), function(mode) {
  d <- utils::read.csv(sprintf("data/metabolomics/sorted_hepatocytes_exp1_20261106_%s.csv", mode), check.names = FALSE)
  z <- d[grep("^[0-9]+_M[0-9]+_P[CP]$", names(d))]
  z <- log2(data.matrix(stats::setNames(z, sub("^[0-9]+_", "", names(z)))))
  z[, paste0("M", 1:10, "_PC")] - z[, paste0("M", 1:10, "_PP")]
})
sorted_ions <- t(vapply(seq_len(nrow(ions)), function(i) {
  z <- sorted_zones[[ions$ion_mode[i]]]
  hit <- which(abs(rowMeans(z[, 6:10]) - ions$sorted_female_log2_PC_PP[i]) < 1e-8 &
    abs(rowMeans(z[, 1:5]) - ions$sorted_male_log2_PC_PP[i]) < 1e-8)
  stopifnot("a sorted lipid is not found by its saved zonation" = length(hit) == 1L)
  z[hit, ]
}, numeric(10L)))
is_male <- 1:10 <= 5
flips <- t(as.matrix(expand.grid(rep(list(c(1, -1)), 5L)))) / 5
labels <- relabellings(is_male)
imaging_columns <- list(female = c("log2fc_pericentral_vs_periportal_female", "padj_pericentral_vs_periportal_female"),
  male = c("log2fc_pericentral_vs_periportal_male", "padj_pericentral_vs_periportal_male"),
  interaction = c("interaction_female_minus_male", "padj_interaction"))
lipid_zone_summary <- do.call(rbind, lapply(names(MEASURES), function(m) {
  reference <- imaging[[imaging_columns[[m]][1L]]]; significant <- imaging[[imaging_columns[[m]][2L]]] < FDR
  null_values <- switch(m, female = sorted_ions[, !is_male] %*% flips, male = sorted_ions[, is_male] %*% flips,
    interaction = sorted_ions %*% ((1 - labels) / 5 - labels / 5))
  rho <- stats::cor(null_values, reference, method = "spearman")[, 1L]
  do.call(rbind, lapply(c("all matched ions", "imaging FDR < 0.05"), function(s) {
    use <- if (s == "all matched ions") rep(TRUE, nrow(ions)) else significant
    cbind(compare("Sorted hepatocytes vs MALDI-MSI", MEASURES[[m]], s, null_values[, 1L], reference, use,
      null_summary(agreement(null_values[use, , drop = FALSE], reference[use]))),
      spearman_all = rho[1L], p_spearman_permutation = mean(rho >= rho[1L] - 1e-12))
  }))
}))
write_out(lipid_zone_summary, "zonation", "lipid_zonation_summary.csv")
print(lipid_zone_summary[c("measure", "set", "n_set", "n_same", "pct_same", "chance_low_pct", "chance_high_pct", "p_permutation", "spearman_all", "p_spearman_permutation")], digits = 3)

cohorts <- rbind(
  data.frame(cohort = names(lipid_run), assay = "lipidome", males = vapply(lipid_run, function(z) sum(z$male), 0L), females = vapply(lipid_run, function(z) sum(!z$male), 0L)),
  data.frame(cohort = names(gene_run), assay = ifelse(grepl("proteome", names(gene_run)), "proteome", "transcriptome"), males = sex_counts[1L, ], females = sex_counts[2L, ]),
  data.frame(cohort = names(zone_run), assay = "zonal transcriptome", males = vapply(zone_run, `[[`, 0L, "males"), females = vapply(zone_run, `[[`, 0L, "females")))
write_out(cohorts, "lipids", "cohorts.csv")
