#!/usr/bin/env Rscript
# Workflow 25: is the FCG gonadal hepatocyte programme relayed by GH/STAT5?
#
# Reanalyses three public perturbations of the growth hormone (GH) / STAT5
# relay from the Waxman laboratory against the FCG hepatocyte "Testes vs
# Ovaries" contrast from Workflow 02:
#   GSE103885  hepatocyte Stat5a/b knockout, intact male/female and KO male/female
#   GSE93381   GH pulse (30/90/240 min) in hypophysectomised male liver, rRNA-depleted
#   GSE93379   the same GH-pulse design, poly-A (second library preparation)
#   GSE196015  AAV8-delivered constitutively active STAT5b (STAT5ca) in male liver
# Only the authors' processed differential-expression workbooks are read. They
# are public GEO supplementary files, staged locally and not shipped: run
# --fetch once, then --output or --validate-only. Every workbook is checked
# against docs/provenance/gh_stat5_public_tables.csv before it is read.
#
# GSE103885 and GSE93381 have n = 2 per group, so their edgeR FDR is very
# conservative. Loss of significance is never read as STAT5 independence:
# attenuation is measured on effect sizes, and every selection that conditions
# on the statistic being summarised is reported next to one that does not.
#
# Port of tier1_gh_relay.py and tier1b_gh_specificity.py and the 5 December
# 2026 selection and expression-matching diagnostics (critique.py,
# specificity.py, finish.py) behind the reviewer letter. See
# docs/workflow_plans/25_gh_stat5_public_reanalysis.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/reports/manuscript_panel_io.R")

GH_FCG_TABLE <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv"
GH_MANIFEST <- "docs/provenance/gh_stat5_public_tables.csv"
GH_PUBLIC_DIR <- "data/RNA/public_gh_stat5"
GH_GONADAL <- c("Testes vs Ovaries", "XXT vs XXO", "XYT vs XYO")
GH_CHROMOSOMAL <- c("XY vs XX", "XYO vs XXO", "XYT vs XXT")
# The Waxman workbooks use an older RefSeq symbol vintage.
GH_ALIAS <- c(Ptplad1 = "Hacd1", Ptplad2 = "Hacd2", Ptplb = "Hacd3", Tmem189 = "Peds1", Fam57b = "Tlcd3b")
GH_FDR <- 0.05

# ------------------------------------------------------------------ inputs
gh_manifest <- function() {
  m <- utils::read.csv(GH_MANIFEST, colClasses = "character")
  stopifnot(identical(names(m), c("accession", "file", "url", "bytes", "sha256", "retrieved", "role")),
    !anyDuplicated(m$file))
  m
}

gh_fetch <- function(dir = GH_PUBLIC_DIR) {
  m <- gh_manifest()
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(m))) {
    path <- file.path(dir, m$file[[i]])
    if (file.exists(path)) { message("have   ", m$file[[i]]); next }
    message("fetch  ", m$url[[i]])
    part <- paste0(path, ".part")
    if (utils::download.file(m$url[[i]], part, mode = "wb", quiet = TRUE) != 0L) stop("Download failed: ", m$url[[i]])
    file.rename(part, path)
  }
  gh_verify(dir)
  invisible(dir)
}

gh_verify <- function(dir = GH_PUBLIC_DIR) {
  m <- gh_manifest()
  paths <- file.path(dir, m$file)
  missing <- !file.exists(paths)
  if (any(missing)) stop("Missing public tables (run --fetch): ", paste(m$file[missing], collapse = ", "), call. = FALSE)
  sha <- vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256", USE.NAMES = FALSE)
  bytes <- as.character(file.size(paths))
  bad <- sha != m$sha256 | bytes != m$bytes
  if (any(bad)) stop("Public table differs from the recorded release: ", paste(m$file[bad], collapse = ", "), call. = FALSE)
  stats::setNames(paths, m$accession)
}

gh_num <- function(x) suppressWarnings(as.numeric(x))

# Waxman tables give signed fold change (-2 = two-fold down); return log2.
gh_log2_signed <- function(x) {
  f <- gh_num(x)
  out <- rep(NA_real_, length(f))
  ok <- is.finite(f) & f != 0
  out[ok] <- sign(f[ok]) * log2(abs(f[ok]))
  out
}

gh_symbol <- function(x) {
  x <- trimws(as.character(x))
  hit <- x %in% names(GH_ALIAS)
  x[hit] <- unname(GH_ALIAS[x[hit]])
  x
}

# Read a workbook sheet as text, check the header cells named in `expect`
# (1-based column -> header text) and return the body rows.
gh_sheet <- function(path, sheet, header_row, expect) {
  x <- suppressMessages(readxl::read_excel(path, sheet = sheet, col_names = FALSE,
    col_types = "text", .name_repair = "minimal"))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  got <- vapply(as.integer(names(expect)), function(j) as.character(x[header_row, j]), character(1L))
  if (!identical(unname(got), unname(expect))) {
    stop(basename(path), ": unexpected header ", paste(got, collapse = " | "), call. = FALSE)
  }
  x[-seq_len(header_row), , drop = FALSE]
}

gh_first <- function(d) {
  d <- d[!is.na(d$gene) & nzchar(d$gene), , drop = FALSE]
  d[!duplicated(d$gene), , drop = FALSE]
}

gh_min_fdr <- function(...) {
  m <- cbind(...)
  out <- suppressWarnings(apply(m, 1L, min, na.rm = TRUE))
  out[!is.finite(out)] <- NA_real_
  out
}

gh_read_public <- function(paths) {
  ko <- gh_sheet(paths[["GSE103885"]], "edgeR", 2L, c("3" = "Gene Symbol", "6" = "Fold Change",
    "7" = "FPKM 1", "8" = "FPKM 2", "9" = "Adj pvalue", "13" = "Fold Change", "16" = "Adj pvalue"))
  ko <- gh_first(data.frame(gene = gh_symbol(ko[[3]]),
    wx_ctrl_l2fc = gh_log2_signed(ko[[6]]), wx_ctrl_fdr = gh_num(ko[[9]]),
    wx_fpkm_male = gh_num(ko[[7]]), wx_fpkm_female = gh_num(ko[[8]]),
    wx_ko_l2fc = gh_log2_signed(ko[[13]]), wx_ko_fdr = gh_num(ko[[16]]), stringsAsFactors = FALSE))

  pulse_cols <- c("3" = "Gene Symbol", "5" = "Fold Change", "8" = "Adj pvalue",
    "10" = "Fold Change", "13" = "Adj pvalue", "15" = "Fold Change", "18" = "Adj pvalue")
  pulse <- function(acc, sheet, prefix) {
    p <- gh_sheet(paths[[acc]], sheet, 2L, pulse_cols)
    d <- data.frame(gene = gh_symbol(p[[3]]),
      l2fc30 = gh_log2_signed(p[[5]]), fdr30 = gh_num(p[[8]]),
      l2fc90 = gh_log2_signed(p[[10]]), fdr90 = gh_num(p[[13]]),
      l2fc240 = gh_log2_signed(p[[15]]), fdr240 = gh_num(p[[18]]), stringsAsFactors = FALSE)
    d$any_fdr <- gh_min_fdr(d$fdr30, d$fdr90, d$fdr240)
    d <- gh_first(d)
    names(d)[-1L] <- paste0(prefix, "_", names(d)[-1L])
    d
  }
  gh <- pulse("GSE93381", "G142_Expression table", "gh")
  gh_polya <- pulse("GSE93379", "G110_Expression Table", "ghpolya")[, c("gene", "ghpolya_any_fdr")]

  ca <- gh_sheet(paths[["GSE196015"]], 1L, 1L, c("1" = "Gene ID (data based on Exon collapsed genomic regions)",
    "2" = "Fold-change", "5" = "EdgeR_padj"))
  ca <- gh_first(data.frame(gene = gh_symbol(ca[[1]]), ca_l2fc = gh_log2_signed(ca[[2]]),
    ca_fdr = gh_num(ca[[5]]), stringsAsFactors = FALSE))
  list(stat5_ko = ko, gh_pulse = gh, gh_pulse_polya = gh_polya, stat5ca = ca)
}

gh_fcg <- function() {
  tt <- readr::read_csv(GH_FCG_TABLE, show_col_types = FALSE, progress = FALSE)
  hep <- dplyr::filter(tt, .data$cell_type == "Hepatocytes", .data$contrast %in% c(GH_GONADAL, GH_CHROMOSOMAL))
  hep <- dplyr::transmute(hep, gene = .data$gene, contrast = .data$contrast, logFC = .data$logFC, fdr = .data$adj.P.Val)
  stopifnot(!anyDuplicated(hep[c("gene", "contrast")]), setequal(unique(hep$contrast), c(GH_GONADAL, GH_CHROMOSOMAL)))
  # The labels were sign-inverted for three pair contrasts before 9 December
  # 2026 (Workflow 02). Stop unless canonical markers agree with every label.
  wide <- tidyr::pivot_wider(hep[c("gene", "contrast", "logFC")], names_from = "contrast", values_from = "logFC")
  marker <- function(contrast, up, down) {
    v <- stats::setNames(wide[[contrast]], wide$gene)
    mean(v[up], na.rm = TRUE) - mean(v[down], na.rm = TRUE)
  }
  orient <- c(vapply(GH_GONADAL, marker, numeric(1L), up = c("Elovl3", "Cyp7b1"), down = c("Cyp2b9", "Cyp3a41b")),
    vapply(GH_CHROMOSOMAL, marker, numeric(1L), up = c("Ddx3y", "Uty", "Kdm5d"), down = "Xist"))
  if (any(!is.finite(orient) | orient <= 0)) {
    stop("Marker genes disagree with the contrast labels: ", paste(names(orient)[orient <= 0], collapse = ", "), call. = FALSE)
  }
  hep
}

# --------------------------------------------------------------- statistics
gh_fisher <- function(a, b, c, d) {
  # Sample odds ratio (a*d)/(b*c), as in the letter, with the two-sided
  # Fisher exact p-value.
  list(odds_ratio = if (b * c > 0) (a * d) / (b * c) else NA_real_,
    p = stats::fisher.test(matrix(c(a, c, b, d), 2L))$p.value, a = a, b = b, c = c, d = d)
}

gh_2x2 <- function(row, col) {
  stopifnot(is.logical(row), is.logical(col), !anyNA(row), !anyNA(col))
  gh_fisher(sum(row & col), sum(row & !col), sum(!row & col), sum(!row & !col))
}

gh_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

gh_attenuation <- function(ctrl, ko) {
  ok <- is.finite(ctrl) & is.finite(ko) & ctrl != 0
  att <- 1 - abs(ko[ok]) / abs(ctrl[ok])
  c(n = sum(ok), median_abs_intact = stats::median(abs(ctrl[ok])), median_abs_ko = stats::median(abs(ko[ok])),
    median_attenuation_pct = 100 * stats::median(att), pct_genes_shrinking = 100 * mean(abs(ko[ok]) < abs(ctrl[ok])))
}

gh_deciles <- function(x, k = 10L) {
  # pandas.qcut on log10(x): equal-count bins with linear quantile edges.
  lx <- log10(x)
  edges <- unique(stats::quantile(lx, probs = seq(0, 1, length.out = k + 1L), type = 7, names = FALSE))
  as.integer(cut(lx, edges, include.lowest = TRUE, labels = FALSE))
}

gh_geomean_or <- function(row, col, stratum) {
  ors <- vapply(split(seq_along(row), stratum), function(i) {
    r <- row[i]; g <- col[i]
    if (min(sum(r), sum(!r)) == 0L) return(NA_real_)
    gh_2x2(r, g)$odds_ratio
  }, numeric(1L))
  ors <- ors[is.finite(ors) & ors > 0]
  c(odds_ratio = exp(mean(log(ors))), strata = length(ors))
}

gh_mantel_haenszel <- function(row, col, stratum) {
  t3 <- table(factor(row, c(TRUE, FALSE)), factor(col, c(TRUE, FALSE)), stratum)
  t3 <- t3[, , apply(t3, 3L, function(s) all(rowSums(s) > 0)), drop = FALSE]
  mh <- stats::mantelhaen.test(t3, exact = FALSE)
  c(odds_ratio = unname(mh$estimate), p = mh$p.value)
}

gh_analyse <- function(fcg, pub) {
  # Units, settled 24 December 2026. `fcg_logFC` keeps limma's column name but is NOT a log2 fold
  # change: Workflow 02 fits the Seurat `scale.data` layer, so the coefficient is a difference of
  # mean per-gene z-scores and its unit is a standard deviation across pseudobulk profiles (checked
  # on all 20,123 genes, max discrepancy 1.8e-15). Every `wx_*`, `gh_*` and `ca_*` column IS a log2
  # fold change, from the authors' processed GEO tables. Spearman rho and direction agreement are
  # invariant to the scale, so no statistic here moves; only what the panel and the text may call
  # the FCG axis. The |fcg_logFC| > 1 selection is therefore a one-SD cut, not a two-fold cut.
  tvo <- dplyr::filter(fcg, .data$contrast == "Testes vs Ovaries")
  tvo <- dplyr::transmute(tvo, gene = .data$gene, fcg_logFC = .data$logFC, fcg_fdr = .data$fdr,
    fcg_sig = .data$fdr < GH_FDR)
  m <- dplyr::inner_join(tvo, pub$stat5_ko, by = "gene")
  m <- dplyr::left_join(m, pub$gh_pulse, by = "gene")
  m <- dplyr::left_join(m, pub$gh_pulse_polya, by = "gene")
  m <- dplyr::left_join(m, pub$stat5ca, by = "gene")
  m$wx_expression_fpkm <- rowMeans(cbind(m$wx_fpkm_male, m$wx_fpkm_female))
  stats_rows <- list()
  add <- function(id, analysis, selection, n, value, unit, p = NA_real_) {
    stats_rows[[length(stats_rows) + 1L]] <<- data.frame(id = id, analysis = analysis, selection = selection,
      n = as.integer(n), value = unname(value), unit = unit, p = unname(p), stringsAsFactors = FALSE)
  }

  # 1. Same sex axis?
  axis_sel <- list(
    fcg_and_intact_fdr = m$fcg_sig & m$wx_ctrl_fdr < GH_FDR,
    fcg_abs_logfc_gt1 = m$fcg_sig & abs(m$fcg_logFC) > 1,
    intact_abs_log2fc_gt1 = m$fcg_sig & abs(m$wx_ctrl_l2fc) > 1,
    fcg_significant = m$fcg_sig)
  for (s in names(axis_sel)) {
    d <- m[which(axis_sel[[s]] & is.finite(m$wx_ctrl_l2fc)), ]
    r <- gh_spearman(d$fcg_logFC, d$wx_ctrl_l2fc)
    add(paste0("axis_rho_", s), "same_axis", s, r[["n"]], r[["rho"]], "spearman_rho", r[["p"]])
    add(paste0("axis_agreement_", s), "same_axis", s, nrow(d),
      100 * mean(sign(d$fcg_logFC) == sign(d$wx_ctrl_l2fc)), "pct_same_direction")
  }

  # 2. Attenuation without STAT5, by selection, and the swapped-role control.
  att_sel <- list(fcg_significant = m$fcg_sig,
    fcg_and_intact_abs_log2fc_gt1 = m$fcg_sig & abs(m$wx_ctrl_l2fc) > 1,
    fcg_and_intact_fdr = m$fcg_sig & m$wx_ctrl_fdr < GH_FDR,
    intact_fdr_only = m$wx_ctrl_fdr < GH_FDR)
  attenuation <- do.call(rbind, lapply(names(att_sel), function(s) {
    d <- m[which(att_sel[[s]]), ]
    a <- gh_attenuation(d$wx_ctrl_l2fc, d$wx_ko_l2fc)
    add(paste0("attenuation_", s), "stat5_ko_attenuation", s, a[["n"]], a[["median_attenuation_pct"]], "median_pct")
    data.frame(selection = s, t(a), check.names = FALSE)
  }))
  swap <- m[which(m$fcg_sig & m$wx_ko_fdr < GH_FDR), ]
  sw <- gh_attenuation(swap$wx_ko_l2fc, swap$wx_ctrl_l2fc)
  add("attenuation_swapped_roles", "stat5_ko_attenuation", "fcg_and_ko_fdr; intact relative to KO",
    sw[["n"]], sw[["median_attenuation_pct"]], "median_pct")
  attenuation <- rbind(attenuation, data.frame(selection = "swapped_roles_fcg_and_ko_fdr", t(sw), check.names = FALSE))
  # Attenuation by intact effect size, selection on FCG only.
  eb <- m[which(m$fcg_sig & is.finite(m$wx_ctrl_l2fc) & is.finite(m$wx_ko_l2fc) & m$wx_ctrl_l2fc != 0), ]
  eb$bin <- cut(abs(eb$wx_ctrl_l2fc), c(0, .25, .5, 1, 2, Inf))
  attenuation_by_effect <- do.call(rbind, lapply(split(eb, eb$bin), function(d) data.frame(
    intact_abs_log2fc = as.character(d$bin[1L]), t(gh_attenuation(d$wx_ctrl_l2fc, d$wx_ko_l2fc)), check.names = FALSE)))

  # 3. GH-pulse enrichment, raw and matched on intact-liver expression decile.
  g <- m[is.finite(m$gh_any_fdr), ]
  raw <- gh_2x2(g$fcg_sig, g$gh_any_fdr < GH_FDR)
  add("gh_pulse_or_unmatched", "gh_pulse_enrichment", "all merged genes", nrow(g), raw$odds_ratio, "odds_ratio", raw$p)
  ge <- g[is.finite(g$wx_expression_fpkm) & g$wx_expression_fpkm > 0, ]
  ge$expr_decile <- gh_deciles(ge$wx_expression_fpkm)
  matched <- gh_geomean_or(ge$fcg_sig, ge$gh_any_fdr < GH_FDR, ge$expr_decile)
  add("gh_pulse_or_expression_matched", "gh_pulse_enrichment", "unweighted geometric mean of expression-decile odds ratios (sensitivity)",
    nrow(ge), matched[["odds_ratio"]], "odds_ratio")
  mh <- gh_mantel_haenszel(ge$fcg_sig, ge$gh_any_fdr < GH_FDR, ge$expr_decile)
  add("gh_pulse_or_mantel_haenszel", "gh_pulse_enrichment", "Mantel-Haenszel over expression deciles (the value reported)",
    nrow(ge), mh[["odds_ratio"]], "odds_ratio", mh[["p"]])
  gh_by_decile <- do.call(rbind, lapply(split(ge, ge$expr_decile), function(d) {
    f <- gh_2x2(d$fcg_sig, d$gh_any_fdr < GH_FDR)
    data.frame(expression_decile = d$expr_decile[1L], n = nrow(d), n_sex_biased = sum(d$fcg_sig),
      pct_gh_responsive_sex_biased = 100 * mean(d$gh_any_fdr[d$fcg_sig] < GH_FDR),
      pct_gh_responsive_other = 100 * mean(d$gh_any_fdr[!d$fcg_sig] < GH_FDR),
      odds_ratio = f$odds_ratio, p = f$p)
  }))
  add("expression_log10_mean_sex_biased", "gh_pulse_enrichment", "mean log10 FPKM, FCG-significant", sum(ge$fcg_sig),
    mean(log10(ge$wx_expression_fpkm[ge$fcg_sig])), "log10_fpkm")
  add("expression_log10_mean_other", "gh_pulse_enrichment", "mean log10 FPKM, not FCG-significant", sum(!ge$fcg_sig),
    mean(log10(ge$wx_expression_fpkm[!ge$fcg_sig])), "log10_fpkm")

  # 4. GH-responsiveness graded with gonadal effect size, against expectation.
  sig <- ge[ge$fcg_sig, ]
  base <- ge[!ge$fcg_sig, ]
  base_rate <- tapply(base$gh_any_fdr < GH_FDR, base$expr_decile, mean)
  qe <- unique(stats::quantile(abs(sig$fcg_logFC), seq(0, 1, .2), type = 7, names = FALSE))
  sig$quintile <- as.integer(cut(abs(sig$fcg_logFC), qe, include.lowest = TRUE, labels = FALSE))
  gradient <- do.call(rbind, lapply(split(sig, sig$quintile), function(d) {
    data.frame(gonadal_effect_quintile = d$quintile[1L], n = nrow(d),
      # `fcg_logFC` is a difference of mean per-gene z-scores, so this range is in SD, not log2
      # fold changes (24 December 2026; see gh_analyse above). No other file reads this column.
      abs_fcg_effect_sd_range = sprintf("%.3f-%.3f", min(abs(d$fcg_logFC)), max(abs(d$fcg_logFC))),
      pct_gh_responsive = 100 * mean(d$gh_any_fdr < GH_FDR),
      pct_expected_expression_matched = 100 * mean(base_rate[as.character(d$expr_decile)]))
  }))
  for (q in 4:5) {
    add(sprintf("gh_gradient_Q%d_observed", q), "gh_gradient", sprintf("absolute FCG effect (SD) quintile %d", q),
      gradient$n[q], gradient$pct_gh_responsive[q], "pct_gh_responsive")
    add(sprintf("gh_gradient_Q%d_expected", q), "gh_gradient", sprintf("absolute FCG effect (SD) quintile %d", q),
      gradient$n[q], gradient$pct_expected_expression_matched[q], "pct_expected")
  }

  # 5. Feminisation by constitutively active STAT5b.
  k <- m[is.finite(m$ca_fdr) & m$fcg_sig, ]
  k$bias <- ifelse(k$fcg_logFC > 0, "male", "female")
  resp <- k[k$ca_fdr < GH_FDR, ]
  fem <- gh_2x2(resp$bias == "male", resp$ca_l2fc < 0)
  add("stat5ca_or_unmatched", "stat5ca_feminisation", "FCG-significant, STAT5ca FDR < 0.05", nrow(resp),
    fem$odds_ratio, "odds_ratio", fem$p)
  kk <- k[is.finite(k$wx_expression_fpkm) & k$wx_expression_fpkm > 0, ]
  kk$expr_decile <- gh_deciles(kk$wx_expression_fpkm)
  kr <- kk[kk$ca_fdr < GH_FDR, ]
  # Strata need both male- and female-biased responders.
  fm <- gh_geomean_or(kr$bias == "male", kr$ca_l2fc < 0, kr$expr_decile)
  add("stat5ca_or_expression_matched", "stat5ca_feminisation", "geometric mean of expression-decile odds ratios",
    nrow(kr), fm[["odds_ratio"]], "odds_ratio")
  mh <- gh_mantel_haenszel(kr$bias == "male", kr$ca_l2fc < 0, kr$expr_decile)
  add("stat5ca_or_mantel_haenszel", "stat5ca_feminisation", "Mantel-Haenszel over expression deciles (sensitivity)",
    nrow(kr), mh[["odds_ratio"]], "odds_ratio", mh[["p"]])
  feminisation <- do.call(rbind, lapply(c("male", "female"), function(b) {
    d <- k[k$bias == b, ]; r <- d[d$ca_fdr < GH_FDR, ]
    data.frame(fcg_bias = b, n = nrow(d), n_stat5ca_responsive = nrow(r), n_repressed = sum(r$ca_l2fc < 0),
      n_induced = sum(r$ca_l2fc > 0), mean_log10_fpkm = mean(log10(d$wx_expression_fpkm[d$wx_expression_fpkm > 0]), na.rm = TRUE))
  }))

  # 6. The two GH-pulse library preparations.
  rep <- m[is.finite(m$gh_any_fdr) & is.finite(m$ghpolya_any_fdr), ]
  pub_rep <- dplyr::inner_join(pub$gh_pulse[c("gene", "gh_any_fdr")], pub$gh_pulse_polya, by = "gene")
  pub_rep <- pub_rep[is.finite(pub_rep$gh_any_fdr) & is.finite(pub_rep$ghpolya_any_fdr), ]
  lib <- gh_2x2(pub_rep$gh_any_fdr < GH_FDR, pub_rep$ghpolya_any_fdr < GH_FDR)
  add("gh_pulse_library_agreement", "gh_pulse_replication", "GSE93381 vs GSE93379, all genes", nrow(pub_rep),
    lib$odds_ratio, "odds_ratio", lib$p)

  # 7. Gonadal versus chromosomal arm: attenuation against the value expected
  # from effect size alone (all Waxman genes, binned on intact |log2FC|).
  wx <- pub$stat5_ko[is.finite(pub$stat5_ko$wx_ctrl_l2fc) & is.finite(pub$stat5_ko$wx_ko_l2fc) & pub$stat5_ko$wx_ctrl_l2fc != 0, ]
  wx$att <- 1 - abs(wx$wx_ko_l2fc) / abs(wx$wx_ctrl_l2fc)
  bins <- c(0, .1, .25, .5, 1, 2, Inf)
  wx$bin <- findInterval(abs(wx$wx_ctrl_l2fc), bins)
  bin_median <- tapply(wx$att, wx$bin, stats::median)
  gh_bg <- 100 * mean(g$gh_any_fdr[!g$fcg_sig] < GH_FDR)
  specificity <- do.call(rbind, lapply(c(GH_GONADAL, GH_CHROMOSOMAL), function(cn) {
    s <- fcg[fcg$contrast == cn & fcg$fdr < GH_FDR, ]
    w <- wx[wx$gene %in% s$gene, ]
    in_gh <- pub$gh_pulse[pub$gh_pulse$gene %in% s$gene & is.finite(pub$gh_pulse$gh_any_fdr), ]
    data.frame(contrast = cn, arm = if (cn %in% GH_GONADAL) "gonadal" else "chromosomal",
      n_significant = nrow(s), median_abs_logFC_significant = stats::median(abs(s$logFC)),
      n_attenuation = nrow(w), observed_attenuation_pct = 100 * stats::median(w$att),
      expected_attenuation_pct = 100 * stats::weighted.mean(bin_median[as.character(sort(unique(w$bin)))],
        as.numeric(table(w$bin))),
      n_in_gh_table = nrow(in_gh), n_gh_responsive = sum(in_gh$gh_any_fdr < GH_FDR),
      gh_responsive_expected_at_background = nrow(in_gh) * gh_bg / 100)
  }))

  # 8. Named enzymes.
  enzymes <- m[m$gene %in% c("Elovl3", "Cers6"), c("gene", "fcg_logFC", "fcg_fdr", "wx_ctrl_l2fc", "wx_ko_l2fc",
    "gh_l2fc90", "gh_any_fdr", "ca_l2fc", "ca_fdr")]

  list(merged = m, statistics = do.call(rbind, stats_rows), attenuation = attenuation,
    attenuation_by_effect = attenuation_by_effect, gh_by_decile = gh_by_decile, gradient = gradient,
    feminisation = feminisation, specificity = specificity, enzymes = enzymes,
    library_agreement = data.frame(both = lib$a, rrna_only = lib$b, polya_only = lib$c, neither = lib$d,
      odds_ratio = lib$odds_ratio, p = lib$p))
}

# Values the reviewer letter (R1.12, R2.2, R2.6) cites, and the 5 December
# diagnostics reproduced; the run stops if any moves. FCG-only attenuation was
# 32.2% (n = 3,742) in the diagnostic, which matched Waxman symbols without the
# alias map and so dropped Hacd2 (Ptplad2); with it, 32.3% (n = 3,743). The
# letter quotes "32%".
GH_EXPECTED <- c(
  axis_rho_fcg_abs_logfc_gt1 = 0.856, axis_agreement_fcg_abs_logfc_gt1 = 88.9,
  axis_rho_fcg_and_intact_fdr = 0.849, axis_agreement_fcg_and_intact_fdr = 98.6,
  axis_agreement_intact_abs_log2fc_gt1 = 85.3,
  attenuation_fcg_significant = 32.3, attenuation_fcg_and_intact_abs_log2fc_gt1 = 58.7,
  attenuation_fcg_and_intact_fdr = 57.9, attenuation_swapped_roles = -20.8,
  gh_pulse_or_unmatched = 2.56, gh_pulse_or_mantel_haenszel = 1.50, gh_pulse_or_expression_matched = 1.74,
  gh_gradient_Q4_observed = 19.4, gh_gradient_Q5_observed = 24.7,
  gh_gradient_Q4_expected = 11.5, gh_gradient_Q5_expected = 11.5,
  stat5ca_or_unmatched = 13.97, stat5ca_or_expression_matched = 15.68)

gh_check <- function(res) {
  s <- res$statistics
  got <- stats::setNames(s$value, s$id)[names(GH_EXPECTED)]
  digits <- ifelse(grepl("_or_", names(GH_EXPECTED)), 2L, ifelse(grepl("^axis_rho", names(GH_EXPECTED)), 3L, 1L))
  check <- data.frame(id = names(GH_EXPECTED), cited = unname(GH_EXPECTED), reproduced = unname(got),
    matches = round(got, digits) == GH_EXPECTED, stringsAsFactors = FALSE)
  print(check, row.names = FALSE)
  p <- s$p[s$id == "stat5ca_or_unmatched"]
  if (signif(p, 2) != 4.2e-34) stop("STAT5ca Fisher p moved: ", p, call. = FALSE)
  if (!all(check$matches)) stop("Cited GH/STAT5 values no longer reproduce: ",
    paste(check$id[!check$matches], collapse = ", "), call. = FALSE)
  e <- res$enzymes
  stopifnot(round(e$wx_ctrl_l2fc[e$gene == "Elovl3"], 2) == 5.51, round(e$wx_ko_l2fc[e$gene == "Elovl3"], 2) == 0.95,
    round(e$ca_l2fc[e$gene == "Elovl3"], 2) == -3.13, round(e$wx_ctrl_l2fc[e$gene == "Cers6"], 2) == -1.37,
    round(e$wx_ko_l2fc[e$gene == "Cers6"], 2) == -0.02)
  sp <- res$specificity
  stopifnot(all(sp$n_significant[sp$arm == "chromosomal"] >= 18), all(sp$n_significant[sp$arm == "chromosomal"] <= 35))
  check
}


# ------------------------------------------------------------------ panels
# Figure S6A-D and Table S32. Panels read only the analysed tables above.
GH_NAMED <- c("Elovl3", "Cers6")
GH_TABLE_S32 <- c("gene", "fcg_logFC", "fcg_fdr", "fcg_sig", "wx_ctrl_l2fc", "wx_ctrl_fdr", "wx_ko_l2fc", "wx_ko_fdr",
  "gh_l2fc30", "gh_fdr30", "gh_l2fc90", "gh_fdr90", "gh_l2fc240", "gh_fdr240", "gh_any_fdr", "ghpolya_any_fdr",
  "ca_l2fc", "ca_fdr", "wx_expression_fpkm")

gh_panels <- function(res, stem) {
  st <- res$statistics
  stat <- function(id, col = "value") st[[col]][st$id == id]
  cols <- c("Female-biased" = "#e54141", "Male-biased" = "#4173d8")
  m <- res$merged
  g <- m[which(m$fcg_sig & abs(m$fcg_logFC) > 1 & is.finite(m$wx_ctrl_l2fc)), ]
  stopifnot(nrow(g) == stat("axis_rho_fcg_abs_logfc_gt1", "n"))
  g$bias <- ifelse(g$fcg_logFC > 0, "Male-biased", "Female-biased")
  # The named enzymes are circled whether or not the FCG effect exceeds 1 SD (Cers6 does not).
  named <- m[m$gene %in% GH_NAMED, ]
  stopifnot(nrow(named) == length(GH_NAMED))
  pG <- ggplot2::ggplot(g, ggplot2::aes(fcg_logFC, wx_ctrl_l2fc)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(colour = bias), size = .7, alpha = .7) +
    ggplot2::geom_point(data = named, shape = 21, fill = NA, colour = "black", size = 1.6, stroke = .35) +
    msp_labels(named, ggplot2::aes(label = gene), italic = TRUE, colour = "black") +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    # x is the FCG pseudobulk coefficient, a difference of mean per-gene z-scores, so its unit is a
    # standard deviation and not a log2 fold change (24 December 2026; see gh_analyse above). y is a
    # genuine log2 fold change, from the authors' edgeR table for GSE103885.
    ggplot2::labs(x = "FCG hepatocyte difference, testes vs ovaries (SD)", y = "Intact liver log2FC (male vs female)",
      subtitle = sprintf("Spearman rho = %.3f, %.1f%% same direction, n = %d", stat("axis_rho_fcg_abs_logfc_gt1"),
        stat("axis_agreement_fcg_abs_logfc_gt1"), nrow(g))) + msp_theme() + ggplot2::theme(legend.position = "top")
  h <- res$specificity
  h$contrast <- factor(h$contrast, rev(h$contrast))
  hl <- rbind(data.frame(contrast = h$contrast, arm = h$arm, kind = "Observed", value = h$observed_attenuation_pct),
    data.frame(contrast = h$contrast, arm = h$arm, kind = "Expected from effect size", value = h$expected_attenuation_pct))
  pH <- ggplot2::ggplot(hl, ggplot2::aes(value, contrast)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") +
    ggplot2::geom_line(ggplot2::aes(group = contrast), colour = "grey70", linewidth = .3) +
    ggplot2::geom_point(ggplot2::aes(shape = kind, colour = arm), size = 1.6) +
    ggplot2::scale_shape_manual(values = c("Observed" = 16, "Expected from effect size" = 1), name = NULL) +
    ggplot2::scale_colour_manual(values = c(gonadal = "#7b3294", chromosomal = "#008837"), name = NULL) +
    ggplot2::labs(x = "Median loss of sex bias in Stat5a/b-knockout liver (%)", y = NULL) + msp_theme() +
    ggplot2::theme(legend.position = "top", legend.box = "vertical")
  d <- res$gh_by_decile
  pI <- ggplot2::ggplot(d, ggplot2::aes(factor(expression_decile), odds_ratio)) +
    ggplot2::geom_hline(yintercept = 1, linewidth = .25, colour = "grey60") +
    ggplot2::geom_hline(yintercept = stat("gh_pulse_or_mantel_haenszel"), linewidth = .3, linetype = 2, colour = "grey30") +
    ggplot2::geom_col(fill = "grey55", width = .7) + ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Expression decile (intact liver)", y = "Odds ratio, GH-pulse responsive\n(gonadal sex-biased vs other genes)",
      subtitle = sprintf("Expression-matched OR = %.2f (dashed)\nUnmatched OR = %.2f", stat("gh_pulse_or_mantel_haenszel"),
        stat("gh_pulse_or_unmatched"))) + msp_theme()
  f <- res$feminisation
  fl <- rbind(data.frame(bias = f$fcg_bias, response = "Repressed by STAT5ca", n = f$n_repressed),
    data.frame(bias = f$fcg_bias, response = "Induced by STAT5ca", n = f$n_induced))
  fl$bias <- factor(ifelse(fl$bias == "male", "Male-biased", "Female-biased"), c("Male-biased", "Female-biased"))
  pJ <- ggplot2::ggplot(fl, ggplot2::aes(bias, n, fill = response)) + ggplot2::geom_col(width = .65) +
    ggplot2::scale_fill_manual(values = c("Repressed by STAT5ca" = "grey30", "Induced by STAT5ca" = "grey75"), name = NULL) +
    ggplot2::labs(x = "FCG hepatocyte gonadal bias", y = "STAT5ca-responsive genes (FDR < 0.05)",
      subtitle = sprintf("Odds ratio = %.2f, Fisher p = %.1e", stat("stat5ca_or_unmatched"), stat("stat5ca_or_unmatched", "p"))) +
    msp_theme() + ggplot2::theme(legend.position = "top")
  manuscript_panel_graphics(pG, paste0(stem, "FigureS6A"), 90, 85)
  manuscript_panel_graphics(pH, paste0(stem, "FigureS6B"), 90, 70)
  manuscript_panel_graphics(pI, paste0(stem, "FigureS6C"), 90, 70)
  manuscript_panel_graphics(pJ, paste0(stem, "FigureS6D"), 70, 75)
  list(A = g[, c("gene", "fcg_logFC", "fcg_fdr", "wx_ctrl_l2fc", "wx_ctrl_fdr", "bias")],
    B = hl, C = d, D = fl)
}

# --------------------------------------------------------------------- run
run_gh_stat5_public <- function(args = commandArgs(TRUE)) {
  usage <- paste("Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R",
    "--fetch | --validate-only | --output=FRESH_DIR  [--public-dir=DIR]")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  dir_arg <- grep("^--public-dir=", args, value = TRUE)
  public_dir <- if (length(dir_arg)) sub("^--public-dir=", "", dir_arg) else GH_PUBLIC_DIR
  args <- setdiff(args, dir_arg)
  if (length(args) != 1L || !grepl("^--(fetch|validate-only|output=.+)$", args)) stop(usage, call. = FALSE)
  if (identical(args, "--fetch")) return(invisible(gh_fetch(public_dir)))
  validate <- identical(args, "--validate-only")
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  paths <- gh_verify(public_dir)
  fcg <- gh_fcg()
  res <- gh_analyse(fcg, gh_read_public(paths))
  message("Merged FCG hepatocyte Testes vs Ovaries with GSE103885: ", nrow(res$merged), " genes")
  print(res$specificity, row.names = FALSE)
  check <- gh_check(res)
  if (validate) return(invisible(res))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  for (d in c("tables", "panels", "source_data")) dir.create(file.path(staging, d), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  src <- gh_panels(res, file.path(staging, "panels", ""))
  for (p in names(src)) utils::write.csv(src[[p]], file.path(staging, "source_data", paste0("FigureS6", p, ".csv")), row.names = FALSE, na = "")
  utils::write.csv(res$merged[, GH_TABLE_S32], file.path(staging, "tables", "TableS32_gh_stat5_public_reanalysis.csv"), row.names = FALSE, na = "")
  out <- list(
    gh_stat5_statistics = res$statistics, gh_stat5_cited_values = check,
    fcg_vs_gh_stat5_genes = res$merged, stat5ko_attenuation_by_selection = res$attenuation,
    stat5ko_attenuation_by_intact_effect = res$attenuation_by_effect,
    gh_pulse_enrichment_by_expression_decile = res$gh_by_decile,
    gh_pulse_by_gonadal_effect_quintile = res$gradient, stat5ca_feminisation = res$feminisation,
    gonadal_vs_chromosomal_attenuation = res$specificity, named_enzymes = res$enzymes,
    gh_pulse_library_agreement = res$library_agreement)
  for (n in names(out)) utils::write.csv(out[[n]], file.path(staging, "tables", paste0(n, ".csv")), row.names = FALSE, na = "")
  m <- gh_manifest()
  prov <- rbind(data.frame(path = GH_FCG_TABLE, sha256 = digest::digest(GH_FCG_TABLE, file = TRUE, algo = "sha256"),
    source = "Workflow 02"), data.frame(path = file.path(GH_PUBLIC_DIR, m$file), sha256 = m$sha256, source = m$url))
  utils::write.csv(prov, file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the GH/STAT5 public reanalysis to ", output)
}

if (sys.nframe() == 0L) run_gh_stat5_public()
