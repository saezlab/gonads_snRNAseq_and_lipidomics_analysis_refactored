#!/usr/bin/env Rscript
# Workflow 33: does gonadal hormone replacement restore the sex-biased liver
# programmes of this paper? (Manuscript Results sections 3 and 5; Figure S17C and
# Figure S5E.)
#
# The hormone replacement arm of the gonadectomy cohort (csb177, 38 mice in
# eight groups) was profiled with paired pericentral/periportal pseudobulks per
# mouse, but until 17 December 2026 nothing downstream read them: workflow 00c
# wrote gdx_zonation_pseudobulks_score_8group.rds and no analysis consumed it.
# Figure S5C-D used only the whole-hepatocyte and lipid arms of the same mice.
#
# This workflow asks three questions of those zone profiles:
#   1. Which genes carry sex-biased ZONATION in the sham-operated mice, i.e. a
#      different pericentral-minus-periportal contrast in males and females.
#   2. Does gonadectomy abolish that sex bias, and do testosterone or estradiol
#      restore it? Same restoration statistic as Figure S5C-D: Spearman rho
#      between each contrast and the sham sex axis, the percentage of features
#      moving towards the male pattern, and the slope of the contrast logFC on
#      the sham sex logFC (the fraction of the sex axis traversed).
#   3. Do the 173 sex-polarised zonation genes of Figure 5 / Table S27, defined
#      in the FCG cohort, reproduce in this independent wild-type cohort, and do
#      they follow the hormone arms? Figure 5 otherwise rests on FCG alone, and
#      the manuscript's "consistent with a role for testosterone in amplifying
#      zonation-biased transcriptional specialization" is untested.
#   4. Do the hormones induce the gonadal sex-biased REGULATORY PROGRAMME of
#      Figures 2-3 (MOFA Factor 1 hepatocyte weights and decoupleR TF activity),
#      and is that induction zone-specific? Asked in order to decide whether
#      the result belongs with Figure 3 or Figure 5. It is
#      scored on the whole-hepatocyte profiles and again within each zone.
#
# Inputs are tracked: the two counts-only transports exported by
# scripts/maintenance/export_cell_type_counts.R, the Workflow 05 table, the
# Workflow 02 FCG sex fit, the Workflow 04 MOFA weights and the TF regulons.
# Zone profiles are paired within mouse, so the fit blocks on mouse with
# limma duplicateCorrelation; the zonation contrasts are differences of
# (pericentral - periportal) between groups, while the programme contrasts of
# question 4 are differences between groups within one zone.
#
# See docs/workflow_plans/33_gdx_hormone_zonation.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/core/cell_type_counts.R")
suppressPackageStartupMessages(source("scripts/core/enrichment_analysis.R"))  # run_tf_activity

HZ_ROLE <- "gdx_hormone_zonation"
HZ_HEPS_ROLE <- "gdx_hormone_cell_types"
# Rule B: a sham-versus-gonadectomy comparison is between VEHICLE animals, for which no
# hormone was ever intended, so no mouse is excluded for a lost pump. The two
# sham-versus-GDX rows, and with them the left-hand scatter of Figure S17C, therefore
# come from the 22 vehicle mice, not from the 38-mouse hormone fit; the hormone rows
# and the right-hand scatter stay on the 38-mouse fit (rule A).
HZ_VEHICLE_ROLE <- "gdx_zonation"
HZ_FIG5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv"
HZ_FCG_SEX <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData"
HZ_MOFA <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/main_model_RNA_lipid_weight.RData"
HZ_REGULONS <- "support/TF_regulons.RData"
HZ_FDR <- 0.05
HZ_AMPLITUDE_GENES <- 2000L

# Group sizes of the eight-group cohort, alphabetical (failed pumps dropped).
HZ_GROUP_N <- c(f_g_e = 6L, f_g_t = 6L, f_g_v = 5L, f_s_v = 6L,
  m_g_e = 3L, m_g_t = 4L, m_g_v = 4L, m_s_v = 4L)
# The vehicle cohort under rule B: every vehicle mouse, pump or no pump.
HZ_VEHICLE_GROUP_N <- c(f_g_v = 5L, f_s_v = 6L, m_g_v = 5L, m_s_v = 6L)

# (pericentral - periportal) in one group.
hz_zone <- function(g) sprintf("(%s_PC - %s_PP)", g, g)

HZ_CONTRASTS <- c(
  zon_sham_sex = sprintf("%s - %s", hz_zone("m_s_v"), hz_zone("f_s_v")),
  zon_m_gdx    = sprintf("%s - %s", hz_zone("m_g_v"), hz_zone("m_s_v")),
  zon_f_gdx    = sprintf("%s - %s", hz_zone("f_g_v"), hz_zone("f_s_v")),
  zon_m_testo  = sprintf("%s - %s", hz_zone("m_g_t"), hz_zone("m_g_v")),
  zon_m_e2     = sprintf("%s - %s", hz_zone("m_g_e"), hz_zone("m_g_v")),
  zon_f_testo  = sprintf("%s - %s", hz_zone("f_g_t"), hz_zone("f_g_v")),
  zon_f_e2     = sprintf("%s - %s", hz_zone("f_g_e"), hz_zone("f_g_v")))

# Rule B: the same sham sex axis and the two gonadectomy contrasts, fitted on all
# 22 vehicle mice. The reference axis is refitted here too, because a restoration
# rho is only meaningful when the contrast and the axis it is measured against
# come from one model.
HZ_VEHICLE_CONTRASTS <- HZ_CONTRASTS[c("zon_sham_sex", "zon_m_gdx", "zon_f_gdx")]
# Which fit each zonation_restoration.csv / Table S10c row is taken from.
HZ_VEHICLE_ROWS <- c("zon_m_gdx", "zon_f_gdx")

# Values held so that a change in the fit is noticed. This workflow is new, so
# these are its own first run, not values the documents cite.
# Update them together with the plan if the fit changes.
# rho_m_gdx moved from -0.841 to -0.871, when the two
# sham-versus-gonadectomy rows moved to the rule-B vehicle fit; the hormone rows
# are untouched.
HZ_REGRESSION <- list(
  genes_tested = 14149L, sham_sex_zonation_genes = 57L,
  vehicle_genes_tested = 12883L, vehicle_mice = 22L,
  vehicle_sham_sex_zonation_genes = 99L,
  rho_m_gdx = -0.871, rho_m_testo = 0.779, rho_f_testo = 0.606,
  # Figure 5 set = Table S13, 173 genes
  fig5_testable = 160L, fig5_sham_sex_rho = 0.686, fig5_m_testo_rho = 0.594,
  # Figure S17C, added 24 December 2026 with the rebuilt bottom row.
  fig5_vehicle_testable = 153L, fig5_vehicle_m_gdx_rho = -0.542,
  # The mouse-level test of the sham sex axis, added 1 January 2027 (--sham-permutation).
  fig5_sham_perm_rho_p = 0.005, fig5_sham_perm_pct_p = 0.014)

# `male_shams`: mice to be called sham males instead of the recorded ones, for hz_sham_permutation().
hz_fit <- function(role = HZ_ROLE, group_n = HZ_GROUP_N, male_shams = NULL) {
  src <- ctc_read(role)
  p <- src$profiles
  stopifnot(all(c("sample_name", "zonation_type", "group") %in% names(p)),
    identical(sort(unique(p$zonation_type)), c("Pericentral", "Periportal")))
  grp <- gsub("-", "_", p$group)
  if (!is.null(male_shams)) {
    sham <- grp %in% c("m_s_v", "f_s_v")
    stopifnot(all(male_shams %in% p$sample_name[sham]))
    grp[sham] <- ifelse(p$sample_name[sham] %in% male_shams, "m_s_v", "f_s_v")
  }
  zone <- ifelse(p$zonation_type == "Pericentral", "PC", "PP")
  gz <- factor(paste(grp, zone, sep = "_"))
  mouse <- factor(p$sample_name)
  # Every mouse must contribute exactly one pericentral and one periportal
  # profile, and the groups must be the documented roster of this cohort.
  stopifnot(nlevels(gz) == 2L * length(group_n), all(table(mouse) == 2L),
    identical(as.vector(table(grp[zone == "PC"])[names(group_n)]), as.vector(group_n)))

  y <- edgeR::DGEList(src$counts)
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, group = gz), , keep.lib.sizes = FALSE])
  des <- stats::model.matrix(~ 0 + gz)
  colnames(des) <- levels(gz)
  # voom and duplicateCorrelation are iterated once: the first pass supplies the
  # weights used to estimate the within-mouse correlation, the second uses it.
  v <- limma::voom(y, des, adaptive.span = FALSE)
  dc <- limma::duplicateCorrelation(v, des, block = mouse)
  v <- limma::voom(y, des, block = mouse, correlation = dc$consensus, adaptive.span = FALSE)
  dc <- limma::duplicateCorrelation(v, des, block = mouse)
  fit <- limma::lmFit(v, des, block = mouse, correlation = dc$consensus)
  list(fit = fit, design = des, genes = rownames(y), consensus = dc$consensus,
    n_profiles = ncol(src$counts), n_mice = nlevels(mouse), source = src$manifest,
    E = v$E, mouse = as.character(mouse), group = grp, zone = zone)
}

# logFC/t/FDR of every named contrast, as gene x contrast matrices.
hz_contrasts <- function(f, contrasts) {
  cm <- limma::makeContrasts(contrasts = contrasts, levels = f$design)
  colnames(cm) <- names(contrasts)
  ef <- limma::eBayes(limma::contrasts.fit(f$fit, cm))
  grab <- function(col) {
    m <- vapply(names(contrasts), function(k)
      limma::topTable(ef, coef = k, number = Inf, sort.by = "none")[[col]], numeric(length(f$genes)))
    rownames(m) <- f$genes
    m
  }
  list(logFC = grab("logFC"), t = grab("t"), FDR = grab("adj.P.Val"))
}

# The restoration statistic of Figure S5C-D, applied to zonation. `fit` and
# `n_mice` record which model the row came from: rule B (22 vehicle mice) for
# the two gonadectomy rows, rule A (38 mice) for the four hormone rows. Each row
# is measured against the sham sex axis of its OWN fit, so no correlation ever
# crosses two models.
hz_restoration <- function(x, reference = "zon_sham_sex", fit = NA_character_, n_mice = NA_integer_) {
  sb <- x$FDR[, reference] < HZ_FDR
  s <- sign(x$t[sb, reference])
  do.call(rbind, lapply(setdiff(colnames(x$t), reference), function(k) {
    m <- stats::lm(x$logFC[sb, k] ~ x$logFC[sb, reference])
    ci <- stats::confint(m)[2L, ]
    data.frame(contrast = k, fit = fit, n_mice = n_mice, n_sex_biased = sum(sb),
      rho_with_sex = stats::cor(x$t[sb, k], x$t[sb, reference], method = "spearman"),
      pct_towards_male = 100 * mean(sign(x$t[sb, k]) == s),
      slope_logFC = unname(stats::coef(m)[2L]), slope_lo = ci[[1L]], slope_hi = ci[[2L]])
  }))
}

# Per-mouse replicates: the restoration statistic for each mouse of the treated
# group. A mouse's zonation is its own pericentral minus periportal voom
# log-CPM (both profiles come from the same mouse, so this is paired); its shift
# is that zonation minus the mean zonation of the comparison group's mice, and
# its rho is the Spearman correlation of the shift with the sham sex axis t over
# the same sham sex-biased genes as hz_restoration. The group rho of
# hz_restoration stays the statistic the text cites.
HZ_REPLICATE_CONTRASTS <- c(zon_m_gdx = "m_g_v:m_s_v", zon_m_testo = "m_g_t:m_g_v",
  zon_f_gdx = "f_g_v:f_s_v", zon_f_testo = "f_g_t:f_g_v")

hz_replicates <- function(f, x, reference = "zon_sham_sex",
                          keys = names(HZ_REPLICATE_CONTRASTS), group_n = HZ_GROUP_N,
                          fit = NA_character_) {
  sb <- x$FDR[, reference] < HZ_FDR
  axis <- x$t[sb, reference]
  mice <- unique(data.frame(mouse = f$mouse, group = f$group))
  zon <- vapply(mice$mouse, function(m) {
    pc <- which(f$mouse == m & f$zone == "PC"); pp <- which(f$mouse == m & f$zone == "PP")
    stopifnot(length(pc) == 1L, length(pp) == 1L)
    f$E[sb, pc] - f$E[sb, pp]
  }, numeric(sum(sb)))
  do.call(rbind, lapply(keys, function(k) {
    g <- strsplit(HZ_REPLICATE_CONTRASTS[[k]], ":", fixed = TRUE)[[1L]]
    treated <- mice$mouse[mice$group == g[1L]]
    base <- rowMeans(zon[, mice$mouse[mice$group == g[2L]], drop = FALSE])
    stopifnot(length(treated) == group_n[[g[1L]]])
    do.call(rbind, lapply(treated, function(m) data.frame(contrast = k, fit = fit, mouse = m, group = g[1L],
      comparison_group = g[2L], n_sex_biased = sum(sb),
      rho_with_sex = stats::cor(zon[, m] - base, axis, method = "spearman"))))
  }))
}

# Zonation amplitude per group: how strongly genes are zonated at all, and how
# similar each group's zonation profile is to the sham males'. A loss of the
# SEX bias without a loss of amplitude means zonation itself is intact.
hz_amplitude <- function(f) {
  groups <- names(HZ_GROUP_N)
  zc <- vapply(groups, function(g) {
    cm <- limma::makeContrasts(contrasts = hz_zone(g), levels = f$design)
    limma::topTable(limma::eBayes(limma::contrasts.fit(f$fit, cm)), number = Inf, sort.by = "none")$logFC
  }, numeric(length(f$genes)))
  rownames(zc) <- f$genes
  top <- rank(-rowMeans(abs(zc)), ties.method = "first") <= HZ_AMPLITUDE_GENES
  data.frame(group = groups, n_mice = unname(HZ_GROUP_N),
    zonation_sd = apply(zc[top, ], 2L, stats::sd),
    rho_with_sham_male = stats::cor(zc[top, ], zc[top, "m_s_v"], method = "spearman")[, 1L],
    row.names = NULL)
}

# The FCG sex-polarised zonation genes of Figure 5 (Table S13: 173 at threshold 4.4), tested here.
# Table S27 scores zonation as periportal-minus-pericentral, the opposite
# polarity to this fit, so its interaction t is negated before comparison; the
# check below fails if that convention ever changes.
hz_fig5 <- function(x, fit = NA_character_, check_polarity = TRUE) {
  s27 <- utils::read.csv(HZ_FIG5, stringsAsFactors = FALSE)
  stopifnot(all(c("gene", "category", "interaction_t", "zonation_testes_t") %in% names(s27)), nrow(s27) > 1L)  # 173 at 4.4
  g <- intersect(s27$gene, rownames(x$t))
  ref <- -s27$interaction_t[match(g, s27$gene)]
  polarity <- stats::cor(s27$zonation_testes_t[match(g, s27$gene)], x$t[g, "zon_sham_sex"], method = "spearman")
  if (check_polarity && polarity > 0) stop("Table S27 polarity has changed; re-check the sign convention", call. = FALSE)
  rows <- do.call(rbind, lapply(colnames(x$t), function(k) {
    agree <- sum(sign(x$t[g, k]) == sign(ref))
    data.frame(contrast = k, fit = fit, n_genes = length(g),
      rho_with_fcg_interaction = stats::cor(x$t[g, k], ref, method = "spearman"),
      pct_same_direction = 100 * agree / length(g),
      binomial_p = stats::binom.test(agree, length(g), 0.5)$p.value)
  }))
  list(summary = rows, genes = data.frame(gene = g, fit = fit,
    fcg_interaction_t = -ref, fcg_category = s27$category[match(g, s27$gene)],
    x$t[g, , drop = FALSE], row.names = NULL, check.names = FALSE))
}

# The same two statistics of the sham sex axis, tested with the mouse as the unit. The 160 genes are
# co-regulated, so the binomial p of hz_fig5 is far too small. Every one of the choose(10, 4) = 210 ways
# to call four of the ten shams male is refitted in full, both zones of a mouse moving together. The
# recorded labelling is one of them, so the smallest possible p is 1/210 = 0.0048.
hz_sham_permutation <- function(cores = 1L) {
  src <- ctc_read(HZ_ROLE)$profiles
  grp <- gsub("-", "_", src$group)
  shams <- sort(unique(src$sample_name[grp %in% c("m_s_v", "f_s_v")]))
  males <- sort(unique(src$sample_name[grp == "m_s_v"]))
  pick <- utils::combn(shams, length(males), simplify = FALSE)
  recorded <- which(vapply(pick, setequal, logical(1L), males))
  stopifnot(length(shams) == 10L, length(pick) == 210L, length(recorded) == 1L)
  draws <- parallel::mclapply(seq_along(pick), function(i) {
    s <- hz_fig5(hz_contrasts(hz_fit(male_shams = pick[[i]]), HZ_CONTRASTS["zon_sham_sex"]), check_polarity = FALSE)$summary
    data.frame(draw = i, recorded = i == recorded, males = paste(pick[[i]], collapse = ";"), n_genes = s$n_genes,
      rho = s$rho_with_fcg_interaction, pct_same_direction = s$pct_same_direction)
  }, mc.cores = cores, mc.preschedule = FALSE)
  stopifnot("A relabelling could not be fitted" = all(vapply(draws, is.data.frame, logical(1L))))
  draws <- do.call(rbind, draws)
  test <- function(statistic, centre) {
    v <- draws[[statistic]]; o <- v[draws$recorded]
    data.frame(contrast = "zon_sham_sex", statistic = statistic, n_genes = draws$n_genes[draws$recorded], observed = o,
      null_q025 = stats::quantile(v, .025, names = FALSE), null_q975 = stats::quantile(v, .975, names = FALSE),
      p_one_sided = mean(v >= o - 1e-9), p_two_sided = mean(abs(v - centre) >= abs(o - centre) - 1e-9),
      relabellings = length(v))
  }
  list(draws = draws, summary = rbind(test("rho", 0), test("pct_same_direction", 50)))
}

# ---- Question 4: the Figure 2-3 regulatory programme ----

# Group contrasts on the whole-hepatocyte profiles of the same 38 mice. This
# refits Table S10a from the tracked transport; hz_programme checks that it
# still gives the published 14,959 genes and 902 sham sex-biased genes.
HZ_HEPS_CONTRASTS <- c(
  m_gdx = "m_g_v - m_s_v", m_testo = "m_g_t - m_g_v", m_e2 = "m_g_e - m_g_v",
  f_gdx = "f_g_v - f_s_v", f_testo = "f_g_t - f_g_v", f_e2 = "f_g_e - f_g_v",
  sham_sex = "m_s_v - f_s_v")

hz_heps_fit <- function() {
  src <- ctc_read(HZ_HEPS_ROLE)
  keep <- src$profiles$cell_type == "Hepatocytes"
  stopifnot(sum(keep) == sum(HZ_GROUP_N))
  grp <- factor(gsub("-", "_", src$profiles$group[keep]))
  y <- edgeR::DGEList(src$counts[, keep])
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, group = grp), , keep.lib.sizes = FALSE])
  des <- stats::model.matrix(~ 0 + grp)
  colnames(des) <- levels(grp)
  list(fit = limma::lmFit(limma::voom(y, des, adaptive.span = FALSE), des), design = des, genes = rownames(y))
}

# The same group contrast taken inside one zone, for both zones.
hz_within_zone_contrasts <- function() {
  one <- function(nm, a, b) stats::setNames(
    c(sprintf("%s_PC - %s_PC", a, b), sprintf("%s_PP - %s_PP", a, b)), paste0(nm, c("_PC", "_PP")))
  c(one("m_gdx", "m_g_v", "m_s_v"), one("m_testo", "m_g_t", "m_g_v"), one("m_e2", "m_g_e", "m_g_v"),
    one("f_gdx", "f_g_v", "f_s_v"), one("f_testo", "f_g_t", "f_g_v"), one("f_e2", "f_g_e", "f_g_v"),
    one("sham_sex", "m_s_v", "f_s_v"))
}

hz_programme <- function(f) {
  heps <- hz_heps_fit()
  xh <- hz_contrasts(heps, HZ_HEPS_CONTRASTS)
  stopifnot(length(heps$genes) == 14959L, sum(xh$FDR[, "sham_sex"] < HZ_FDR) == 902L)
  xz <- hz_contrasts(f, hz_within_zone_contrasts())

  ew <- new.env(); load(HZ_MOFA, envir = ew)
  wt <- get("weights", envir = ew)
  f1 <- stats::setNames(wt$Hepatocytes[, "Factor1"], sub("_Hepatocytes$", "", rownames(wt$Hepatocytes)))
  f1tf <- stats::setNames(wt$Hepatocytes_TFs[, "Factor1"], sub("_Hepatocytes_TFs$", "", rownames(wt$Hepatocytes_TFs)))

  # Factor 1 agreement, per contrast, on hepatocytes and within each zone.
  factor1 <- function(tm, scope) {
    g <- intersect(rownames(tm), names(f1))
    do.call(rbind, lapply(colnames(tm), function(k) {
      ct <- stats::cor.test(tm[g, k], f1[g], method = "spearman", exact = FALSE)
      data.frame(contrast = k, scope = scope, n_genes = length(g),
        rho_with_factor1 = unname(ct$estimate), p_value = ct$p.value)
    }))
  }
  zone_of <- function(k) ifelse(grepl("_PC$", k), "pericentral", "periportal")
  fz <- factor1(xz$t, "zone")
  fz$scope <- zone_of(fz$contrast)
  fz$contrast <- sub("_P[CP]$", "", fz$contrast)
  f1tab <- rbind(factor1(xh$t, "hepatocytes"), fz)

  # TF activity, with the FCG gonadal sex fit as the reference profile.
  ev <- new.env(); load(HZ_FCG_SEX, envir = ev)
  fcg <- get("ttop_full_list", envir = ev)[["Testes vs Ovaries"]][["Hepatocytes"]]
  fcg_t <- stats::setNames(fcg$t_Hepatocytes, fcg$ID)
  g <- Reduce(intersect, list(rownames(xh$t), rownames(xz$t), names(fcg_t)))
  M <- cbind(FCG_sex = fcg_t[g], xh$t[g, ], xz$t[g, ])
  tf <- as.data.frame(run_tf_activity(M, regulon_file = HZ_REGULONS, verbose = FALSE))
  sc <- tapply(tf$score, list(tf$source, tf$condition), identity)[, colnames(M), drop = FALSE]
  i <- intersect(rownames(sc), names(f1tf))
  tftab <- data.frame(contrast = colnames(sc), n_tfs = nrow(sc),
    rho_with_fcg_sex = apply(sc, 2L, function(v) stats::cor(v, sc[, "FCG_sex"], method = "spearman")),
    rho_with_factor1_tf = apply(sc[i, , drop = FALSE], 2L, function(v) stats::cor(v, f1tf[i], method = "spearman")),
    row.names = NULL)
  list(factor1 = f1tab, tf = tftab,
    tf_scores = data.frame(tf = rownames(sc), sc, row.names = NULL, check.names = FALSE))
}

# The published mouse-level p values, read from the promoted --sham-permutation run so that every
# run carries them; hz_sham_permutation() refits all 210 relabellings and takes about an hour.
HZ_SHAM_PERM <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/hormone_zonation/tables/fig5_sham_permutation.csv"

hz_statistics <- function(f, x, rest, amp, fig5, fv, fig5v) {
  perm <- utils::read.csv(HZ_SHAM_PERM)
  stopifnot(perm$relabellings == 210L, perm$n_genes == 160L)
  v <- function(id, value, note) data.frame(id = id, value = value, note = note)
  g <- function(k, col) rest[[col]][rest$contrast == k]
  f5 <- function(k, col) fig5$summary[[col]][fig5$summary$contrast == k]
  f5v <- function(k, col) fig5v$summary[[col]][fig5v$summary$contrast == k]
  hormone <- rest$fit == "hormone_38"
  rbind(
    v("genes_tested", length(f$genes), "after edgeR filterByExpr on the 16 group-by-zone levels"),
    v("profiles", f$n_profiles, "paired pericentral/periportal pseudobulks"),
    v("mice", f$n_mice, "eight groups, failed pumps already excluded"),
    v("duplicate_correlation", f$consensus, "within-mouse consensus correlation"),
    v("vehicle_genes_tested", length(fv$genes), "rule B: after filterByExpr on the 8 vehicle group-by-zone levels"),
    v("vehicle_mice", fv$n_mice, "rule B: all 22 vehicle mice, no pump exclusion"),
    v("vehicle_duplicate_correlation", fv$consensus, "within-mouse consensus correlation of the vehicle fit"),
    v("vehicle_sham_sex_zonation_genes", rest$n_sex_biased[!hormone][1L],
      "rule B: genes with sex-biased zonation in the 12 shams, FDR < 0.05"),
    v("sham_sex_zonation_genes", rest$n_sex_biased[hormone][1L],
      "rule A: genes with sex-biased zonation in the 38-mouse shams, FDR < 0.05"),
    v("rho_m_gdx", g("zon_m_gdx", "rho_with_sex"), "male gonadectomy vs the sham zonation sex axis (rule B, 22 vehicle mice)"),
    v("pct_male_m_gdx", g("zon_m_gdx", "pct_towards_male"), "per cent of those genes moving towards the male pattern"),
    v("rho_m_testo", g("zon_m_testo", "rho_with_sex"), "male gonadectomy + testosterone"),
    v("pct_male_m_testo", g("zon_m_testo", "pct_towards_male"), "per cent towards male"),
    v("rho_m_e2", g("zon_m_e2", "rho_with_sex"), "male gonadectomy + estradiol"),
    v("rho_f_testo", g("zon_f_testo", "rho_with_sex"), "female gonadectomy + testosterone"),
    v("pct_male_f_testo", g("zon_f_testo", "pct_towards_male"), "per cent towards male"),
    v("rho_f_e2", g("zon_f_e2", "rho_with_sex"), "female gonadectomy + estradiol"),
    v("amplitude_sd_min", min(amp$zonation_sd), "smallest per-group zonation amplitude"),
    v("amplitude_sd_max", max(amp$zonation_sd), "largest per-group zonation amplitude"),
    v("fig5_testable", f5("zon_sham_sex", "n_genes"), sprintf("of the %d Figure 5 genes, those expressed here", nrow(utils::read.csv(HZ_FIG5)))),
    v("fig5_sham_sex_rho", f5("zon_sham_sex", "rho_with_fcg_interaction"), "FCG sex-polarised zonation reproduced in the shams"),
    v("fig5_sham_sex_pct", f5("zon_sham_sex", "pct_same_direction"), "per cent agreeing in direction"),
    v("fig5_m_testo_rho", f5("zon_m_testo", "rho_with_fcg_interaction"), "restored by testosterone in gonadectomised males"),
    v("fig5_m_testo_pct", f5("zon_m_testo", "pct_same_direction"), "per cent agreeing in direction"),
    v("fig5_f_testo_rho", f5("zon_f_testo", "rho_with_fcg_interaction"), "imposed by testosterone in gonadectomised females"),
    v("fig5_f_testo_pct", f5("zon_f_testo", "pct_same_direction"), "per cent agreeing in direction"),
    v("fig5_vehicle_testable", f5v("zon_m_gdx", "n_genes"), "rule B: of the Figure 5 genes, those expressed in the vehicle fit"),
      v("fig5_vehicle_m_gdx_rho", f5v("zon_m_gdx", "rho_with_fcg_interaction"), "Figure S17C left: male gonadectomy reverses the FCG zonation axis (rule B)"),
    v("fig5_vehicle_m_gdx_pct", f5v("zon_m_gdx", "pct_same_direction"), "per cent still agreeing in direction"),
    v("fig5_sham_perm_rho_p", perm$p_one_sided[perm$statistic == "rho"],
      "one-sided p of the sham sex rho, the ten shams relabelled (--sham-permutation; 1/210 is the floor)"),
    v("fig5_sham_perm_pct_p", perm$p_one_sided[perm$statistic == "pct_same_direction"],
      "one-sided p of the direction agreement, same relabellings"))
}

hz_check <- function(st) {
  got <- vapply(names(HZ_REGRESSION), function(n) {
    x <- st$value[st$id == n]
    if (is.integer(HZ_REGRESSION[[n]])) round(x) else round(x, 3)
  }, numeric(1L))
  want <- unlist(HZ_REGRESSION)
  check <- data.frame(id = names(want), expected = want, reproduced = got,
    matches = abs(got - want) < 1e-9, row.names = NULL)
  if (!all(check$matches)) {
    stop("Hormone zonation values moved: ", paste(check$id[!check$matches], collapse = ", "),
      ". Update HZ_REGRESSION and the plan together.", call. = FALSE)
  }
  check
}

run_gdx_hormone_zonation <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/33_gdx_hormone_zonation.R --validate-only | --output=FRESH_DIR [--no-panels] | --sham-permutation=FRESH_DIR [--cores=N]"
  if (identical(args, "--help")) return(cat(usage, "\n"))
  if (any(startsWith(args, "--sham-permutation="))) {
    output <- analysis_assert_not_approved_output(sub("^[^=]*=", "", args[startsWith(args, "--sham-permutation=")]))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
    cores <- args[startsWith(args, "--cores=")]
    s <- hz_sham_permutation(if (length(cores)) as.integer(sub("^[^=]*=", "", cores)) else 1L)
    dir.create(output, recursive = TRUE)
    utils::write.csv(s$draws, file.path(output, "fig5_sham_permutation_draws.csv"), row.names = FALSE)
    utils::write.csv(s$summary, file.path(output, "fig5_sham_permutation.csv"), row.names = FALSE)
    return(print(s$summary, row.names = FALSE, digits = 4))
  }
  panels <- !"--no-panels" %in% args
  args <- setdiff(args, "--no-panels")
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }

  # Rule A: the 38-mouse hormone fit, which supplies every hormone contrast.
  f <- hz_fit()
  x <- hz_contrasts(f, HZ_CONTRASTS)
  # Rule B: the 22-mouse vehicle fit, which supplies the two sham-versus-GDX rows.
  fv <- hz_fit(HZ_VEHICLE_ROLE, HZ_VEHICLE_GROUP_N)
  xv <- hz_contrasts(fv, HZ_VEHICLE_CONTRASTS)
  rest_a <- hz_restoration(x, fit = "hormone_38", n_mice = f$n_mice)
  rest <- rbind(hz_restoration(xv, fit = "vehicle_22", n_mice = fv$n_mice),
    rest_a[!rest_a$contrast %in% HZ_VEHICLE_ROWS, , drop = FALSE])
  reps <- rbind(
    hz_replicates(fv, xv, keys = HZ_VEHICLE_ROWS, group_n = HZ_VEHICLE_GROUP_N, fit = "vehicle_22"),
    hz_replicates(f, x, keys = setdiff(names(HZ_REPLICATE_CONTRASTS), HZ_VEHICLE_ROWS), fit = "hormone_38"))
  stopifnot(identical(sort(rest$contrast), sort(setdiff(names(HZ_CONTRASTS), "zon_sham_sex"))),
    !anyDuplicated(rest$contrast))
  amp <- hz_amplitude(f)
  fig5 <- hz_fig5(x, "hormone_38")
  # Figure S17C is the zonation equivalent of Figures 1C and old 2D, so its y axis is MALE GDX versus sham,
  # and rule B puts that contrast in the vehicle fit. The Figure 5 gene set is therefore scored a
  # second time there; 153 of the 160 are testable in the vehicle fit's own expression filter.
  fig5v <- hz_fig5(xv, "vehicle_22")
  st <- hz_statistics(f, x, rest, amp, fig5, fv, fig5v)
  print(rest, row.names = FALSE, digits = 3)
  print(fig5$summary, row.names = FALSE, digits = 3)
  check <- hz_check(st)
  prog <- hz_programme(f)
  print(prog$factor1[prog$factor1$scope == "hepatocytes", ], row.names = FALSE, digits = 3)
  print(prog$tf, row.names = FALSE, digits = 3)
  if (validate) return(invisible(st))

  # Table S10c carries both fits, identified by `fit`: the whole 38-mouse
  # hormone fit (rule A) and the 22-vehicle-mouse fit (rule B) the two
  # sham-versus-GDX rows, and the left-hand scatter of Figure S17C, are read from.
  flat <- function(z, fit) do.call(rbind, lapply(colnames(z$t), function(k) data.frame(
    fit = fit, contrast = k, gene = rownames(z$t), logFC = z$logFC[, k], t = z$t[, k], adj.P.Val = z$FDR[, k])))
  long <- rbind(flat(x, "hormone_38"), flat(xv, "vehicle_22"))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  w <- function(d, file) utils::write.csv(d, file.path(staging, "tables", file), row.names = FALSE, na = "")
  w(long, "TableS10c_hormone_replacement_zonation.csv")
  w(rest, "zonation_restoration.csv")
  w(reps, "zonation_restoration_per_mouse.csv")
  w(amp, "zonation_amplitude.csv")
  # Both fits, each row naming the one it comes from, as Tables S10a-c do since 705b1d5. The per-gene
  # tables stay apart because the two fits do not carry the same contrasts.
  w(rbind(fig5$summary, fig5v$summary), "fig5_zonation_replication.csv")
  w(fig5$genes, "fig5_zonation_genes.csv")
  w(fig5v$genes, "fig5_zonation_genes_vehicle.csv")
  w(st, "hormone_zonation_statistics.csv")
  w(check, "hormone_zonation_regression_values.csv")
  w(prog$factor1, "programme_factor1.csv")
  w(prog$tf, "programme_tf_activity.csv")
  w(prog$tf_scores, "programme_tf_scores.csv")
  if (panels) {
    dir.create(file.path(staging, "panels"), showWarnings = FALSE)
    source("scripts/core/hormone_zonation_panels.R", local = TRUE)
    hz_panels(fig5, fig5v, prog, file.path(staging, "panels"))
  }
  paths <- c(file.path(CTC_ROOT, HZ_ROLE, c("counts.csv", "profiles.csv", "manifest.json")),
    file.path(CTC_ROOT, HZ_VEHICLE_ROLE, c("counts.csv", "profiles.csv", "manifest.json")),
    file.path(CTC_ROOT, HZ_HEPS_ROLE, c("counts.csv", "profiles.csv", "manifest.json")),
    HZ_FIG5, HZ_FCG_SEX, HZ_MOFA, HZ_REGULONS)
  utils::write.csv(data.frame(path = paths,
    sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the hormone zonation results to ", output)
}

if (sys.nframe() == 0L) run_gdx_hormone_zonation()
