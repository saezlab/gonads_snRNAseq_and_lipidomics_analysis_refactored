#!/usr/bin/env Rscript
# Workflow 34: does the acyl chain-length signature of gonadal sex reproduce
# outside the Four Core Genotypes cohort, and is it gonadal rather than
# X-chromosomal? (Reviewer letter, the chain-length and C22 paragraphs;
# transcriptomic counterpart is Workflow 27.)
#
# Three cohorts, all from saved limma fits -- nothing is refitted here:
#   FCG (reference)  results/current/01_.../lipidomic/ttop_full_list.RData,
#                    "Testes vs Ovaries", 1,069 species, 43 mice
#   csb177           TableS10b_hormone_replacement_lipids.csv, 1,129 species,
#                    38 mice in eight groups, seven contrasts
#                    (scripts/figures/figure_s8.R, Workflow 19)
#   XO / XX          TableS5.csv, 799 species, 14 XO vs 10 XX females
#                    (Workflow 19 --cohort=xo)
#
# There is no standalone gonadectomy lipidomics cohort in the repository.
# GDX-vs-sham exists only as the vehicle arms inside csb177 (m_g_v 4 vs m_s_v 4;
# f_g_v 5 vs f_s_v 6), so the gonadectomy and hormone contrasts are not
# independent of one another. See the plan.
#
# Chain parsing and the per-chain tests come from scripts/core/chain_decomposition.R,
# which carries the rules of the published figure_s11.R unchanged. Stage 1
# re-derives the published FCG chain table and stops if it does not match, so a
# change to the shared module cannot silently alter the published analysis.
#
# See docs/workflow_plans/34_chain_length_cohorts.md.
#
# Usage, from the repository root:
#   Rscript scripts/workflows/34_chain_length_cohorts.R --validate-only
#   Rscript scripts/workflows/34_chain_length_cohorts.R [--output=DIR]
# A full rerun needs a fresh output directory; the default is dated.

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  source("scripts/core/chain_decomposition.R")
  source("scripts/core/lipid_classes.R")
})

## ---- arguments and layout --------------------------------------------------
CL_ARGS <- commandArgs(trailingOnly = TRUE)
# --validate-only recomputes everything, including the two reproduction checks
# and every CL_EXPECTED guard, and writes nothing.
CL_VALIDATE <- any(CL_ARGS == "--validate-only")
CL_OUT <- sub("^--output=", "", CL_ARGS[grep("^--output=", CL_ARGS)])
if (!length(CL_OUT)) {
  CL_OUT <- file.path("results/runs", paste0("chain_length_cohorts_", format(Sys.Date(), "%Y%m%d")))
}
CL_TABLES <- file.path(CL_OUT, "tables")
CL_FIGURES <- file.path(CL_OUT, "figures")
if (!CL_VALIDATE) {
  for (d in c(CL_OUT, CL_TABLES, CL_FIGURES)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
cl_table <- function(f) file.path(CL_TABLES, f)
cl_figure <- function(f) file.path(CL_FIGURES, f)
#' write.csv unless --validate-only
cl_write <- function(x, f) if (!CL_VALIDATE) write.csv(x, cl_table(f), row.names = FALSE)
#' ggsave unless --validate-only
cl_save <- function(f, plot, ...) if (!CL_VALIDATE) ggsave(cl_figure(f), plot, ...)

CL_SEC1 <- "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis"
CL_SEC2 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression"
CL_FCG_FIT <- file.path(CL_SEC1, "lipidomic/ttop_full_list.RData")
CL_S10B <- file.path(CL_SEC2, "supplementary_tables/TableS10b_hormone_replacement_lipids.csv")
CL_S5 <- file.path(CL_SEC1, "supplementary_tables/TableS5.csv")
CL_ROSTER <- "data/cohorts/gdx_hormone_replacement/lipidomics_samples_used.csv"
CL_ENRICH <- file.path(CL_SEC1, "lipidomic/enrichment/lipid_class_enrichment_gonadal.csv")
# Renamed FigS11AB -> FigS12AB by the supplementary renumbering on 2026-12-18;
# the panel is S12A/B, as figure_s11.R always was. Accept either name.
CL_PUBLISHED <- file.path(CL_SEC1, "figure_script_source_data",
                          c("FigS12AB_acyl_chain_sex_bias.csv", "FigS11AB_acyl_chain_sex_bias.csv"))

# Values the reviewer letter and the run README cite. A change here is a change
# to a quoted number and must be noticed, as in Workflow 27's GR_EXPECTED.
CL_EXPECTED <- list(
  # 22 Dec 2026, deduplicated lipids + crosswalk (before: 1254, 863, 170, 221, 154; 1207, 874, 942;
  # rho -0.497, 0.526, 0.400, 0.071)
  # 6ccb797: names no longer borrowed, so 2 FCG and 11 csb177 lipids lose chain detail (800, 843, 150 chains; rho XO 0.040)
  fcg_species = 1069L, fcg_chain_resolved = 798L, fcg_single_chain = 152L,
  fcg_no_chain_info = 119L, fcg_published_chains = 146L,
  # 24 Dec 2026: xo_species 798 -> 799 with the regenerated TableS5.csv, promoted in the
  # same commit. The BMP/PG repair gives the XX/XO run 799 kept lipids instead of 798.
  csb177_species = 1129L, csb177_chain_resolved = 832L, xo_species = 799L,
  # 24 Dec 2026, rule B: the male-GDX and sham-sex rows of Table S10b are refitted
  # on all 22 vehicle mice (before: rho -0.511 and 0.419 on 4 vs 4 and 4 vs 6 mice).
  rho_m_gdx = -0.687, rho_m_testo = 0.526, rho_sham_sex = 0.518, rho_xo = 0.035)

cl_check <- function(label, got, want, tol = 0) {
  ok <- if (tol > 0) abs(got - want) <= tol else identical(as.integer(got), as.integer(want))
  cat(sprintf("  %-28s %-12s %s\n", label, format(got),
              if (ok) "as expected" else sprintf("CHANGED (was %s)", format(want))))
  if (!ok) stop(sprintf("Workflow 34: %s changed from %s to %s.", label, format(want), format(got)))
  invisible(TRUE)
}

cl_required <- c(CL_FCG_FIT, CL_S10B, CL_S5, CL_ROSTER, CL_ENRICH)
cl_missing <- cl_required[!file.exists(cl_required)]
if (length(cl_missing)) stop("Workflow 34 missing input(s): ", paste(cl_missing, collapse = ", "))

## ---- stage 1: reproduce the published FCG chain table ----------------------
cat("\n== Stage 1: reproduce the published FCG chain analysis ==\n")
cl_env <- new.env()
load(CL_FCG_FIT, envir = cl_env)
cl_fcg <- cl_env$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(cl_env)
stopifnot(!anyDuplicated(cl_fcg$ID))
cl_check("FCG species", nrow(cl_fcg), CL_EXPECTED$fcg_species)

cl_fcg_dec <- chain_decompose(cl_fcg$ID, cl_fcg$t, cl_fcg$adj.P.Val)
cl_check("FCG chain-resolved", cl_fcg_dec$counts[["chain-resolved"]], CL_EXPECTED$fcg_chain_resolved)
cl_check("FCG single chain", cl_fcg_dec$counts[["single chain"]], CL_EXPECTED$fcg_single_chain)
cl_check("FCG no chain info", cl_fcg_dec$counts[["no chain info"]], CL_EXPECTED$fcg_no_chain_info)

# The class and length filters must not touch the FCG lipidome.
cl_fcg_raw <- chain_decompose(cl_fcg$ID, cl_fcg$t, cl_fcg$adj.P.Val,
                              drop_classes = character(0), max_glyc_carbons = Inf)
stopifnot(identical(cl_fcg_raw$long, cl_fcg_dec$long))
cat("  filters leave the FCG lipidome unchanged\n")

cl_fcg_tab <- chain_table(cl_fcg_dec$long)
cl_pub_file <- CL_PUBLISHED[file.exists(CL_PUBLISHED)]
if (!length(cl_pub_file)) stop("Workflow 34: published FCG chain table not found.")
cat(sprintf("  published reference: %s\n", basename(cl_pub_file[1])))
cl_pub <- read.csv(cl_pub_file[1], stringsAsFactors = FALSE)
cl_check("published chains", nrow(cl_pub), CL_EXPECTED$fcg_published_chains)

cl_key_ours <- paste(cl_fcg_tab$set, cl_fcg_tab$chain)
cl_key_pub <- paste(cl_pub$set, cl_pub$chain)
stopifnot(setequal(cl_key_ours, cl_key_pub))
cl_m <- match(cl_key_pub, cl_key_ours)
# The published CSV was written rounded and read back, so the last binary digit
# can differ from the same value rounded in memory; compare at that precision.
cl_same <- function(a, b) (is.na(a) & is.na(b)) |
  (!is.na(a) & !is.na(b) & (a == b | abs(a - b) <= 1e-10 * pmax(abs(a), abs(b))))
cl_cols <- list(n_species = identity, n_classes = identity, n_reference = identity,
                median_t = function(x) round(x, 3),
                pct_female_biased = function(x) round(x, 1),
                p_ranksum_vs_other = function(x) signif(x, 3),
                p_signedrank_vs_0 = function(x) signif(x, 3),
                fdr_ranksum = function(x) signif(x, 3),
                fdr_signedrank = function(x) signif(x, 3))
cl_bad <- sum(vapply(names(cl_cols), function(cc)
  sum(!cl_same(cl_cols[[cc]](cl_fcg_tab[[cc]][cl_m]), cl_pub[[cc]])), integer(1)))
stopifnot(cl_bad == 0, identical(cl_fcg_tab$classes[cl_m], cl_pub$classes))
cat(sprintf("  VALIDATED: all %d chains reproduce the published table, every column\n", nrow(cl_pub)))

## ---- stage 2: per-chain statistics for every contrast ----------------------
cat("\n== Stage 2: per-chain statistics, all contrasts ==\n")
cl_s10b <- read.csv(CL_S10B, stringsAsFactors = FALSE)
cl_s5 <- read.csv(CL_S5, stringsAsFactors = FALSE)
cl_roster <- read.csv(CL_ROSTER, stringsAsFactors = FALSE)
cl_gs <- table(cl_roster$group)
cl_n <- function(a, b) sprintf("%d vs %d", cl_gs[[a]], cl_gs[[b]])
# Sign conventions from contr_ha in figure_s8.R, all oriented so that positive
# is the male / androgen direction where that is meaningful.
# Rule B (24 December 2026): the three vehicle-only contrasts of Table S10b are
# fitted on all 22 vehicle mice, pump or no pump, so their arm sizes come from
# the 44-mouse roster and not from the 38-mouse lipidomics sample sheet; the four
# hormone contrasts keep rule A. See the `fit` column of Table S10b and
# docs/handoffs/2026-12-24_csb177_deposit_scope.md.
CL_VEH_N <- c(f_g_v = 5L, f_s_v = 6L, m_g_v = 5L, m_s_v = 6L)
cl_vn <- function(a, b) sprintf("%d vs %d", CL_VEH_N[[a]], CL_VEH_N[[b]])
CL_GROUPN <- c(sham_sex = cl_vn("m_s_v", "f_s_v"),
               m_gdx_vs_sham = cl_vn("m_g_v", "m_s_v"), f_gdx_vs_sham = cl_vn("f_g_v", "f_s_v"),
               m_testo_vs_veh = cl_n("m_g_t", "m_g_v"), f_testo_vs_veh = cl_n("f_g_t", "f_g_v"),
               m_e2_vs_veh = cl_n("m_g_e", "m_g_v"), f_e2_vs_veh = cl_n("f_g_e", "f_g_v"),
               xo_vs_xx = "14 vs 10", fcg_gonadal = "sham-operated FCG, see Table S4")
CL_NPAIR <- list(m_gdx_vs_sham = c(5, 6), f_gdx_vs_sham = c(5, 6), m_testo_vs_veh = c(4, 4),
                 m_e2_vs_veh = c(3, 4), f_testo_vs_veh = c(6, 5), f_e2_vs_veh = c(6, 5),
                 sham_sex = c(6, 6), xo_vs_xx = c(14, 10))

cl_inputs <- list()
for (k in unique(cl_s10b$contrast)) {
  d <- cl_s10b[cl_s10b$contrast == k, ]
  cl_inputs[[k]] <- list(cohort = "csb177", ids = d$lipid, t = d$t, fdr = d$adj.P.Val, logFC = d$logFC)
}
cl_inputs[["xo_vs_xx"]] <- list(cohort = "xo", ids = cl_s5$lipid, t = cl_s5$t,
                                fdr = cl_s5$adj.P.Val, logFC = cl_s5$logFC_XO_vs_XX)
cl_check("csb177 species", length(cl_inputs[["sham_sex"]]$ids), CL_EXPECTED$csb177_species)
cl_check("XO species", length(cl_inputs[["xo_vs_xx"]]$ids), CL_EXPECTED$xo_species)

cl_longs <- list(); cl_tabs <- list(); cl_cov <- list()
for (k in names(cl_inputs)) {
  x <- cl_inputs[[k]]
  dd <- chain_decompose(x$ids, x$t, x$fdr)
  cl_longs[[k]] <- dd$long
  cl_tabs[[k]] <- chain_table(dd$long, contrast = k)
  cnt <- dd$counts
  pick <- function(nm) as.integer(if (nm %in% names(cnt)) cnt[[nm]] else 0L)
  cl_cov[[k]] <- data.frame(
    contrast = k, cohort = x$cohort, n_species = length(x$ids),
    chain_resolved = pick("chain-resolved"), single_chain = pick("single chain"),
    no_chain_info = pick("no chain info"), class_excluded = pick("class excluded"),
    n_glyc_chain = length(unique(dd$long$chain[dd$long$position == "glycerolipid chain"])),
    n_nacyl = length(unique(dd$long$chain[dd$long$position == "N-acyl"])),
    stringsAsFactors = FALSE)
}
cl_check("csb177 chain-resolved", cl_cov[["sham_sex"]]$chain_resolved, CL_EXPECTED$csb177_chain_resolved)

cl_longs[["fcg_gonadal"]] <- cl_fcg_dec$long
cl_tabs[["fcg_gonadal"]] <- chain_table(cl_fcg_dec$long, contrast = "fcg_gonadal")
cl_cov[["fcg_gonadal"]] <- data.frame(
  contrast = "fcg_gonadal", cohort = "fcg", n_species = nrow(cl_fcg_dec$species),
  chain_resolved = sum(cl_fcg_dec$species$status == "chain-resolved"),
  single_chain = sum(cl_fcg_dec$species$status == "single chain"),
  no_chain_info = sum(cl_fcg_dec$species$status == "no chain info"), class_excluded = 0L,
  n_glyc_chain = length(unique(cl_fcg_dec$long$chain[cl_fcg_dec$long$position == "glycerolipid chain"])),
  n_nacyl = length(unique(cl_fcg_dec$long$chain[cl_fcg_dec$long$position == "N-acyl"])),
  stringsAsFactors = FALSE)

cl_coverage <- do.call(rbind, cl_cov)
cl_coverage$group_n <- CL_GROUPN[cl_coverage$contrast]
print(cl_coverage, row.names = FALSE)
cl_all <- do.call(rbind, cl_tabs)
cl_all$group_n <- CL_GROUPN[cl_all$contrast]
cl_write(cl_all, "chain_statistics_all_contrasts.csv")
cl_write(cl_coverage, "chain_coverage.csv")

cl_cls_cov <- do.call(rbind, lapply(names(cl_longs), function(k) {
  s <- unique(cl_longs[[k]][, c("ID", "cls", "position")])
  cbind(contrast = k, as.data.frame(table(class = s$cls, position = s$position),
                                    stringsAsFactors = FALSE))
}))
cl_write(cl_cls_cov[cl_cls_cov$Freq > 0, ], "chain_coverage_by_class.csv")

## ---- stage 3: agreement with the FCG gonadal effect ------------------------
cat("\n== Stage 3: agreement with the FCG gonadal effect ==\n")
# TIC normalisation makes abundances compositional: when one large class moves,
# every other species moves the other way. Report the displacement explicitly.
cl_shift <- do.call(rbind, lapply(names(cl_inputs), function(k) {
  tt <- cl_inputs[[k]]$t
  data.frame(contrast = k, n = length(tt), median_t_all = median(tt),
             pct_t_above_0 = 100 * mean(tt > 0),
             p_signedrank_all = wilcox.test(tt, mu = 0)$p.value, stringsAsFactors = FALSE)
}))
cl_ft <- unique(cl_fcg_dec$long[, c("ID", "t")])$t
cl_shift <- rbind(cl_shift, data.frame(
  contrast = "fcg_gonadal", n = length(cl_ft), median_t_all = median(cl_ft),
  pct_t_above_0 = 100 * mean(cl_ft > 0), p_signedrank_all = wilcox.test(cl_ft, mu = 0)$p.value))
cl_shift$group_n <- CL_GROUPN[cl_shift$contrast]
cl_write(cl_shift, "global_shift_diagnostic.csv")
print(cl_shift[, c("contrast", "median_t_all", "pct_t_above_0")], row.names = FALSE, digits = 3)

CL_SETS <- c("any position", "glycerolipid chain", "N-acyl")
cl_ref <- cl_all[cl_all$contrast == "fcg_gonadal", ]
cl_cmp <- do.call(rbind, lapply(setdiff(names(cl_tabs), "fcg_gonadal"), function(k)
  do.call(rbind, lapply(CL_SETS, function(st) {
    a <- cl_all[cl_all$contrast == k & cl_all$set == st, ]
    m <- merge(a, cl_ref[cl_ref$set == st, ], by = "chain", suffixes = c("", "_fcg"))
    m <- m[m$n_species >= CHAIN_MIN_SPECIES & m$n_species_fcg >= CHAIN_MIN_SPECIES, ]
    if (nrow(m) < 3) return(NULL)
    ct <- suppressWarnings(cor.test(m$median_t, m$median_t_fcg, method = "spearman", exact = FALSE))
    sig <- m[m$fdr_signedrank_fcg < 0.05, ]
    agree <- if (nrow(sig)) sum(sign(sig$median_t) == sign(sig$median_t_fcg)) else NA_integer_
    data.frame(contrast = k, set = st, n_chains = nrow(m),
               rho_with_fcg_gonadal = unname(ct$estimate), p_rho = ct$p.value,
               pct_sign_agree = 100 * mean(sign(m$median_t) == sign(m$median_t_fcg)),
               n_fcg_significant = nrow(sig), n_fcg_sig_same_direction = agree,
               pct_fcg_sig_same_direction = if (nrow(sig)) 100 * agree / nrow(sig) else NA_real_,
               p_binom_fcg_sig = if (nrow(sig) >= 3) binom.test(agree, nrow(sig), 0.5)$p.value else NA_real_,
               stringsAsFactors = FALSE)
  }))))
cl_cmp$group_n <- CL_GROUPN[cl_cmp$contrast]
cl_write(cl_cmp, "comparison_with_fcg_gonadal.csv")

# Spearman is rank-based and so immune to a whole-lipidome displacement, but
# sign agreement is not. Recompute both after centring each contrast.
cl_cen <- do.call(rbind, lapply(names(cl_longs), function(k) {
  L <- cl_longs[[k]]
  L$t <- L$t - median(unique(L[, c("ID", "t")])$t)
  chain_table(L, contrast = k)
}))
cl_write(cl_cen, "chain_statistics_median_centred.csv")
cl_cen_ref <- cl_cen[cl_cen$contrast == "fcg_gonadal", ]
cl_cen_cmp <- do.call(rbind, lapply(setdiff(names(cl_longs), "fcg_gonadal"), function(k)
  do.call(rbind, lapply(CL_SETS, function(st) {
    m <- merge(cl_cen[cl_cen$contrast == k & cl_cen$set == st, ],
               cl_cen_ref[cl_cen_ref$set == st, ], by = "chain", suffixes = c("", "_fcg"))
    m <- m[m$n_species >= CHAIN_MIN_SPECIES & m$n_species_fcg >= CHAIN_MIN_SPECIES, ]
    if (nrow(m) < 3) return(NULL)
    ct <- suppressWarnings(cor.test(m$median_t, m$median_t_fcg, method = "spearman", exact = FALSE))
    data.frame(contrast = k, set = st, n_chains = nrow(m), rho_centred = unname(ct$estimate),
               p_rho_centred = ct$p.value,
               pct_sign_agree_centred = 100 * mean(sign(m$median_t) == sign(m$median_t_fcg)),
               stringsAsFactors = FALSE)
  }))))
cl_write(cl_cen_cmp, "comparison_median_centred.csv")

# Species level, over the lipids shared with the FCG fit. Per-chain medians
# average away much of the noise, so this is the honest headline.
cl_fcg_sp <- unique(cl_fcg_dec$long[, c("ID", "t")])
cl_spcmp <- do.call(rbind, lapply(names(cl_inputs), function(k) {
  d <- data.frame(ID = chain_canonical_lipid(cl_inputs[[k]]$ids), t = cl_inputs[[k]]$t,
                  stringsAsFactors = FALSE)
  m <- merge(d[!duplicated(d$ID), ], cl_fcg_sp, by = "ID", suffixes = c("", "_fcg"))
  if (nrow(m) < 10) return(NULL)
  ct <- suppressWarnings(cor.test(m$t, m$t_fcg, method = "spearman", exact = FALSE))
  data.frame(contrast = k, n_species_shared = nrow(m), rho_species_with_fcg = unname(ct$estimate),
             p = ct$p.value, pct_sign_agree = 100 * mean(sign(m$t) == sign(m$t_fcg)),
             stringsAsFactors = FALSE)
}))
cl_spcmp$group_n <- CL_GROUPN[cl_spcmp$contrast]
cl_write(cl_spcmp, "comparison_species_level.csv")
print(cl_spcmp[, c("contrast", "n_species_shared", "rho_species_with_fcg", "p")],
      row.names = FALSE, digits = 3)
cl_rho <- function(k) cl_spcmp$rho_species_with_fcg[cl_spcmp$contrast == k]
cl_check("rho male GDX", cl_rho("m_gdx_vs_sham"), CL_EXPECTED$rho_m_gdx, tol = 5e-3)
cl_check("rho male testosterone", cl_rho("m_testo_vs_veh"), CL_EXPECTED$rho_m_testo, tol = 5e-3)
cl_check("rho csb177 sham sex", cl_rho("sham_sex"), CL_EXPECTED$rho_sham_sex, tol = 5e-3)
cl_check("rho XO vs XX", cl_rho("xo_vs_xx"), CL_EXPECTED$rho_xo, tol = 5e-3)

## ---- stage 4: class level and within-class structure -----------------------
cat("\n== Stage 4: class level and within-class structure ==\n")
cl_mk <- function(ids, t, logFC, contrast) {
  cd <- chain_total_cd(ids)
  data.frame(contrast = contrast, ID = chain_canonical_lipid(ids),
             class = harmonised_lipid_class(chain_canonical_lipid(ids)),
             t = t, logFC = logFC, C = cd[, "C"], DB = cd[, "DB"], stringsAsFactors = FALSE)
}
cl_sp <- do.call(rbind, c(
  lapply(names(cl_inputs), function(k)
    cl_mk(cl_inputs[[k]]$ids, cl_inputs[[k]]$t, cl_inputs[[k]]$logFC, k)),
  list(cl_mk(cl_fcg$ID, cl_fcg$t, cl_fcg$logFC, "fcg_gonadal"))))
cl_sp <- cl_sp[!is.na(cl_sp$C), ]

cl_cls <- do.call(rbind, lapply(unique(cl_sp$contrast), function(k) {
  d <- cl_sp[cl_sp$contrast == k, ]
  do.call(rbind, lapply(sort(unique(d$class)), function(cc) {
    inn <- d$t[d$class == cc]; out <- d$t[d$class != cc]
    if (length(inn) < lipid_class_min_species) return(NULL)
    data.frame(contrast = k, class = cc, n_species = length(inn), median_t = median(inn),
               p_ranksum = wilcox.test(inn, out)$p.value, stringsAsFactors = FALSE)
  }))
}))
cl_cls$q_ranksum <- ave(cl_cls$p_ranksum, cl_cls$contrast, FUN = function(p) p.adjust(p, "BH"))
cl_write(cl_cls, "class_level_tests.csv")

cl_cls_ref <- cl_cls[cl_cls$contrast == "fcg_gonadal", c("class", "median_t", "q_ranksum")]
names(cl_cls_ref) <- c("class", "median_t_fcg", "q_fcg")
cl_cls_cor <- do.call(rbind, lapply(setdiff(unique(cl_cls$contrast), "fcg_gonadal"), function(k) {
  m <- merge(cl_cls[cl_cls$contrast == k, ], cl_cls_ref, by = "class")
  ct <- suppressWarnings(cor.test(m$median_t, m$median_t_fcg, method = "spearman", exact = FALSE))
  data.frame(contrast = k, n_classes = nrow(m), rho = unname(ct$estimate), p = ct$p.value,
             pct_sign_agree = 100 * mean(sign(m$median_t) == sign(m$median_t_fcg)),
             stringsAsFactors = FALSE)
}))
cl_write(cl_cls_cor, "class_level_correlation.csv")
print(cl_cls_cor, row.names = FALSE, digits = 3)

# The eight classes the paper calls: exactly those with p < 0.05 in the
# published class enrichment, with their published direction.
cl_enr <- read.csv(CL_ENRICH, stringsAsFactors = FALSE)
cl_enr <- cl_enr[cl_enr$p_value < 0.05, ]
# Ordered most female- to most male-biased, as the Figure 1D class axis is.
cl_enr <- cl_enr[order(cl_enr$enrichment_score), ]
CL_CALLED <- setNames(sign(cl_enr$enrichment_score), cl_enr$lipid_class)
stopifnot(length(CL_CALLED) == 8L,
          setequal(names(CL_CALLED), c("TG", "PI", "PE", "LPE", "SM", "Cer", "ST", "HexCer")))
cl_called <- do.call(rbind, lapply(unique(cl_cls$contrast), function(k) {
  d <- cl_cls[cl_cls$contrast == k, ]
  m <- d[match(names(CL_CALLED), d$class), ]
  data.frame(contrast = k, class = names(CL_CALLED),
             fcg_direction = ifelse(CL_CALLED > 0, "male", "female"),
             n_species = m$n_species, median_t = m$median_t, q = m$q_ranksum,
             matches_fcg_direction = sign(m$median_t) == CL_CALLED, stringsAsFactors = FALSE)
}))
cl_write(cl_called, "class_eight_called.csv")

# Within-class structure: the model of scripts/core/structural_analysis.R.
CL_MIN_MODEL <- 12L
cl_str <- do.call(rbind, lapply(unique(cl_sp$contrast), function(k) {
  d <- cl_sp[cl_sp$contrast == k, ]
  do.call(rbind, lapply(sort(unique(d$class)), function(cc) {
    dd <- d[d$class == cc & is.finite(d$logFC) & is.finite(d$C) & is.finite(d$DB), ]
    if (nrow(dd) < CL_MIN_MODEL || sd(dd$C) == 0 || sd(dd$DB) == 0) return(NULL)
    co <- summary(lm(logFC ~ C + DB + C:DB, data = dd))$coefficients
    do.call(rbind, lapply(intersect(c("C", "DB", "C:DB"), rownames(co)), function(term)
      data.frame(contrast = k, class = cc, n_species = nrow(dd), term = term,
                 estimate = co[term, 1], p_value = co[term, 4], stringsAsFactors = FALSE)))
  }))
}))
cl_str$q_value <- ave(cl_str$p_value, cl_str$contrast, FUN = function(p) p.adjust(p, "BH"))
cl_str_ref <- cl_str[cl_str$contrast == "fcg_gonadal", c("class", "term", "estimate", "q_value")]
names(cl_str_ref) <- c("class", "term", "estimate_fcg", "q_fcg")
cl_str <- merge(cl_str, cl_str_ref, by = c("class", "term"), all.x = TRUE)
cl_write(cl_str[order(cl_str$contrast, cl_str$class, cl_str$term), ], "within_class_structure.csv")

# This model is also saved for the FCG cohort; reproducing it is a second check
# that the structural port is faithful.
cl_struct_ref_file <- file.path(CL_SEC1, "lipidomic/structural_model/lipid_only_chain_length_effects.csv")
if (file.exists(cl_struct_ref_file)) {
  r <- read.csv(cl_struct_ref_file, stringsAsFactors = FALSE)
  o <- cl_str[cl_str$contrast == "fcg_gonadal" & cl_str$term == "C", ]
  m <- merge(r, o, by.x = "lipid_class", by.y = "class")
  stopifnot(nrow(m) == nrow(r),
            all(abs(m$estimate.x - m$estimate.y) < 1e-8),
            all(abs(m$p_value.x - m$p_value.y) < 1e-8))
  cat(sprintf("  structural model reproduces all %d saved FCG coefficients\n", nrow(m)))
}

# The two regions the paper names.
cl_region <- function(d, cc, Clo, Chi, Dlo, Dhi) {
  dd <- d[d$class == cc, ]
  if (!nrow(dd)) return(NULL)
  sel <- dd$C >= Clo & dd$C <= Chi & dd$DB >= Dlo & dd$DB <= Dhi
  if (sum(sel) < 3 || sum(!sel) < 3) return(NULL)
  data.frame(class = cc, region = sprintf("C%d-%d, DB%d-%d", Clo, Chi, Dlo, Dhi),
             n_in = sum(sel), median_t_in = median(dd$t[sel]), n_out = sum(!sel),
             median_t_out = median(dd$t[!sel]), p = wilcox.test(dd$t[sel], dd$t[!sel])$p.value,
             stringsAsFactors = FALSE)
}
cl_reg <- do.call(rbind, lapply(unique(cl_sp$contrast), function(k) {
  d <- cl_sp[cl_sp$contrast == k, ]
  r <- rbind(cl_region(d, "SM", 38, 42, 1, 3), cl_region(d, "TG", 48, 52, 2, 4))
  if (is.null(r)) NULL else cbind(contrast = k, r)
}))
cl_write(cl_reg, "within_class_regions.csv")

## ---- stage 5: the C22 claim and required sample size -----------------------
cat("\n== Stage 5: C22 and power ==\n")
cl_c22 <- do.call(rbind, lapply(names(cl_longs), function(k) {
  d <- unique(cl_longs[[k]][cl_longs[[k]]$position == "N-acyl", c("ID", "t", "chain")])
  if (!nrow(d)) return(NULL)
  d$len <- as.integer(sub(":.*", "", d$chain))
  s <- do.call(rbind, lapply(split(d, d$len), function(x) data.frame(
    contrast = k, len = x$len[1], n = nrow(x), median_t = median(x$t),
    pct_male = 100 * mean(x$t > 0),
    p_signedrank = if (nrow(x) >= 2) wilcox.test(x$t, mu = 0)$p.value else NA_real_,
    stringsAsFactors = FALSE)))
  s$q_signedrank <- p.adjust(s$p_signedrank, "BH")
  s
}))
cl_write(cl_c22, "c22_nacyl_by_length.csv")

cl_c22sum <- do.call(rbind, lapply(split(cl_c22, cl_c22$contrast), function(d) {
  e <- d[d$n >= CHAIN_MIN_SPECIES, ]
  # Male-biased: median t > 0 with a nominal signed-rank p < 0.05. A sign alone is not enough:
  # after the 22 Dec 2026 deduplication C20 (n = 8) sits at median t +0.45, four of eight species
  # male-leaning, p = 0.64 (before: -0.26, p = 0.36), i.e. unbiased either way.
  positive <- e$len[e$median_t > 0]
  male <- e$len[e$median_t > 0 & !is.na(e$p_signedrank) & e$p_signedrank < 0.05]
  has22 <- 22 %in% e$len
  data.frame(contrast = d$contrast[1], n_lengths_tested = nrow(e),
             positive_median_lengths = paste(sort(positive), collapse = ","),
             male_biased_lengths = paste(sort(male), collapse = ","),
             c22_n = if (has22) e$n[e$len == 22] else NA_integer_,
             c22_median_t = if (has22) e$median_t[e$len == 22] else NA_real_,
             c22_q = if (has22) e$q_signedrank[e$len == 22] else NA_real_,
             c22_is_only_male = length(male) == 1L && male[1] == 22,
             stringsAsFactors = FALSE)
}))
cl_write(cl_c22sum, "c22_summary.csv")
print(cl_c22sum[, c("contrast", "male_biased_lengths", "c22_median_t", "c22_is_only_male")],
      row.names = FALSE, digits = 3)
stopifnot(cl_c22sum$c22_is_only_male[cl_c22sum$contrast == "fcg_gonadal"])

# limma's t for a two-group contrast gives d = t * sqrt(1/n1 + 1/n2), so the n
# per group for 80% power at alpha 0.05 is about 2 * (1.96 + 0.84)^2 / d^2.
cl_power <- do.call(rbind, lapply(names(CL_NPAIR), function(k) {
  d <- unique(cl_longs[[k]][cl_longs[[k]]$position == "N-acyl", c("ID", "t", "chain")])
  d <- d[sub(":.*", "", d$chain) == "22", ]
  if (!nrow(d)) return(NULL)
  n <- CL_NPAIR[[k]]
  eff <- abs(median(d$t)) * sqrt(1 / n[1] + 1 / n[2])
  data.frame(contrast = k, n_per_group = paste(n, collapse = " vs "), n_species_C22 = nrow(d),
             median_t = median(d$t), cohens_d = eff,
             n_needed_per_group_80pct = if (eff > 0) ceiling(15.68 / eff^2) else NA_real_,
             stringsAsFactors = FALSE)
}))
cl_write(cl_power, "c22_power.csv")
print(cl_power, row.names = FALSE, digits = 3)

## ---- stage 6: figures ------------------------------------------------------
cat("\n== Stage 6: figures ==\n")
CL_LAB <- c(fcg_gonadal = "FCG gonadal\n(testes vs ovaries)", sham_sex = "csb177 sham\n(male vs female)",
            m_gdx_vs_sham = "Male GDX\nvs sham", f_gdx_vs_sham = "Female GDX\nvs sham",
            m_testo_vs_veh = "Male GDX+T\nvs vehicle", f_testo_vs_veh = "Female GDX+T\nvs vehicle",
            m_e2_vs_veh = "Male GDX+E2\nvs vehicle", f_e2_vs_veh = "Female GDX+E2\nvs vehicle",
            xo_vs_xx = "XO vs XX\nfemales")
CL_ORD <- c("fcg_gonadal", "sham_sex", "m_gdx_vs_sham", "m_testo_vs_veh", "m_e2_vs_veh",
            "f_gdx_vs_sham", "f_testo_vs_veh", "f_e2_vs_veh", "xo_vs_xx")
# Gonad palette of the plotting config: ovaries/female red, testes/male blue.
CL_COL <- c(female = "#e54141", male = "#4173d8", ns = "grey70")
cl_minus <- function(v) gsub("-", "\u2212", format(v, trim = TRUE))
cl_theme <- theme_bw(base_size = 7) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  strip.background = element_blank(), strip.text = element_text(size = 6, face = "bold"),
  axis.text = element_text(colour = "black", size = 5.5), legend.position = "top",
  legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6),
  panel.spacing = unit(0.18, "cm"), plot.title = element_text(size = 8, face = "bold"),
  plot.subtitle = element_text(size = 6))

pl <- cl_all[cl_all$set %in% c("glycerolipid chain", "N-acyl") & cl_all$n_species >= CHAIN_MIN_SPECIES, ]
pl$panel <- factor(ifelse(pl$set == "N-acyl", "Sphingolipid N-acyl", "Glycerolipid chains"),
                   levels = c("Glycerolipid chains", "Sphingolipid N-acyl"))
pl$dir <- ifelse(is.na(pl$fdr_signedrank) | pl$fdr_signedrank >= 0.05, "ns",
                 ifelse(pl$median_t < 0, "female", "male"))
pl$cf <- factor(CL_LAB[pl$contrast], levels = CL_LAB[CL_ORD])
lev <- unique(pl[order(pl$panel, pl$carbons, pl$double_bonds), c("panel", "chain")])
pl$key <- paste(pl$panel, pl$chain)
pl$ylab <- factor(pl$key, levels = rev(paste(lev$panel, lev$chain)))
pl$yn <- as.numeric(pl$ylab)

pts <- do.call(rbind, lapply(names(cl_longs), function(k) {
  L <- cl_longs[[k]][cl_longs[[k]]$position %in% c("glycerolipid chain", "N-acyl"), ]
  d <- unique(L[, c("ID", "t", "chain", "position")])
  d$contrast <- k
  d$panel <- ifelse(d$position == "N-acyl", "Sphingolipid N-acyl", "Glycerolipid chains")
  d
}))
pts$panel <- factor(pts$panel, levels = levels(pl$panel))
pts$key <- paste(pts$panel, pts$chain)
pts$cf <- factor(CL_LAB[pts$contrast], levels = CL_LAB[CL_ORD])
pts <- pts[paste(pts$contrast, pts$key) %in% paste(pl$contrast, pl$key), ]
pts$ylab <- factor(pts$key, levels = levels(pl$ylab))
set.seed(1)
pts$jy <- as.numeric(pts$ylab) + runif(nrow(pts), -0.22, 0.22)
xr <- quantile(pts$t, c(0.002, 0.998), na.rm = TRUE)
xr <- c(min(xr[1], min(pl$median_t)), max(xr[2], max(pl$median_t)))
ylabs <- setNames(sub("^.* ", "", levels(pl$ylab)), seq_along(levels(pl$ylab)))

p1 <- ggplot() +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_point(data = pts, aes(t, jy), colour = "grey75", size = 0.18, stroke = 0) +
  geom_point(data = pl, aes(median_t, yn, fill = dir), shape = 23, size = 1.3, stroke = 0.2,
             colour = "black") +
  facet_grid(panel ~ cf, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = CL_COL, name = NULL,
                    labels = c(female = "Female / lower", male = "Male / higher", ns = "n.s.")) +
  scale_y_continuous(breaks = seq_along(ylabs), labels = ylabs, expand = expansion(add = 0.6)) +
  scale_x_continuous(labels = cl_minus) +
  coord_cartesian(xlim = xr) +
  labs(x = "Moderated t (positive = male / androgen direction)", y = "Acyl chain",
       title = "Per-chain effect by contrast",
       subtitle = sprintf("Chains carried by >= %d species; diamond = median t, coloured where signed-rank BH q < 0.05",
                          CHAIN_MIN_SPECIES)) +
  cl_theme
cl_save("figure1_per_chain_by_contrast.pdf", p1, width = 13, height = 8.5, device = cairo_pdf)
cl_save("figure1_per_chain_by_contrast.png", p1, width = 13, height = 8.5, dpi = 200)

sp2 <- do.call(rbind, lapply(names(cl_longs), function(k) {
  d <- unique(cl_longs[[k]][cl_longs[[k]]$position == "N-acyl", c("ID", "t", "chain", "fdr")])
  if (!nrow(d)) return(NULL)
  d$len <- as.integer(sub(":.*", "", d$chain))
  d$contrast <- k
  d
}))
sm2 <- do.call(rbind, lapply(split(sp2, list(sp2$contrast, sp2$len), drop = TRUE), function(d)
  data.frame(contrast = d$contrast[1], len = d$len[1], n = nrow(d), median_t = median(d$t),
             pct_female = 100 * mean(d$t < 0), stringsAsFactors = FALSE)))
cl_write(sm2[order(sm2$contrast, sm2$len), ], "sphingolipid_nacyl_by_length.csv")
sp2$cf <- factor(CL_LAB[sp2$contrast], levels = CL_LAB[CL_ORD])
sm2$cf <- factor(CL_LAB[sm2$contrast], levels = CL_LAB[CL_ORD])
sm2$lab_dir <- ifelse(sm2$median_t < 0, "female", "male")
rng <- do.call(rbind, lapply(split(sp2, sp2$contrast), function(d)
  data.frame(contrast = d$contrast[1], lo = min(d$t), hi = max(d$t), stringsAsFactors = FALSE)))
labp <- merge(sm2, rng, by = "contrast")
labp$y_n <- labp$hi + (labp$hi - labp$lo) * 0.17
labp$y_pct <- labp$hi + (labp$hi - labp$lo) * 0.06
labp$cf <- factor(CL_LAB[labp$contrast], levels = CL_LAB[CL_ORD])

p2 <- ggplot() +
  annotate("rect", xmin = 21.5, xmax = 22.5, ymin = -Inf, ymax = Inf, fill = "#4173d8", alpha = 0.10) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_point(data = sp2, aes(len, t), colour = "grey65", size = 0.4, stroke = 0,
             position = position_jitter(width = 0.22, height = 0)) +
  geom_segment(data = sm2, aes(x = len - 0.4, xend = len + 0.4, y = median_t, yend = median_t,
                               colour = lab_dir), linewidth = 0.5) +
  geom_text(data = labp, aes(len, y_n, label = n), size = 1.5) +
  geom_text(data = labp, aes(len, y_pct, label = sprintf("%.0f", pct_female)), size = 1.5,
            colour = "#e54141") +
  facet_wrap(~ cf, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = CL_COL, guide = "none") +
  scale_x_continuous(breaks = seq(14, 26, 2)) +
  scale_y_continuous(labels = cl_minus) +
  labs(x = "Sphingolipid N-acyl chain length (carbons)", y = "Moderated t",
       title = "Sphingolipid N-acyl chain length by contrast",
       subtitle = "Top row: n species. Red row: % of species with t < 0. Bar = median t. C22 shaded.") +
  cl_theme
cl_save("figure2_nacyl_length_by_contrast.pdf", p2, width = 8.5, height = 7, device = cairo_pdf)
cl_save("figure2_nacyl_length_by_contrast.png", p2, width = 8.5, height = 7, dpi = 200)

if (!CL_VALIDATE) writeLines(capture.output(sessionInfo()), file.path(CL_OUT, "sessionInfo.txt"))
cat(if (CL_VALIDATE) "\nWorkflow 34 validate-only: all checks passed, nothing written.\n" else
    sprintf("\nWorkflow 34 complete. Outputs in %s\n", CL_OUT))
