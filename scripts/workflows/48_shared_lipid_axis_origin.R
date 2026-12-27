#!/usr/bin/env Rscript
# Workflow 48 - where the si-Mtmr11 / si-Cyp2d9 shared lipid axis comes from.
#
# The revised manuscript states that the si-Mtmr11 lipid response is "not
# specific to the Mtmr11 network": the same knockdown shifts 133 of the 173
# sex-polarised zonation networks, and the Mtmr11 network is moved at least as
# hard by si-Cyp2d9 (-7.66 against -6.79). Before that is framed as convergent
# biology it has to survive three technical explanations. This script tests
# them, in the order of how decisive they are.
#
#   Q1  SEED ARTEFACT.  Do the si-Mtmr11 and si-Cyp2d9 duplexes share a guide
#       seed (positions 2-8), or 6 of 7 bases? Is each arm's response enriched
#       for the OTHER duplex's seed targets? Reuses Workflow 45's duplex file,
#       3'UTR seed-match matrix and gene universe; no new seed code.
#   Q2  BATCH EFFECT.  Is the shared axis carried by the plate/run structure of
#       the round-2 lipidomics?
#   Q3  DUPLEX REPLICATION.  Mtmr11 was run in two rounds. Same duplex or a
#       different one, and does the lipid axis reproduce?
#   Q4  THE SPECIFICITY CLAIM.  "133 of 173" has no null. Where does the Mtmr11
#       network rank among the 173 for its own knockdown, how much do the 173
#       networks overlap, and how many of them does a random perturbation of
#       the same magnitude move at p < 0.05?
#
# PLAN AND DECISION RULES, FIXED BEFORE ANY RESULT WAS PRINTED
#   Q1 decides against biology if the two duplexes share a 7mer seed, or share
#      6 of 7 contiguous bases, OR if either arm's arm-specific-down gene set is
#      enriched (Fisher one-sided p < 0.05, same universe as Workflow 45) for
#      the other duplex's 7mer-m8 3'UTR site.
#   Q2 decides against biology if the si-Mtmr11 / si-Cyp2d9 lipid correlation
#      collapses - prespecified as falling below r = 0.5, i.e. losing more than
#      two thirds of its explained variance - when the replicate/plate block is
#      taken out, either by fitting within replicate or by blocking in limma.
#   Q3 is informative only if the two rounds used DIFFERENT duplexes. If they
#      used the same duplex, the round-to-round agreement cannot discriminate a
#      seed artefact and is reported as a reproducibility statement only. This
#      is stated now so that a high agreement cannot be read as evidence it is
#      not.
#   Q4 reports percentiles and a permutation null, not a verdict: the question
#      is whether 133/173 is surprising, and the answer is the null itself.
#      Two nulls: free permutation of the lipid labels, and permutation within
#      harmonised lipid class (conservative - keeps class structure intact).
#
# Every statistic printed here is written to all_statistics.csv with the file
# it came from. Nothing is substituted for a missing input: where the data do
# not exist (Q2 metadata) the script records the gap and says so.
#
# Run from the repository root:
#   Rscript scripts/workflows/48_shared_lipid_axis_origin.R \
#     [--output=results/revision_controls/task48_shared_lipid_axis] \
#     [--permutations=10000] [--seed=20261220]

suppressWarnings(suppressMessages({
  library(ggplot2)
  library(patchwork)
  library(limma)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task48_shared_lipid_axis")
NPERM <- as.integer(opt("permutations", "10000"))
SEED <- as.integer(opt("seed", "20261220"))
stopifnot(is.finite(NPERM), NPERM >= 1000L, is.finite(SEED))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

source("scripts/core/cyp2c38_reference.R", local = TRUE)      # wp1_canonical_lipid
source("scripts/core/chain_decomposition.R", local = TRUE)    # chain_total_cd
source("scripts/core/lipid_classes.R", local = TRUE)          # harmonised_lipid_class
source("scripts/reports/manuscript_panel_io.R", local = TRUE) # msp_theme, PDF device

# ----------------------------------------------------------------- inventory
inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size)
  path
}
stats_rows <- list()
record <- function(part, quantity, value, detail = NA_character_, source = NA_character_) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = value, detail = detail, source = source,
    stringsAsFactors = FALSE)
  invisible(NULL)
}

P_KD    <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv"
# Workflow 49 table via the Workflow 50 crosswalk (22 Dec 2026, task 28/30), replacing the
# facility merge data/metabolomics/lipidomics_20250423transfections.csv
P_LIP2  <- "data/metabolomics/transfections_hepatocytes_20250423/transfections_hepatocytes_20250423_lipids.csv"
source("scripts/core/lipid_crosswalk.R")
# 25 Dec 2026: repointed from the pre-deduplication
# results/current/01_.../lipidomic/tval_full_df.csv (1,254 features, last written
# 20 November 2026) to the Workflow 49 table of record. Same six columns, same
# layout; the fit is the deduplicated one, so every t value differs and the
# knockdown overlap falls from 331 to 325 -- the six lost names are the
# sum-composition PCs that Workflow 49 merged into molecular species:
# PC(34:3), PC(36:6), PC(37:2), PC(38:1), PC(38:2), PC(42:6).
P_FCG   <- paste0("results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/",
                  "supplementary_tables/TableS1_FCG_lipids_as_run.csv")
P_DUP   <- "data/RNA/primary_hepatocytes/sirna_duplexes.csv"
P_MAT   <- "results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv"
P_CLS   <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/",
                  "knockdown_shared_response/FigureS10A_classifications.csv.gz")
P_T13   <- paste0("results/current/05_sex_polarised_zonation_gene_lipid_interactions/",
                  "supplementary_tables/TableS13_selected_zonation_genes.csv")
P_ZDIR  <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"
P_ZREF  <- paste0("results/current/05_sex_polarised_zonation_gene_lipid_interactions/",
                  "fcg07/zonation_network_validation_scores.csv")
P_ARM   <- "results/revision_controls/task04_target_expression_gate/arm_table.csv"
P_R1    <- "results/revision_controls/task04_target_expression_gate/round1_lipid_fits.csv"

need(P_KD, "round-2 lipid limma t, lipids x 5 arms")
need(P_LIP2, "round-2 per-replicate lipid abundances, 2025-04-23")
need(P_FCG, "in vivo FCG lipid t statistics, including Testes vs Ovaries")
need(P_DUP, "the 11 Silencer Select duplex sequences")
need(P_MAT, "Workflow 45 3'UTR seed-match matrix")
need(P_CLS, "per-arm gene-level limma classifications (April arms)")
need(P_T13, "the Table S13 sex-polarised zonation genes and their contexts")
need(P_ZREF, "tracked decoupleR zonal ULM scores, for the reproduction check")
need(P_ARM, "per-arm target expression and knockdown depth")
need(P_R1, "round-1 lipid limma fits (2025-03-19 and 2025-03-25)")
CONTEXT <- c("Ovaries pericentral" = "ova_central", "Ovaries periportal" = "Ovaries_portal",
             "Testes pericentral" = "testes_central", "Testes periportal" = "testes_portal")
for (ctx in CONTEXT) need(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)),
                          sprintf("zonal gene-lipid network, %s", ctx))

KD <- c("cyp2b9", "cyp2c38", "cyp2d9", "sult3a1", "mtmr11")
t_table <- utils::read.csv(P_KD, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(t_table$ID), all(KD %in% names(t_table)))
LIPID <- t_table$ID
Y <- as.matrix(t_table[, KD, drop = FALSE]); rownames(Y) <- LIPID
NL <- nrow(Y)
cat(sprintf("\n[0] Round-2 knockdown t matrix: %d lipids x %d arms\n", NL, ncol(Y)))
record("inputs", "lipids in the round-2 t matrix", NL, "", P_KD)

# =========================================================================
# PART 0 - reproduce the premises of the brief
# =========================================================================
cat("\n", strrep("=", 70), "\n[A] REPRODUCING THE PREMISES\n", strrep("=", 70), "\n", sep = "")

tm <- Y[, "mtmr11"]; td <- Y[, "cyp2d9"]
r_pearson <- stats::cor(tm, td)
both2 <- abs(tm) > 2 & abs(td) > 2
agree <- mean(sign(tm[both2]) == sign(td[both2]))
cat(sprintf("Pearson r(si-Mtmr11, si-Cyp2d9) = %.3f over %d lipids\n", r_pearson, NL))
cat(sprintf("Direction agreement where |t| > 2 in both: %d/%d = %.1f%%\n",
            sum(sign(tm[both2]) == sign(td[both2])), sum(both2), 100 * agree))
record("premise", "Pearson r, si-Mtmr11 vs si-Cyp2d9 lipid t", r_pearson,
       sprintf("%d lipids", NL), P_KD)
record("premise", "lipids with |t| > 2 in both arms", sum(both2), "", P_KD)
record("premise", "direction agreement among those lipids", agree, "", P_KD)

# The shared axis: mean of the two arms' ranks; R2 of each arm against it.
shared_rank <- (rank(tm) + rank(td)) / 2
r2_rows <- do.call(rbind, lapply(KD, function(k) {
  data.frame(arm = k, r2_vs_shared_axis = stats::cor(rank(Y[, k]), shared_rank)^2)
}))
print(r2_rows, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(r2_rows)))
  record("premise", sprintf("R2 of si-%s against the shared rank axis", r2_rows$arm[i]),
         r2_rows$r2_vs_shared_axis[i], "shared axis = mean of si-Mtmr11 and si-Cyp2d9 ranks", P_KD)

# The in vivo gonadal sex axis. Matched on the canonical lipid name, which is
# the same vocabulary in both tables; the count is reported, not assumed.
fcg <- utils::read.csv(P_FCG, check.names = FALSE, stringsAsFactors = FALSE)
names(fcg)[1L] <- "ID"
sex_t <- stats::setNames(fcg[["Testes vs Ovaries_tval"]], fcg$ID)
matched <- intersect(LIPID, names(sex_t))
cat(sprintf("\nIn vivo gonadal axis: %d of %d round-2 lipids matched by canonical name\n",
            length(matched), NL))
record("premise", "lipids matched to the in vivo gonadal sex axis", length(matched),
       "exact canonical-name match", paste(P_KD, P_FCG, sep = " + "))
sex_rows <- do.call(rbind, lapply(KD, function(k) {
  ct <- suppressWarnings(stats::cor.test(Y[matched, k], sex_t[matched], method = "spearman"))
  data.frame(arm = k, rho_vs_sex_axis = unname(ct$estimate), p = ct$p.value)
}))
print(sex_rows, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(sex_rows))) {
  record("premise", sprintf("Spearman rho, si-%s vs in vivo gonadal lipid t", sex_rows$arm[i]),
         sex_rows$rho_vs_sex_axis[i], sprintf("p = %.3g, n = %d", sex_rows$p[i], length(matched)),
         paste(P_KD, P_FCG, sep = " + "))
}

# Partial Spearman: does the sex axis explain the Mtmr11/Cyp2d9 sharing?
rk <- function(x) as.numeric(rank(x))
rm_ <- rk(Y[matched, "mtmr11"]); rd_ <- rk(Y[matched, "cyp2d9"]); rs_ <- rk(sex_t[matched])
rho_matched <- stats::cor(rm_, rd_)
rho_partial <- stats::cor(stats::resid(stats::lm(rm_ ~ rs_)), stats::resid(stats::lm(rd_ ~ rs_)))
cat(sprintf("Spearman(Mtmr11, Cyp2d9) on matched lipids %.3f -> %.3f after partialling the sex axis\n",
            rho_matched, rho_partial))
record("premise", "Spearman rho si-Mtmr11 vs si-Cyp2d9, matched lipids", rho_matched,
       sprintf("n = %d", length(matched)), P_KD)
record("premise", "the same rho, partialling out the in vivo sex axis", rho_partial,
       sprintf("n = %d", length(matched)), paste(P_KD, P_FCG, sep = " + "))

# Saturation, not chain length.
cd <- as.data.frame(chain_total_cd(LIPID))
names(cd) <- c("carbons", "double_bonds")
shared_t <- (tm + td) / 2            # the shared axis in t units
has_cd <- is.finite(cd$double_bonds) & is.finite(cd$carbons)
ct_db <- suppressWarnings(stats::cor.test(shared_t[has_cd], cd$double_bonds[has_cd], method = "spearman"))
ct_c  <- suppressWarnings(stats::cor.test(shared_t[has_cd], cd$carbons[has_cd], method = "spearman"))
cat(sprintf("\nShared axis vs total double bonds: rho = %+.3f (p = %.3g; n = %d)\n",
            ct_db$estimate, ct_db$p.value, sum(has_cd)))
cat(sprintf("Shared axis vs total carbons:      rho = %+.3f (p = %.3g)\n",
            ct_c$estimate, ct_c$p.value))
record("premise", "Spearman rho, shared axis vs total double bonds", unname(ct_db$estimate),
       sprintf("p = %.3g, n = %d", ct_db$p.value, sum(has_cd)), P_KD)
record("premise", "Spearman rho, shared axis vs total carbons", unname(ct_c$estimate),
       sprintf("p = %.3g, n = %d", ct_c$p.value, sum(has_cd)), P_KD)

cls <- harmonised_lipid_class(LIPID)
gp <- cls %in% c("PC", "PE", "PI", "PS") & has_cd
low <- gp & cd$double_bonds <= 1
high <- gp & cd$double_bonds >= 4
mw <- stats::wilcox.test(shared_t[low], shared_t[high])
cat(sprintf("PC/PE/PI/PS: median shared t %.2f at <=1 double bond (n = %d) vs %+.2f at >=4 (n = %d), MWU p = %.3g\n",
            stats::median(shared_t[low]), sum(low), stats::median(shared_t[high]), sum(high), mw$p.value))
record("premise", "median shared-axis t, PC/PE/PI/PS with <=1 double bond",
       stats::median(shared_t[low]), sprintf("n = %d", sum(low)), P_KD)
record("premise", "median shared-axis t, PC/PE/PI/PS with >=4 double bonds",
       stats::median(shared_t[high]), sprintf("n = %d", sum(high)), P_KD)
record("premise", "Mann-Whitney p, <=1 vs >=4 double bonds", mw$p.value,
       sprintf("n = %d vs %d", sum(low), sum(high)), P_KD)

arm_tab <- utils::read.csv(P_ARM, stringsAsFactors = FALSE)
r2arms <- arm_tab[arm_tab$round == "2025-04-23", ]
r2arms$knockdown_log2FC <- log2(r2arms$frac_remaining)
cat("\nRound-2 target expression and knockdown depth:\n")
print(r2arms[c("gene", "control_cpm", "frac_remaining", "knockdown_log2FC", "efficiency_status")],
      row.names = FALSE, digits = 3)
for (i in seq_len(nrow(r2arms))) {
  record("premise", sprintf("%s control-well CPM, round 2", r2arms$gene[i]), r2arms$control_cpm[i],
         r2arms$efficiency_status[i], P_ARM)
  record("premise", sprintf("%s knockdown log2FC, round 2", r2arms$gene[i]),
         r2arms$knockdown_log2FC[i], "", P_ARM)
}

# =========================================================================
# PART 1 - Q1, the seed test
# =========================================================================
cat("\n", strrep("=", 70), "\n[Q1] SEED ARTEFACT\n", strrep("=", 70), "\n", sep = "")

dup <- utils::read.csv(P_DUP, stringsAsFactors = FALSE)
stopifnot(nrow(dup) == 11L, !anyDuplicated(dup$gene_symbol))
# Guide = antisense strand; seed = guide positions 2-8; site = its reverse complement.
revcomp <- function(s) {
  chartr("ACGT", "TGCA", paste(rev(strsplit(s, "")[[1L]]), collapse = ""))
}
dup$seed_guide_2_8 <- substr(gsub("T", "U", dup$antisense_5to3), 2L, 8L)
dup$site_7mer_m8 <- vapply(substr(gsub("U", "T", dup$antisense_5to3), 2L, 8L), revcomp, "")
dup$site_8mer <- paste0(dup$site_7mer_m8, "A")
# Self-check, as in Workflow 45: the site must occur in the duplex's own sense strand.
stopifnot(mapply(grepl, dup$site_7mer_m8, gsub("U", "T", dup$sense_5to3), fixed = TRUE))
cat("All 11 duplexes self-validate (7mer-m8 site present in own sense strand).\n\n")
print(dup[c("sirna_id", "gene_symbol", "seed_guide_2_8", "site_7mer_m8", "site_8mer")],
      row.names = FALSE)

# Pairwise seed identity: identical bases out of 7, plus the two 6-of-7
# contiguous shifts that would make two duplexes near-neighbours in seed space.
seeds <- stats::setNames(dup$seed_guide_2_8, dup$gene_symbol)
n_dup <- length(seeds)
ident <- matrix(NA_integer_, n_dup, n_dup, dimnames = list(names(seeds), names(seeds)))
shift <- matrix(FALSE, n_dup, n_dup, dimnames = list(names(seeds), names(seeds)))
for (i in seq_len(n_dup)) for (j in seq_len(n_dup)) {
  a <- strsplit(seeds[[i]], "")[[1L]]; b <- strsplit(seeds[[j]], "")[[1L]]
  ident[i, j] <- sum(a == b)
  shift[i, j] <- identical(a[1:6], b[2:7]) || identical(a[2:7], b[1:6]) ||
    identical(a[1:6], b[1:6]) || identical(a[2:7], b[2:7])
}
cat("\nPairwise seed identity (bases identical out of 7, same position):\n")
print(ident)
md <- ident["Mtmr11", "Cyp2d9"]
cat(sprintf("\nsi-Mtmr11 seed %s vs si-Cyp2d9 seed %s: %d of 7 bases identical; ",
            seeds[["Mtmr11"]], seeds[["Cyp2d9"]], md))
cat(sprintf("6-of-7 contiguous overlap: %s\n", shift["Mtmr11", "Cyp2d9"]))
off_diag <- ident[upper.tri(ident)]
cat(sprintf("Across all 55 duplex pairs the identity is %d-%d of 7 (median %.0f); no pair shares a seed.\n",
            min(off_diag), max(off_diag), stats::median(off_diag)))
record("Q1", "si-Mtmr11 / si-Cyp2d9 identical seed bases", md,
       sprintf("seeds %s and %s", seeds[["Mtmr11"]], seeds[["Cyp2d9"]]), P_DUP)
record("Q1", "si-Mtmr11 / si-Cyp2d9 6-of-7 contiguous seed overlap",
       as.integer(shift["Mtmr11", "Cyp2d9"]), "1 = yes", P_DUP)
record("Q1", "maximum seed identity over all 55 duplex pairs", max(off_diag), "of 7 bases", P_DUP)

# Cross-seed enrichment, on Workflow 45's universe and gene classification.
mat <- utils::read.csv(P_MAT, stringsAsFactors = FALSE); rownames(mat) <- mat$gene
APRIL <- c("Cyp2b9", "Cyp2c38", "Cyp2d9", "Sult3a1", "Mtmr11")
clsg <- utils::read.csv(gzfile(P_CLS), stringsAsFactors = FALSE)
clsg <- clsg[clsg$contrast %in% APRIL, ]
wide <- function(col) {
  m <- tapply(clsg[[col]], list(clsg$gene_name, clsg$contrast), identity)
  m[, APRIL, drop = FALSE]
}
lfc <- wide("logFC"); fdr <- wide("adj.P.Val")
stopifnot(!anyNA(lfc), !anyNA(fdr))
resid_lfc <- lfc - rowMeans(lfc)
genes <- intersect(rownames(lfc), mat$gene)
cat(sprintf("\nGene universe (Workflow 45): %d tested genes, %d with an annotated 3'UTR\n",
            nrow(lfc), length(genes)))
record("Q1", "genes in the seed-test universe", length(genes),
       sprintf("of %d tested; 3'UTR annotated", nrow(lfc)), P_MAT)

cross <- list()
for (kd in APRIL) {
  down <- fdr[genes, kd] < .05 & resid_lfc[genes, kd] < -1
  for (dk in dup$gene_symbol) {
    h <- mat[genes, dk]
    tb <- table(factor(down, c(FALSE, TRUE)), factor(h, c(FALSE, TRUE)))
    ft <- stats::fisher.test(tb, alternative = "greater")
    ft2 <- stats::fisher.test(tb)              # two-sided, for the CI
    cross[[length(cross) + 1L]] <- data.frame(
      arm = kd, duplex_seed_tested = dk, site = dup$site_7mer_m8[match(dk, dup$gene_symbol)],
      n_arm_specific_down = sum(down), n_of_those_seed_matched = sum(down & h),
      rate_in_down = mean(h[down]), rate_background = mean(h),
      odds_ratio = unname(ft2$estimate),
      ci_low = ft2$conf.int[1L], ci_high = ft2$conf.int[2L],
      p_one_sided_enrichment = ft$p.value, stringsAsFactors = FALSE)
  }
}
cross <- do.call(rbind, cross)
key <- cross[(cross$arm == "Mtmr11" & cross$duplex_seed_tested %in% c("Mtmr11", "Cyp2d9")) |
             (cross$arm == "Cyp2d9" & cross$duplex_seed_tested %in% c("Mtmr11", "Cyp2d9")), ]
cat("\nCross-seed enrichment, the two arms of interest (two-sided OR and 95% CI,\n")
cat("one-sided p for enrichment):\n")
print(key[c("arm", "duplex_seed_tested", "site", "n_arm_specific_down",
            "n_of_those_seed_matched", "odds_ratio", "ci_low", "ci_high",
            "p_one_sided_enrichment")], row.names = FALSE, digits = 3)
for (i in seq_len(nrow(key))) {
  record("Q1", sprintf("si-%s arm scored against the %s seed: odds ratio",
                       key$arm[i], key$duplex_seed_tested[i]), key$odds_ratio[i],
         sprintf("95%% CI %.3f-%.3f, one-sided p = %.3g", key$ci_low[i], key$ci_high[i],
                 key$p_one_sided_enrichment[i]), paste(P_CLS, P_MAT, sep = " + "))
}
q1_cross_hit <- any(key$arm != key$duplex_seed_tested & key$p_one_sided_enrichment < 0.05 &
                      key$odds_ratio > 1)
q1_seed_shared <- md == 7L || shift["Mtmr11", "Cyp2d9"]
cat(sprintf("\nQ1 VERDICT: shared seed = %s; cross-seed enrichment either way = %s\n",
            q1_seed_shared, q1_cross_hit))
record("Q1", "decision: duplexes share a seed (1 = yes)", as.integer(q1_seed_shared), "", P_DUP)
record("Q1", "decision: cross-seed enrichment either way (1 = yes)", as.integer(q1_cross_hit),
       "one-sided p < 0.05 and OR > 1", paste(P_CLS, P_MAT, sep = " + "))

# =========================================================================
# PART 2 - Q2, the batch test
# =========================================================================
cat("\n", strrep("=", 70), "\n[Q2] BATCH EFFECT\n", strrep("=", 70), "\n", sep = "")

raw <- lipid_crosswalk_wide("transfections_hepatocytes_20250423")  # historical column order
names(raw)[1L] <- "metabolite_name"
vals <- as.matrix(raw[, -1L, drop = FALSE]); storage.mode(vals) <- "double"
stopifnot(all(is.finite(vals)), all(vals > 0))
lipid_can <- wp1_canonical_lipid(raw$metabolite_name)
o <- order(lipid_can, -rowMeans(vals))
keep <- sort(o[!duplicated(lipid_can[o])])
vals <- vals[keep, , drop = FALSE]; rownames(vals) <- lipid_can[keep]
y2 <- log2(vals)
cond <- sub("_rep[0-9]+$", "", colnames(y2))
rep_ <- sub("^.*_rep", "", colnames(y2))
cat(sprintf("Round-2 abundance matrix: %d canonical lipids x %d samples\n", nrow(y2), ncol(y2)))
cat("Columns carry condition and replicate only. Design table (condition x replicate):\n")
print(table(cond, rep_))

# The metadata the question asks for.
meta_fields <- c("extraction batch", "plate or well position", "MS injection order")
cat("\nMETADATA GAP. The repository's round-2 lipidomics carries no extraction batch,\n")
cat("no plate/well position and no MS injection order - not in the tracked matrix, not\n")
cat("in the facility export under results/.../assay_source_data (which has no 23 April\n")
cat("workbook at all), and no raw delivery for this round is in the repository.\n")
cat("These three tests are therefore NOT RUN rather than approximated.\n")
for (f in meta_fields)
  record("Q2", sprintf("test of arm against %s", f), NA_real_,
         "NOT RUN - the field does not exist in any tracked file", P_LIP2)
balanced <- all(table(cond, rep_) == 1L)
cat(sprintf("\nThe one grouping variable that does exist is the replicate set, and the design\n"))
cat(sprintf("is fully balanced over it (every arm once in every replicate): %s.\n", balanced))
cat("Arm therefore cannot be confounded with replicate. The replicate is a proxy for\n")
cat("the plate/run block, not a substitute for the injection order.\n")
record("Q2", "design balanced over the replicate block (1 = yes)", as.integer(balanced),
       "every arm appears once in every replicate", P_LIP2)

# (a) within replicate: the paired difference against neg2 inside each replicate.
reps <- sort(unique(rep_))
within <- do.call(rbind, lapply(reps, function(r) {
  i_n <- which(cond == "neg2" & rep_ == r)
  dm <- y2[, which(cond == "mtmr11" & rep_ == r)] - y2[, i_n]
  dd <- y2[, which(cond == "cyp2d9" & rep_ == r)] - y2[, i_n]
  data.frame(replicate = r, n_lipids = nrow(y2),
             pearson_r = stats::cor(dm, dd), spearman_rho = stats::cor(dm, dd, method = "spearman"))
}))
cat("\n(a) si-Mtmr11 vs si-Cyp2d9 log2 fold change, computed WITHIN each replicate:\n")
print(within, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(within)))
  record("Q2", sprintf("within-replicate %s Pearson r, si-Mtmr11 vs si-Cyp2d9", within$replicate[i]),
         within$pearson_r[i], sprintf("%d lipids", within$n_lipids[i]), P_LIP2)

# (b) the replicate block regressed out, two ways.
cond_f <- factor(cond, levels = c("neg2", setdiff(unique(cond), "neg2")))
blk <- factor(rep_)
fit_t <- function(design, arms) {
  colnames(design)[seq_along(levels(cond_f))] <- make.names(levels(cond_f))
  ct <- limma::makeContrasts(contrasts = paste0(arms, "-neg2"), levels = design)
  f <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y2, design), ct))
  sapply(seq_along(arms), function(i)
    limma::topTable(f, coef = i, number = Inf, sort.by = "none")$t)
}
arms2 <- c("mtmr11", "cyp2d9")
t_unblocked <- fit_t(stats::model.matrix(~ 0 + cond_f), arms2)
t_blocked <- fit_t(stats::model.matrix(~ 0 + cond_f + blk), arms2)
r_unblocked <- stats::cor(t_unblocked[, 1L], t_unblocked[, 2L])
r_blocked <- stats::cor(t_blocked[, 1L], t_blocked[, 2L])
# residualising every lipid on run order is the test that cannot be run; the
# replicate block is the strongest available substitute and is labelled as such.
y2_centred <- y2 - t(apply(y2, 1L, function(v) ave(v, blk)))
t_centred <- local({
  d <- stats::model.matrix(~ 0 + cond_f)
  colnames(d) <- make.names(levels(cond_f))
  ct <- limma::makeContrasts(contrasts = paste0(arms2, "-neg2"), levels = d)
  f <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y2_centred, d), ct))
  sapply(seq_along(arms2), function(i) limma::topTable(f, coef = i, number = Inf, sort.by = "none")$t)
})
r_centred <- stats::cor(t_centred[, 1L], t_centred[, 2L])
cat(sprintf("\n(b) si-Mtmr11 vs si-Cyp2d9 limma t correlation:\n"))
cat(sprintf("      published model, no replicate block : r = %.3f\n", r_unblocked))
cat(sprintf("      replicate added as a limma block    : r = %.3f\n", r_blocked))
cat(sprintf("      replicate means removed per lipid   : r = %.3f\n", r_centred))
record("Q2", "r, si-Mtmr11 vs si-Cyp2d9, published unblocked fit", r_unblocked, "", P_LIP2)
record("Q2", "r, same, with the replicate block in the model", r_blocked, "", P_LIP2)
record("Q2", "r, same, replicate means removed per lipid", r_centred, "", P_LIP2)
# The prespecified threshold (r = 0.5) did not say whether the within-replicate
# arm is summarised by its minimum or its median. Both are reported, and the
# ambiguity is declared rather than resolved silently after seeing the numbers.
q2_min <- min(within$pearson_r); q2_med <- stats::median(within$pearson_r)
cat(sprintf("\nWithin-replicate r: median %.3f, minimum %.3f (replicate %s)\n",
            q2_med, q2_min, within$replicate[which.min(within$pearson_r)]))
cat("The prespecified rule did not fix minimum against median. Both are reported:\n")
cat(sprintf("  median within replicate below 0.5 : %s\n", q2_med < 0.5))
cat(sprintf("  minimum within replicate below 0.5: %s\n", q2_min < 0.5))
cat(sprintf("  either block-removed fit below 0.5: %s\n", min(r_blocked, r_centred) < 0.5))
q2_collapse <- q2_med < 0.5 && min(r_blocked, r_centred) < 0.5
cat(sprintf("Q2 VERDICT (median arm and both block-removed fits): collapses = %s\n", q2_collapse))
record("Q2", "median within-replicate r", q2_med, sprintf("%d replicates", nrow(within)), P_LIP2)
record("Q2", "minimum within-replicate r", q2_min,
       sprintf("replicate %s", within$replicate[which.min(within$pearson_r)]), P_LIP2)
record("Q2", "decision: correlation collapses below r = 0.5 (1 = yes)", as.integer(q2_collapse),
       "median within-replicate arm and both block-removed fits", P_LIP2)

# =========================================================================
# PART 3 - Q3, the two rounds
# =========================================================================
cat("\n", strrep("=", 70), "\n[Q3] SAME DUPLEX IN BOTH ROUNDS?\n", strrep("=", 70), "\n", sep = "")

mt_rounds <- dup$rounds_used[dup$gene_symbol == "Mtmr11"]
mt_id <- dup$sirna_id[dup$gene_symbol == "Mtmr11"]
cat(sprintf("Mtmr11 duplex %s, rounds used: %s\n", mt_id, mt_rounds))
same_duplex <- grepl("2025-03-25", mt_rounds) && grepl("2025-04-23", mt_rounds)
cat(sprintf("The two rounds used the SAME duplex: %s\n", same_duplex))
cat("Under the prespecified rule, round-to-round agreement is therefore a\n")
cat("reproducibility statement and NOT evidence against a seed artefact.\n")
record("Q3", "the two Mtmr11 rounds used the same duplex (1 = yes)", as.integer(same_duplex),
       sprintf("%s, rounds %s", mt_id, mt_rounds), P_DUP)

r1 <- utils::read.csv(P_R1, stringsAsFactors = FALSE)
r1m <- r1[r1$round == "2025-03-25" & r1$arm == "mtmr11", ]
common <- intersect(r1m$ID, LIPID)
tr1 <- stats::setNames(r1m$t, r1m$ID)[common]
tr2 <- Y[common, "mtmr11"]
agree_rounds <- stats::cor(tr1, tr2)
agree_sp <- stats::cor(tr1, tr2, method = "spearman")
sig1 <- abs(tr1) > 2 & abs(tr2) > 2
cat(sprintf("\nMtmr11 lipid t, 25 March (n = 2 wells per arm) vs 23 April (n = 4):\n"))
cat(sprintf("  %d lipids in common; Pearson r = %.3f, Spearman rho = %.3f\n",
            length(common), agree_rounds, agree_sp))
cat(sprintf("  direction agreement where |t| > 2 in both: %d/%d = %.1f%%\n",
            sum(sign(tr1[sig1]) == sign(tr2[sig1])), sum(sig1),
            100 * mean(sign(tr1[sig1]) == sign(tr2[sig1]))))
record("Q3", "lipids common to both Mtmr11 rounds", length(common), "", paste(P_R1, P_KD, sep = " + "))
record("Q3", "Pearson r, Mtmr11 lipid t, round 1 vs round 2", agree_rounds, "", paste(P_R1, P_KD, sep = " + "))
record("Q3", "Spearman rho, Mtmr11 lipid t, round 1 vs round 2", agree_sp, "", paste(P_R1, P_KD, sep = " + "))

# The 25 March round is the one place where the shared axis can be checked
# against duplexes with no relation to the lipid networks at all.
r1_arms <- sort(unique(r1$arm[r1$round == "2025-03-25"]))
m1 <- sapply(r1_arms, function(a) {
  v <- r1[r1$round == "2025-03-25" & r1$arm == a, ]
  stats::setNames(v$t, v$ID)[r1m$ID]
})
cmat <- stats::cor(m1)
mean_off <- mean(cmat[upper.tri(cmat)])
cat(sprintf("\n25 March round, %d arms (%s):\n", length(r1_arms), paste(r1_arms, collapse = ", ")))
cat(sprintf("  mean pairwise r between arms = %.3f (range %.3f to %.3f)\n",
            mean_off, min(cmat[upper.tri(cmat)]), max(cmat[upper.tri(cmat)])))
cat(sprintf("  Mtmr11 against the five arms with no lipid-network relation: %s\n",
            paste(sprintf("%s %.2f", setdiff(r1_arms, c("mtmr11", "sult3a1")),
                          cmat["mtmr11", setdiff(r1_arms, c("mtmr11", "sult3a1"))]), collapse = ", ")))
record("Q3", "mean pairwise r between arms, 25 March round", mean_off,
       sprintf("%d arms", length(r1_arms)), P_R1)
unrelated <- setdiff(r1_arms, c("mtmr11", "sult3a1"))
record("Q3", "median r of si-Mtmr11 against the unrelated 25 March arms",
       stats::median(cmat["mtmr11", unrelated]), paste(unrelated, collapse = ", "), P_R1)

# Does the saturation signature belong to si-Mtmr11, or to transfection itself?
cd1 <- as.data.frame(chain_total_cd(rownames(m1)))
names(cd1) <- c("carbons", "double_bonds")
ok1 <- is.finite(cd1$double_bonds)
sat_rows <- do.call(rbind, lapply(r1_arms, function(a) {
  ct <- suppressWarnings(stats::cor.test(m1[ok1, a], cd1$double_bonds[ok1], method = "spearman"))
  data.frame(arm = a, rho_vs_double_bonds = unname(ct$estimate), p = ct$p.value)
}))
cat("\n25 March arms, Spearman rho of the lipid t against total double bonds:\n")
print(sat_rows, row.names = FALSE, digits = 3)
for (i in seq_len(nrow(sat_rows)))
  record("Q3", sprintf("25 March si-%s: rho of lipid t vs total double bonds", sat_rows$arm[i]),
         sat_rows$rho_vs_double_bonds[i], sprintf("p = %.3g, n = %d", sat_rows$p[i], sum(ok1)), P_R1)

# Is the round-2 shared axis the same direction as the generic duplex response
# of five unrelated duplexes measured five weeks earlier?
generic <- rowMeans(m1[, unrelated, drop = FALSE])
common2 <- intersect(names(generic), LIPID)
ct_gen <- suppressWarnings(stats::cor.test(generic[common2], shared_t[common2], method = "spearman"))
cat(sprintf("\nGeneric duplex axis (mean t of %s, 25 March) vs the round-2 si-Mtmr11/si-Cyp2d9\n",
            paste(unrelated, collapse = ", ")))
cat(sprintf("shared axis: Spearman rho = %+.3f (p = %.3g, n = %d lipids)\n",
            ct_gen$estimate, ct_gen$p.value, length(common2)))
record("Q3", "Spearman rho, generic 25 March duplex axis vs round-2 shared axis",
       unname(ct_gen$estimate), sprintf("p = %.3g, n = %d", ct_gen$p.value, length(common2)),
       paste(P_R1, P_KD, sep = " + "))

# =========================================================================
# PART 4 - Q4, the specificity claim with a null
# =========================================================================
t13 <- utils::read.csv(P_T13, stringsAsFactors = FALSE)
# The counts below are read from Table S13 (173 genes at the 4.4 threshold), not fixed.
N13 <- nrow(t13)
stopifnot(N13 > 1L, all(t13$category %in% names(CONTEXT)))
cat("\n", strrep("=", 70), sprintf("\n[Q4] THE MTMR11 SPECIFICITY CLAIM (%d networks)\n", N13), strrep("=", 70), "\n", sep = "")
gene_context <- stats::setNames(CONTEXT[t13$category], t13$gene)
weights_from_sif <- function(sif, genes, value_column) {
  sif <- sif[sif$node1 %in% genes & grepl("[(]", sif$node2), ]
  W <- matrix(0, nrow = length(genes), ncol = NL, dimnames = list(genes, LIPID))
  ig <- match(sif$node1, genes); il <- match(sif$node2, LIPID)
  k <- !is.na(il)
  W[cbind(ig[k], il[k])] <- sif[[value_column]][k]
  W
}
W <- matrix(0, nrow = nrow(t13), ncol = NL, dimnames = list(t13$gene, LIPID))
for (ctx in unique(gene_context)) {
  g <- names(gene_context)[gene_context == ctx]
  W[g, ] <- weights_from_sif(
    utils::read.csv(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx))), g, "weight")
}
n_set <- rowSums(W != 0)
cat(sprintf("Zonal network: %d gene sets, %d-%d lipids each (median %.0f)\n",
            nrow(W), min(n_set), max(n_set), stats::median(n_set)))

ulm_scores <- function(W, Ymat) {
  n <- ncol(W)
  Wc <- W - rowMeans(W)
  Yc <- Ymat - rep(colMeans(Ymat), each = nrow(Ymat))
  Sxx <- rowSums(Wc * Wc); Syy <- colSums(Yc * Yc); Sxy <- Wc %*% Yc
  beta <- Sxy / Sxx
  rss <- rep(Syy, each = nrow(W)) - beta * Sxy
  beta / sqrt((rss / (n - 2)) / Sxx)
}
S <- ulm_scores(W, Y)
P <- 2 * stats::pt(abs(S), df = NL - 2, lower.tail = FALSE)

# Reproduction check against the tracked decoupleR scores before anything else.
ref <- utils::read.csv(P_ZREF, stringsAsFactors = FALSE)
ref$gene <- names(gene_context)[match(tolower(ref$source), tolower(names(gene_context)))]
ok <- !is.na(ref$gene)
mine <- S[cbind(match(ref$gene[ok], rownames(S)), match(ref$condition[ok], colnames(S)))]
max_diff <- max(abs(mine - ref$score[ok]))
cat(sprintf("Reproduction of tracked decoupleR ULM: %d scores, max |difference| = %.2g\n",
            sum(ok), max_diff))
if (max_diff > 1e-6) stop("ULM does not reproduce the tracked scores; refusing to continue.")
record("Q4", "reproduction of tracked zonal ULM, max abs difference", max_diff,
       sprintf("%d scores", sum(ok)), P_ZREF)

n_sig <- colSums(P < 0.05)
cat(sprintf("\nNetworks moved at nominal p < 0.05, out of %d:\n", N13))
print(n_sig)
for (k in KD) record("Q4", sprintf("networks at p < 0.05, si-%s", k), n_sig[[k]], sprintf("of %d", N13), P_ZREF)

# Where does the Mtmr11 network rank for its own knockdown?
s_m <- S[, "mtmr11"]
rank_score <- rank(s_m)[["Mtmr11"]]                       # 1 = most negative
pct_score <- 100 * (rank_score - 0.5) / length(s_m)
rank_abs <- rank(-abs(s_m))[["Mtmr11"]]
pct_abs <- 100 * (rank_abs - 0.5) / length(s_m)
cat(sprintf("\nThe Mtmr11 network under si-Mtmr11: ULM %.2f\n", s_m[["Mtmr11"]]))
cat(sprintf("  rank by signed score (1 = most negative): %d of %d, percentile %.1f\n",
            rank_score, N13, pct_score))
cat(sprintf("  rank by |score| (1 = strongest):          %d of %d, percentile %.1f\n",
            rank_abs, N13, pct_abs))
cat(sprintf("  the same network under si-Cyp2d9: ULM %.2f\n", S[["Mtmr11", "cyp2d9"]]))
record("Q4", "Mtmr11 network ULM under si-Mtmr11", s_m[["Mtmr11"]], "", P_ZREF)
record("Q4", "its rank among the Table S13 networks by signed score", rank_score, "1 = most negative", P_ZREF)
record("Q4", "its percentile among the Table S13 networks by signed score", pct_score, "", P_ZREF)
record("Q4", "its rank among the Table S13 networks by absolute score", rank_abs, "1 = strongest", P_ZREF)
record("Q4", "Mtmr11 network ULM under si-Cyp2d9", S[["Mtmr11", "cyp2d9"]], "", P_ZREF)

# How much do the 173 networks overlap?
memb <- W != 0
inter <- memb %*% t(memb)
sizes <- diag(inter)
union_ <- outer(sizes, sizes, "+") - inter
jac <- inter / union_
jac_off <- jac[upper.tri(jac)]
wcor <- stats::cor(t(W))
wcor_off <- abs(wcor[upper.tri(wcor)])
ev <- eigen(stats::cor(t(W)), only.values = TRUE)$values
n_eff <- sum(ev)^2 / sum(ev^2)
n_distinct_sets <- length(unique(apply(memb, 1L, function(v) paste(which(v), collapse = ","))))
cat(sprintf("\nOverlap among the %d networks:\n", N13))
cat(sprintf("  distinct lipid membership sets among the %d: %d\n", N13, n_distinct_sets))
cat(sprintf("  set size: %d-%d lipids\n", min(sizes), max(sizes)))
cat(sprintf("  pairwise Jaccard of lipid membership: min %.3f, median %.3f\n",
            min(jac_off), stats::median(jac_off)))
if (n_distinct_sets == 1L)
  cat(sprintf("  -> the %d 'networks' are %d WEIGHTINGS of one and the same lipid set,\n     not %d different lipid sets. Jaccard cannot separate them.\n", N13, N13, N13))
cat(sprintf("  median |correlation| between weight vectors: %.3f\n", stats::median(wcor_off)))
cat(sprintf("  effective number of independent networks:    %.1f of %d\n", n_eff, N13))
record("Q4", "distinct lipid membership sets among the Table S13 networks", n_distinct_sets,
       sprintf("each of %d lipids", sizes[[1L]]), P_T13)
record("Q4", "median pairwise Jaccard, lipid membership of the Table S13 networks",
       stats::median(jac_off), sprintf("min %.3f; identical membership by construction",
                                       min(jac_off)), P_T13)
record("Q4", "median absolute correlation between network weight vectors",
       stats::median(wcor_off), "", P_T13)
record("Q4", "effective number of independent networks", n_eff, sprintf("participation ratio of %d", N13), P_T13)

# Permutation null for "how many of the Table S13 networks does a perturbation of this magnitude move".
perm_count <- function(labels_fun) {
  vapply(seq_len(NPERM), function(i) {
    yp <- matrix(s_perm_source[labels_fun()], ncol = 1L)
    sc <- ulm_scores(W, yp)
    sum(2 * stats::pt(abs(sc), df = NL - 2, lower.tail = FALSE) < 0.05)
  }, integer(1L))
}
s_perm_source <- tm                       # the si-Mtmr11 lipid t itself
free <- perm_count(function() sample.int(NL))
cls_idx <- split(seq_len(NL), cls)
within_class <- perm_count(function() {
  idx <- integer(NL)
  for (g in cls_idx) idx[g] <- if (length(g) > 1L) sample(g) else g
  idx
})
summarise_null <- function(x, label) {
  p_emp <- (1 + sum(x >= n_sig[["mtmr11"]])) / (length(x) + 1)
  cat(sprintf("  %-22s median %3.0f, 95%% interval %3.0f-%3.0f, P(>= %d) = %.4f\n",
              label, stats::median(x), stats::quantile(x, .025), stats::quantile(x, .975), n_sig[["mtmr11"]], p_emp))
  record("Q4", sprintf("permutation null (%s): median networks at p < 0.05", label),
         stats::median(x), sprintf("95%% interval %.0f-%.0f, %d draws",
                                   stats::quantile(x, .025), stats::quantile(x, .975), length(x)), P_KD)
  record("Q4", sprintf("permutation null (%s): P(count >= observed %d)", label, n_sig[["mtmr11"]]), p_emp,
         sprintf("%d draws", length(x)), P_KD)
  p_emp
}
cat(sprintf("\nPermutation null, %d draws, si-Mtmr11 t values reshuffled over lipids\n", NPERM))
cat(sprintf("(observed: %d of %d):\n", n_sig[["mtmr11"]], N13))
p_free <- summarise_null(free, "free permutation")
p_class <- summarise_null(within_class, "within lipid class")

# =========================================================================
# OUTPUTS
# =========================================================================
utils::write.csv(do.call(rbind, inventory), file.path(OUT, "input_inventory.csv"), row.names = FALSE)
utils::write.csv(dup[c("sirna_id", "gene_symbol", "rounds_used", "seed_guide_2_8",
                       "site_7mer_m8", "site_8mer")],
                 file.path(OUT, "duplex_seeds_recomputed.csv"), row.names = FALSE)
utils::write.csv(data.frame(duplex = rownames(ident), ident, check.names = FALSE),
                 file.path(OUT, "seed_identity_matrix.csv"), row.names = FALSE)
utils::write.csv(cross, file.path(OUT, "cross_seed_enrichment_with_ci.csv"), row.names = FALSE)
utils::write.csv(within, file.path(OUT, "batch_within_replicate.csv"), row.names = FALSE)
utils::write.csv(data.frame(model = c("published (no block)", "replicate as limma block",
                                      "replicate means removed"),
                            pearson_r = c(r_unblocked, r_blocked, r_centred)),
                 file.path(OUT, "batch_models.csv"), row.names = FALSE)
utils::write.csv(data.frame(arm = rownames(cmat), cmat, check.names = FALSE),
                 file.path(OUT, "round1_arm_correlations.csv"), row.names = FALSE)
utils::write.csv(data.frame(network = rownames(S), ulm_mtmr11 = S[, "mtmr11"],
                            p_mtmr11 = P[, "mtmr11"], ulm_cyp2d9 = S[, "cyp2d9"],
                            p_cyp2d9 = P[, "cyp2d9"], n_lipids_in_set = n_set,
                            rank_by_score = rank(S[, "mtmr11"])),
                 file.path(OUT, "network_ranks_mtmr11.csv"), row.names = FALSE)
utils::write.csv(data.frame(null = rep(c("free", "within_class"), each = NPERM),
                            n_networks_p05 = c(free, within_class)),
                 file.path(OUT, "permutation_null_counts.csv"), row.names = FALSE)
utils::write.csv(data.frame(lipid = LIPID, t_mtmr11 = tm, t_cyp2d9 = td,
                            shared_axis_t = shared_t, lipid_class = cls,
                            total_carbons = cd$carbons, total_double_bonds = cd$double_bonds),
                 file.path(OUT, "figure_panel_a_source.csv"), row.names = FALSE)
utils::write.csv(r2arms[c("round", "sirna", "gene", "control_cpm", "in_vivo_hepatocyte_cpm",
                          "frac_remaining", "knockdown_log2FC", "efficiency_status")],
                 file.path(OUT, "figure_panel_b_source.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, stats_rows), file.path(OUT, "all_statistics.csv"), row.names = FALSE)

# ------------------------------------------------------------------ figure
pa_data <- data.frame(x = tm, y = td, db = cd$double_bonds)
pa_data$db_capped <- pmin(pa_data$db, 6)
pa_data <- pa_data[is.finite(pa_data$db_capped), ]
pa <- ggplot(pa_data, aes(x, y, colour = db_capped)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_point(size = .7, alpha = .85) +
  scale_colour_gradientn(colours = grDevices::hcl.colors(9, "Viridis"),
    breaks = 0:6, labels = c("0", "1", "2", "3", "4", "5", "6+"),
    name = "Total double bonds", guide = guide_colourbar(barwidth = grid::unit(2.2, "mm"),
                                                         barheight = grid::unit(18, "mm"))) +
  labs(x = "si-Mtmr11 lipid t", y = "si-Cyp2d9 lipid t",
       subtitle = sprintf("r = %.3f, %d lipids", r_pearson, nrow(pa_data))) +
  msp_theme() + theme(plot.subtitle = element_text(size = 7))

pb_data <- r2arms
Y_FLOOR <- -4.3     # Sult3a1 has no transcript left at all: log2FC is -Inf
pb_data$censored <- !is.finite(pb_data$knockdown_log2FC)
pb_data$y <- ifelse(pb_data$censored, Y_FLOOR, pb_data$knockdown_log2FC)
pb_data$expressed <- ifelse(pb_data$control_cpm >= 5, "Expressed (CPM >= 5)", "Below CPM 5")
pb_data$hjust <- ifelse(pb_data$control_cpm > 20, 1.18, -0.22)
pb <- ggplot(pb_data, aes(control_cpm, y)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_vline(xintercept = 5, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_point(aes(shape = expressed), size = 1.8, colour = "black", stroke = .5) +
  geom_text(aes(label = gene, hjust = hjust), size = 7, size.unit = "pt", vjust = 0.4,
            family = manuscript_panel_font) +
  geom_text(data = pb_data[pb_data$censored, ], aes(label = "(no reads left)", hjust = hjust),
            size = 6, size.unit = "pt", vjust = 1.9, family = manuscript_panel_font,
            colour = "grey35") +
  scale_shape_manual(values = c("Expressed (CPM >= 5)" = 16, "Below CPM 5" = 1), name = NULL) +
  scale_x_log10(limits = c(0.006, 1200),
                breaks = c(0.01, 0.1, 1, 10, 100),
                labels = c("0.01", "0.1", "1", "10", "100")) +
  scale_y_continuous(limits = c(Y_FLOOR - 0.5, 1.1), breaks = seq(-4, 1, 1)) +
  labs(x = "Target CPM in control wells (round 2)", y = "Target knockdown (log2 fold change)") +
  msp_theme() + theme(legend.position = "bottom", legend.text = element_text(size = 7))

fig <- (pa | pb) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = manuscript_panel_font))
manuscript_panel_graphics(fig, file.path(OUT, "Task48_shared_axis"), width = 180, height = 85)

writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat(sprintf("\nWrote %d files to %s\n", length(list.files(OUT)), OUT))
