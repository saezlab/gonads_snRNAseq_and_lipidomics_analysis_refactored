#!/usr/bin/env Rscript
# Revision control, Task 9: formal mediation of gonadal sex on the hepatic
# lipidome through sex-biased lipid-metabolic enzymes.
#
#   exposure  gonadal sex (Ovaries vs Testes)
#   mediator  hepatocyte pseudobulk expression of an a priori lipid-metabolic enzyme
#   outcome   log2 abundance of a lipid species
#
# Run from the repository root:
#   Rscript scripts/workflows/43_mediation_sex_enzyme_lipid.R \
#     [--output=results/revision_controls/task09_mediation] \
#     [--boot=10000] [--seed=20261219]
#
# PRESPECIFIED PLAN (fixed in docs/workflow_plans/43_mediation_sex_enzyme_lipid.md
# before any estimate was printed; nothing below was revised after a result was
# seen).
#
# 1. INVENTORY FIRST. Mediation needs exposure, mediator and outcome in the same
#    animal. The run stops unless the per-mouse linkage is reproduced from tracked
#    files in both cohorts. No proxy pairing, no imputation, no simulated pairing.
#
# 2. PAIR ROSTER, three filters in order:
#      (i)   mediators: the 97-enzyme a priori panel, kept if expressed in
#            hepatocytes and present in the published network's 766 genes;
#      (ii)  outcomes: the network's 706 lipid targets measured in BOTH the FCG
#            and the GDX lipid tables, so both cohorts test the same pairs;
#      (iii) pairs: |published network r| >= 0.65, the threshold the manuscript
#            uses to display an edge.
#    Filter (iii) selects on a correlation computed in the FCG animals, so the
#    FCG estimates are post-selection; GDX is the out-of-sample test. The
#    decision rule below does not let FCG alone license a claim.
#
# 3. MODEL (linear, no exposure x mediator interaction):
#      total     Y = a1 + c  X + z1 Z + e1
#      mediator  M = a2 + a  X + z2 Z + e2
#      outcome   Y = a3 + c' X + b M + z3 Z + e3
#    ACME = a b, ADE = c', total = c = a b + c'. Z is the sex-chromosome
#    complement in FCG (crossed with gonad by the Four Core Genotypes design);
#    GDX is wild type, where gonad and chromosome are confounded, so GDX carries
#    no covariate.
#
# 4. CONTRASTS: FCG (n 43, Testes vs Ovaries); GDX_A (n 12, sham testes vs sham
#    ovaries) the primary replication; GDX_B (n 11, male gonadectomy) and GDX_C
#    (n 11, ovariectomy) as secondaries, reported in full, carrying no decision.
#
# 5. INFERENCE: 10,000 nonparametric bootstrap resamples of mice, stratified by
#    exposure group so group sizes are fixed; 95% percentile CIs; two-sided
#    bootstrap p = 2 min(Pr(ACME* <= 0), Pr(ACME* >= 0)) floored at 1/B;
#    Benjamini-Hochberg across the pairs within each contrast.
#
# 6. SENSITIVITY: Imai, Keele & Yamamoto (2010, Statistical Science 25:51-71),
#    Theorem 2. With rho = cor(e2, e3),
#      ACME(rho) = (a sigma1 / sigma2) { rho~ - rho sqrt((1-rho~^2)/(1-rho^2)) },
#    which is zero exactly at rho = rho~ = cor(e1, e2). So rho*, the error
#    correlation at which the indirect effect crosses zero, IS rho~, the partial
#    correlation of mediator and outcome given the exposure (and Z). The script
#    verifies ACME(0) = a sigma1 rho~ / sigma2 against the fitted a b.
#    The 'mediation' package is not installed in this library; the bootstrap and
#    the rho sensitivity are implemented here rather than installing anything.
#
# 7. DECISION RULE, FIXED NOW, never revised after a result:
#      D1 FCG supported   if >= 50% of pairs have BH q < 0.05 for ACME and
#                            sign(ACME) == sign(total effect);
#      D2 GDX_A replicates if >= 25% of the same pairs have BH q < 0.05 for ACME
#                            with the same sign as FCG;
#      D3 robust          if median |rho*| over the FCG-significant pairs >= 0.5,
#                            fragile if < 0.3, mixed in between.
#    The letter may assert mediation only if D1 and D2 hold and D3 is not fragile.
#
# 8. Every pair is written out whatever it shows. The output table is never
#    filtered by significance.
#
# Outputs, in --output:
#   input_inventory.csv      every file read, its size, sha256 and role
#   sample_linkage.csv       the per-mouse exposure/mediator/outcome linkage used
#   pair_roster.csv          the pairs and the filters that produced them
#   mediation_estimates.csv  one row per pair per contrast (headline table)
#   contrast_summary.csv     per contrast counts, medians and |rho*|
#   decision_rule.csv        D1, D2, D3 against their prespecified thresholds
#   all_statistics.csv       one tidy row per statistic reported
#   Task9_mediation.pdf      three panels, house style
#   sessionInfo.txt

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task09_mediation")
B <- as.integer(opt("boot", "10000"))
SEED <- as.integer(opt("seed", "20261219"))
EDGE_THRESHOLD <- as.numeric(opt("threshold", "0.65"))
FDR <- 0.05
D1_MIN <- 0.50          # prespecified
D2_MIN <- 0.25          # prespecified
D3_ROBUST <- 0.50       # prespecified
D3_FRAGILE <- 0.30      # prespecified
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

set.seed(SEED)
cat(sprintf("Task 9 mediation | seed %d | %d bootstrap resamples | edge threshold %.2f\n\n",
            SEED, B, EDGE_THRESHOLD))

# ------------------------------------------------------------------ inventory
P_SAMPLES <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/samples.csv"
P_RNA <- sprintf("data/RNA/scaled_RNA_%d.csv", 1:3)
P_LIP <- "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"
P_META <- "data/RNA/meta_data_df.csv"
P_GRNA <- sprintf("data/RNA/scaled_RNA_gdxhr_%d.csv", 1:3)
# Workflow 49 table named through the Workflow 50 crosswalk (22 Dec 2026, task 28/30), replacing
# the facility merge data/metabolomics/lipidomics_gdxhr.csv; vehicle mice only, as before
P_GLIP <- "data/metabolomics/gdx_hormone_csb177/gdx_hormone_csb177_lipids.csv"
source("scripts/core/lipid_crosswalk.R")
P_GMETA <- "data/RNA/meta_data_df_gdxhr.csv"
P_PANEL <- "data/RNA/enzyme_panel/enzyme_panel_97_list.csv"
P_SIF <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                   "mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv")

inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size,
    sha256 = digest::digest(path, file = TRUE, algo = "sha256"), stringsAsFactors = FALSE)
  path
}
need(P_SAMPLES, "FCG per-mouse linkage: rna_sample_id, lipid_sample_id, gonad, chromosome")
for (p in P_RNA) need(p, "FCG hepatocyte pseudobulk scaled expression (mediator; split by column)")
need(P_LIP, "FCG lipid intensities, one row per mouse (outcome)")
need(P_META, "FCG RNA sample metadata, cross-check of gonadal type")
for (p in P_GRNA) need(p, "GDX hepatocyte pseudobulk scaled expression (mediator; split by column)")
need(P_GLIP, "GDX lipid intensities, one column per mouse (outcome)")
need(P_GMETA, "GDX RNA sample metadata: group per mouse")
need(P_PANEL, "a priori 97-enzyme lipid-metabolic panel, with the hepatocyte expression flag")
need(P_SIF, "published gene-lipid network coefficient; used only to choose the pairs")

stats_rows <- list()
record <- function(part, quantity, value, detail = NA_character_) {
  if (!length(value)) value <- NA_real_
  if (!length(detail)) detail <- NA_character_
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = as.numeric(value[[1L]]),
    detail = as.character(detail[[1L]]), stringsAsFactors = FALSE)
  invisible(NULL)
}
w <- function(d, name) utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
rd <- function(p) utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)

# ------------------------------------------------------- 1. the roster of pairs
sif <- rd(P_SIF)
names(sif) <- c("gene", "lipid", "r_network")
panel <- rd(P_PANEL)
stopifnot(nrow(panel) == 97L, !anyDuplicated(panel$gene))

enzymes_expressed <- panel$gene[panel$expressed == "True"]
ENZYMES <- sort(intersect(enzymes_expressed, unique(sif$gene)))
cat(sprintf("Filter 1, mediators: %d a priori enzymes -> %d expressed -> %d also in the network\n",
            nrow(panel), length(enzymes_expressed), length(ENZYMES)))

# ------------------------------------------------------ 2. FCG, paired per mouse
samples <- rd(P_SAMPLES)
stopifnot(nrow(samples) == 43L, !anyDuplicated(samples$mouse_id),
          !anyDuplicated(samples$rna_sample_id), !anyDuplicated(samples$lipid_sample_id),
          all(samples$gonad %in% c("Ovaries", "Testes")),
          all(samples$chromosome %in% c("XX", "XY")))

read_rna_split <- function(paths, genes) {
  pieces <- lapply(paths, function(p) {
    d <- rd(p)
    stopifnot(identical(names(d)[1L], "gene"))
    d[d$gene %in% genes, , drop = FALSE]
  })
  stopifnot(length(unique(lapply(pieces, function(x) x$gene))) == 1L)
  Reduce(function(x, y) merge(x, y, by = "gene", sort = FALSE), pieces)
}
rna <- read_rna_split(P_RNA, ENZYMES)
stopifnot(all(samples$rna_sample_id %in% names(rna)), setequal(rna$gene, ENZYMES))
M_fcg <- as.matrix(rna[, samples$rna_sample_id, drop = FALSE])
rownames(M_fcg) <- rna$gene
colnames(M_fcg) <- samples$mouse_id
M_fcg <- M_fcg[ENZYMES, , drop = FALSE]
stopifnot(all(is.finite(M_fcg)))

meta <- rd(P_META)
meta <- meta[meta$cell_type == "Hepatocytes", , drop = FALSE]
k <- match(samples$rna_sample_id, meta$sample)
stopifnot(!anyNA(k), identical(meta$gonadal_type[k], samples$gonad))

lip <- rd(P_LIP)
lip_ids <- gsub("-", "_", gsub("-0", "-", lip[["Unnamed: 0"]], fixed = TRUE))
stopifnot(!anyDuplicated(lip_ids))
li <- match(samples$lipid_sample_id, lip_ids)
stopifnot(!anyNA(li))
fcg_lipid_names <- setdiff(names(lip), "Unnamed: 0")

# --------------------------------------------------- 3. GDX, paired per mouse
suppressWarnings(suppressMessages(source("scripts/config/support_functions.R")))
grna <- read_rna_split(P_GRNA, ENZYMES)
ghep <- grep("_Hepatocytes_", names(grna), fixed = TRUE, value = TRUE)
stopifnot(length(ghep) == 22L, setequal(grna$gene, ENZYMES))
gmouse <- sub("_Hepatocytes_[fm]_[gs]_v$", "", ghep)
ggroup_rna <- sub("^.*_Hepatocytes_", "", ghep)
stopifnot(!anyDuplicated(gmouse))

gsmp <- utils::read.csv("data/metabolomics/gdx_hormone_csb177/gdx_hormone_csb177_samples.csv",
  stringsAsFactors = FALSE, check.names = FALSE)
glip_raw <- lipid_crosswalk_wide("gdx_hormone_csb177", columns = grep("_v$", gsmp$sample_id, value = TRUE))
glip <- as.data.frame(clean_lipid_data(glip_raw))
gcols <- setdiff(names(glip), "Lipid")
stopifnot(length(gcols) == 22L, !anyDuplicated(glip$Lipid))
glip_mouse <- gsub("-", "_", gsub("-0", "-", sub("_[fm]_[gs]_v$", "", gcols), fixed = TRUE))
glip_group <- sub("^[^_]*_", "", gcols)
stopifnot(setequal(glip_mouse, gmouse))

gmeta <- rd(P_GMETA)
gmeta <- gmeta[gmeta$cell_type == "Hepatocytes", , drop = FALSE]
gk <- match(gmouse, gmeta$sample_name)
stopifnot(!anyNA(gk), identical(gsub("-", "_", gmeta$group[gk]), ggroup_rna))
gm <- match(gmouse, glip_mouse)
stopifnot(!anyNA(gm), identical(glip_group[gm], ggroup_rna))
cat(sprintf("GDX linkage: %d vehicle mice, groups %s\n", length(gmouse),
            paste(sprintf("%s %d", names(table(ggroup_rna)), as.integer(table(ggroup_rna))), collapse = ", ")))

M_gdx <- as.matrix(grna[, ghep, drop = FALSE])
rownames(M_gdx) <- grna$gene
colnames(M_gdx) <- gmouse
M_gdx <- M_gdx[ENZYMES, , drop = FALSE]
stopifnot(all(is.finite(M_gdx)))

# ------------------------------------------- 4. lipids measured in both cohorts
net_lipids <- unique(sif$lipid)
LIPIDS <- sort(Reduce(intersect, list(net_lipids, fcg_lipid_names, glip$Lipid)))
cat(sprintf("Filter 2, outcomes: %d network lipids -> %d in the FCG table -> %d also in GDX\n",
            length(net_lipids), sum(net_lipids %in% fcg_lipid_names), length(LIPIDS)))

v_fcg <- as.matrix(lip[li, LIPIDS, drop = FALSE])
stopifnot(all(is.finite(v_fcg)), all(v_fcg > 0))
Y_fcg <- t(log2(v_fcg))
dimnames(Y_fcg) <- list(LIPIDS, samples$mouse_id)

v_gdx <- as.matrix(glip[match(LIPIDS, glip$Lipid), gcols[gm], drop = FALSE])
stopifnot(all(is.finite(v_gdx)), all(v_gdx > 0))
Y_gdx <- log2(v_gdx)
dimnames(Y_gdx) <- list(LIPIDS, gmouse)

# -------------------------------------------------------- 5. filter 3, the pairs
cand <- sif[sif$gene %in% ENZYMES & sif$lipid %in% LIPIDS, , drop = FALSE]
stopifnot(nrow(cand) == length(ENZYMES) * length(LIPIDS), !anyDuplicated(paste(cand$gene, cand$lipid)))
pairs <- cand[abs(cand$r_network) >= EDGE_THRESHOLD, , drop = FALSE]
pairs <- pairs[order(pairs$gene, pairs$lipid), , drop = FALSE]
rownames(pairs) <- NULL
P <- nrow(pairs)
gi <- match(pairs$gene, ENZYMES)
lj <- match(pairs$lipid, LIPIDS)
stopifnot(P > 0L, !anyNA(gi), !anyNA(lj))
cat(sprintf("Filter 3, pairs: %d candidates (%d enzymes x %d lipids) -> %d pairs at |r| >= %.2f (%d enzymes, %d lipids)\n\n",
            nrow(cand), length(ENZYMES), length(LIPIDS), P, EDGE_THRESHOLD,
            length(unique(pairs$gene)), length(unique(pairs$lipid))))
record("roster", "a priori enzymes expressed and in the network", length(ENZYMES),
       sprintf("of %d in the panel", nrow(panel)))
record("roster", "network lipids measured in both cohorts", length(LIPIDS),
       sprintf("of %d network targets", length(net_lipids)))
record("roster", "pairs tested", P,
       sprintf("%d enzymes x %d lipids at |network r| >= %.2f", length(unique(pairs$gene)),
               length(unique(pairs$lipid)), EDGE_THRESHOLD))

w(pairs, "pair_roster.csv")
w(data.frame(
  cohort = c(rep("FCG", nrow(samples)), rep("GDX", length(gmouse))),
  mouse_id = c(samples$mouse_id, gmouse),
  rna_sample_id = c(samples$rna_sample_id, ghep),
  lipid_sample_id = c(samples$lipid_sample_id, gcols[gm]),
  group = c(samples$group, ggroup_rna),
  gonad = c(samples$gonad, ifelse(substr(ggroup_rna, 1L, 1L) == "f", "Ovaries", "Testes")),
  chromosome = c(samples$chromosome, rep(NA_character_, length(gmouse))),
  gonad_status = c(rep("intact", nrow(samples)),
                   ifelse(substr(ggroup_rna, 3L, 3L) == "s", "sham", "gonadectomised")),
  stringsAsFactors = FALSE), "sample_linkage.csv")

# =================================================================== estimation
#' Closed-form mediation for every pair at once, by Frisch-Waugh-Lovell.
#'
#' Residualises the exposure, mediators and outcomes on the covariate block W,
#' then solves the two-variable outcome regression analytically. Returns the
#' a, b, c and c' paths, the ACME, and the quantities the rho sensitivity needs.
#' Pairs whose mediator carries no variance in this sample come back NA.
med_fit <- function(X, M, Y, W, gi, lj, full = FALSE) {
  qrW <- qr(W)
  stopifnot(qrW$rank == ncol(W))
  resid_vec <- function(v) qr.resid(qrW, v)
  resid_mat <- function(A) t(qr.resid(qrW, t(A)))
  Xt <- resid_vec(X); Mt <- resid_mat(M); Yt <- resid_mat(Y)
  sxx <- sum(Xt * Xt)
  if (!is.finite(sxx) || sxx <= .Machine$double.eps) stop("exposure has no variance after adjustment")
  sxm <- as.vector(Mt %*% Xt)        # per mediator
  sxy <- as.vector(Yt %*% Xt)        # per outcome
  smm <- rowSums(Mt * Mt)            # per mediator
  syy <- rowSums(Yt * Yt)            # per outcome
  smy <- rowSums(Mt[gi, , drop = FALSE] * Yt[lj, , drop = FALSE])   # per pair

  a <- sxm / sxx                     # mediator model, exposure path
  cc <- sxy / sxx                    # total effect
  det <- sxx * smm[gi] - sxm[gi]^2
  bad <- !is.finite(det) | det <= .Machine$double.eps * sxx * pmax(smm[gi], 1)
  det[bad] <- NA_real_
  b <- (sxx * smy - sxm[gi] * sxy[lj]) / det
  cprime <- (smm[gi] * sxy[lj] - sxm[gi] * smy) / det
  acme <- a[gi] * b

  out <- list(a = a[gi], b = b, total = cc[lj], ade = cprime, acme = acme, n_bad = sum(bad))
  if (full) {
    # Residual sums of squares of the mediator model and of the total model.
    rss_m <- smm[gi] - sxm[gi]^2 / sxx            # e2
    rss_y_total <- syy[lj] - sxy[lj]^2 / sxx      # e1
    # rho* : the error correlation at which the indirect effect crosses zero,
    # which for the linear-linear model is cor(e1, e2) (Imai et al. 2010, Thm 2).
    rho_star <- (smy - sxm[gi] * sxy[lj] / sxx) / sqrt(rss_m * rss_y_total)
    df <- length(X) - ncol(W) - 1L                # models carry W plus the exposure
    sigma2 <- sqrt(rss_m / df)                    # mediator model residual SD
    sigma1 <- sqrt(rss_y_total / df)              # total model residual SD
    acme_from_rho <- out$a * sigma1 * rho_star / sigma2   # must equal a * b
    rss_y_full <- syy[lj] - cprime * sxy[lj] - b * smy
    tss_m <- rowSums((M - rowMeans(M))^2)[gi]
    tss_y <- rowSums((Y - rowMeans(Y))^2)[lj]
    out <- c(out, list(rho_star = rho_star, sigma1 = sigma1, sigma2 = sigma2,
                       acme_from_rho = acme_from_rho,
                       r2_m = 1 - rss_m / tss_m, r2_y = 1 - rss_y_full / tss_y))
  }
  out
}

#' Imai sensitivity curve: the ACME as a function of rho = cor(e2, e3).
acme_at_rho <- function(a, sigma1, sigma2, rho_star, rho) {
  (a * sigma1 / sigma2) * (rho_star - rho * sqrt((1 - rho_star^2) / (1 - rho^2)))
}

#' Stratified nonparametric bootstrap over mice: group sizes stay fixed, so the
#' exposure always varies and the small GDX arms cannot collapse.
run_contrast <- function(label, X, M, Y, W, B, seed) {
  n <- length(X)
  cat(sprintf("--- %s: n = %d (X=1 %d, X=0 %d), %d pairs, %d resamples\n",
              label, n, sum(X == 1), sum(X == 0), P, B))
  fit <- med_fit(X, M, Y, W, gi, lj, full = TRUE)

  # Internal checks: the mediation identity and the Imai closed form.
  idn <- max(abs(fit$acme + fit$ade - fit$total), na.rm = TRUE)
  idr <- max(abs(fit$acme - fit$acme_from_rho), na.rm = TRUE)
  if (!is.finite(idn) || idn > 1e-10) stop(label, ": ACME + ADE != total effect, max |gap| = ", idn)
  if (!is.finite(idr) || idr > 1e-8) stop(label, ": Imai closed form disagrees with a*b, max |gap| = ", idr)
  record(label, "max |ACME + ADE - total effect|", idn, "exact identity check")
  record(label, "max |a*b - a*sigma1*rho*/sigma2|", idr, "Imai Theorem 2 closed-form check")

  strata <- split(seq_len(n), X)
  set.seed(seed)
  acme_b <- matrix(NA_real_, P, B); ade_b <- matrix(NA_real_, P, B); tot_b <- matrix(NA_real_, P, B)
  bad_fits <- 0L
  for (bb in seq_len(B)) {
    idx <- unlist(lapply(strata, function(s) if (length(s) == 1L) s else sample(s, length(s), replace = TRUE)),
                  use.names = FALSE)
    f <- try(med_fit(X[idx], M[, idx, drop = FALSE], Y[, idx, drop = FALSE],
                     W[idx, , drop = FALSE], gi, lj), silent = TRUE)
    if (inherits(f, "try-error")) { bad_fits <- bad_fits + 1L; next }
    acme_b[, bb] <- f$acme; ade_b[, bb] <- f$ade; tot_b[, bb] <- f$total
  }
  n_valid <- rowSums(is.finite(acme_b))
  qlo <- function(Mb) apply(Mb, 1L, stats::quantile, probs = .025, na.rm = TRUE, names = FALSE)
  qhi <- function(Mb) apply(Mb, 1L, stats::quantile, probs = .975, na.rm = TRUE, names = FALSE)
  p_le <- rowSums(acme_b <= 0, na.rm = TRUE) / pmax(n_valid, 1L)
  p_ge <- rowSums(acme_b >= 0, na.rm = TRUE) / pmax(n_valid, 1L)
  p_boot <- pmax(2 * pmin(p_le, p_ge), 1 / pmax(n_valid, 1L))
  p_boot[n_valid == 0L] <- NA_real_

  res <- data.frame(
    contrast = label, gene = pairs$gene, lipid = pairs$lipid,
    r_network = pairs$r_network, n_mice = n,
    a_path = fit$a, b_path = fit$b, total_effect = fit$total,
    acme = fit$acme, ade = fit$ade,
    prop_mediated = fit$acme / fit$total,
    acme_lo = qlo(acme_b), acme_hi = qhi(acme_b),
    ade_lo = qlo(ade_b), ade_hi = qhi(ade_b),
    total_lo = qlo(tot_b), total_hi = qhi(tot_b),
    acme_p_boot = p_boot,
    acme_q_BH = stats::p.adjust(p_boot, "BH"),
    rho_star = fit$rho_star,
    r2_star_product = fit$rho_star^2,
    r2_tilde_product = fit$rho_star^2 * (1 - fit$r2_m) * (1 - fit$r2_y),
    r2_mediator_model = fit$r2_m, r2_outcome_model = fit$r2_y,
    sigma_total_model = fit$sigma1, sigma_mediator_model = fit$sigma2,
    n_valid_resamples = n_valid, n_degenerate_resamples = B - n_valid,
    stringsAsFactors = FALSE)
  rm(acme_b, ade_b, tot_b); invisible(gc(FALSE))
  cat(sprintf("    degenerate resamples: %d of %d pair-resamples; whole-sample failures: %d\n",
              sum(res$n_degenerate_resamples), P * B, bad_fits))
  record(label, "degenerate pair-resamples", sum(res$n_degenerate_resamples),
         sprintf("of %d pair x resample cells", P * B))
  res
}

# ----------------------------------------------------------------- contrasts
X_fcg <- as.integer(samples$gonad == "Testes")
Z_fcg <- as.integer(samples$chromosome == "XY")
W_fcg <- cbind(1, Z_fcg)
stopifnot(sum(X_fcg) == 22L, sum(X_fcg == 0L) == 21L)

gsex <- substr(ggroup_rna, 1L, 1L)      # f / m
gstat <- substr(ggroup_rna, 3L, 3L)     # s = sham, g = gonadectomised

make_gdx <- function(keep, x) list(X = x, M = M_gdx[, keep, drop = FALSE],
                                   Y = Y_gdx[, keep, drop = FALSE], W = cbind(rep(1, sum(keep))))
kA <- gstat == "s"                       # sham only: ovaries vs testes
A <- make_gdx(kA, as.integer(gsex[kA] == "m"))
kB <- gsex == "m"                        # male: testes present vs castrated
Bm <- make_gdx(kB, as.integer(gstat[kB] == "s"))
kC <- gsex == "f"                        # female: ovariectomised vs ovaries present
Cf <- make_gdx(kC, as.integer(gstat[kC] == "g"))
stopifnot(sum(kA) == 12L, sum(kB) == 11L, sum(kC) == 11L)

fits <- list(
  FCG   = run_contrast("FCG", X_fcg, M_fcg, Y_fcg, W_fcg, B, SEED),
  GDX_A = run_contrast("GDX_A", A$X, A$M, A$Y, A$W, B, SEED + 1L),
  GDX_B = run_contrast("GDX_B", Bm$X, Bm$M, Bm$Y, Bm$W, B, SEED + 2L),
  GDX_C = run_contrast("GDX_C", Cf$X, Cf$M, Cf$Y, Cf$W, B, SEED + 3L))

est <- do.call(rbind, fits)
est$contrast_description <- c(
  FCG = "FCG, Testes vs Ovaries, adjusted for sex-chromosome complement",
  GDX_A = "GDX sham only, testes (m-s-v) vs ovaries (f-s-v)",
  GDX_B = "GDX males, testes present (m-s-v) vs castrated (m-g-v)",
  GDX_C = "GDX females, ovariectomised (f-g-v) vs ovaries present (f-s-v)")[est$contrast]
rownames(est) <- NULL
w(est, "mediation_estimates.csv")

# -------------------------------------------------------------- the summaries
fcg <- fits$FCG
fcg_sig <- is.finite(fcg$acme_q_BH) & fcg$acme_q_BH < FDR & sign(fcg$acme) == sign(fcg$total_effect)

summary_rows <- do.call(rbind, lapply(names(fits), function(nm) {
  d <- fits[[nm]]
  sig <- is.finite(d$acme_q_BH) & d$acme_q_BH < FDR
  data.frame(
    contrast = nm, n_mice = d$n_mice[1L], n_pairs = nrow(d),
    acme_q_lt_05 = sum(sig),
    acme_q_lt_05_sign_matches_total = sum(sig & sign(d$acme) == sign(d$total_effect)),
    acme_p_lt_05 = sum(is.finite(d$acme_p_boot) & d$acme_p_boot < .05),
    ci_excludes_zero = sum(is.finite(d$acme_lo) & (d$acme_lo > 0 | d$acme_hi < 0)),
    median_total_effect = stats::median(d$total_effect, na.rm = TRUE),
    median_abs_acme = stats::median(abs(d$acme), na.rm = TRUE),
    median_abs_ade = stats::median(abs(d$ade), na.rm = TRUE),
    median_prop_mediated = stats::median(d$prop_mediated, na.rm = TRUE),
    median_abs_rho_star = stats::median(abs(d$rho_star), na.rm = TRUE),
    median_abs_rho_star_sig = if (any(sig)) stats::median(abs(d$rho_star[sig]), na.rm = TRUE) else NA_real_,
    median_r2_star_product = stats::median(d$r2_star_product, na.rm = TRUE),
    median_r2_tilde_product = stats::median(d$r2_tilde_product, na.rm = TRUE),
    sign_agreement_with_FCG = if (nm == "FCG") NA_real_ else
      mean(sign(d$acme) == sign(fcg$acme), na.rm = TRUE),
    stringsAsFactors = FALSE)
}))
w(summary_rows, "contrast_summary.csv")
cat("\n")
print(summary_rows[, c("contrast", "n_mice", "acme_q_lt_05", "ci_excludes_zero",
                       "median_prop_mediated", "median_abs_rho_star", "sign_agreement_with_FCG")],
      row.names = FALSE, digits = 3)

for (i in seq_len(nrow(summary_rows))) {
  s <- summary_rows[i, ]
  record(s$contrast, "pairs with BH q < 0.05 for ACME", s$acme_q_lt_05, sprintf("of %d", s$n_pairs))
  record(s$contrast, "pairs whose 95% bootstrap CI for ACME excludes zero", s$ci_excludes_zero, sprintf("of %d", s$n_pairs))
  record(s$contrast, "median proportion mediated", s$median_prop_mediated, NA_character_)
  record(s$contrast, "median |ACME|", s$median_abs_acme, "log2 lipid units per exposure level")
  record(s$contrast, "median |ADE|", s$median_abs_ade, "log2 lipid units per exposure level")
  record(s$contrast, "median |rho*|, all pairs", s$median_abs_rho_star, "error correlation at which the ACME crosses zero")
  record(s$contrast, "median |rho*|, BH-significant pairs", s$median_abs_rho_star_sig, NA_character_)
  record(s$contrast, "median R2* product (residual variance)", s$median_r2_star_product, "rho*^2")
  record(s$contrast, "median R2~ product (total variance)", s$median_r2_tilde_product, "rho*^2 (1-R2_M)(1-R2_Y)")
  if (!is.na(s$sign_agreement_with_FCG))
    record(s$contrast, "share of pairs whose ACME sign matches FCG", s$sign_agreement_with_FCG, sprintf("of %d", s$n_pairs))
}

# ----------------------------------------------------- the prespecified rules
gdxa <- fits$GDX_A
d1 <- mean(fcg_sig)
d2_sig <- is.finite(gdxa$acme_q_BH) & gdxa$acme_q_BH < FDR & sign(gdxa$acme) == sign(fcg$acme)
d2 <- mean(d2_sig)
d2_nominal <- mean(is.finite(gdxa$acme_p_boot) & gdxa$acme_p_boot < .05 & sign(gdxa$acme) == sign(fcg$acme))
concordant <- sum(sign(gdxa$acme) == sign(fcg$acme), na.rm = TRUE)
comparable <- sum(is.finite(gdxa$acme) & is.finite(fcg$acme))
binom <- stats::binom.test(concordant, comparable, .5)
d3 <- if (any(fcg_sig)) stats::median(abs(fcg$rho_star[fcg_sig]), na.rm = TRUE) else NA_real_
d3_call <- if (is.na(d3)) "undefined" else if (d3 >= D3_ROBUST) "robust" else if (d3 < D3_FRAGILE) "fragile" else "mixed"

decision <- data.frame(
  rule = c("D1 FCG", "D2 GDX_A", "D2 GDX_A (nominal p, reported only)",
           "D2 sign concordance, binomial p", "D3 robustness"),
  quantity = c("share of pairs with BH q < 0.05 and ACME sign == total-effect sign",
               "share of pairs with BH q < 0.05 in GDX_A and ACME sign == FCG sign",
               "share of pairs with bootstrap p < 0.05 in GDX_A and ACME sign == FCG sign",
               sprintf("%d of %d pairs share the ACME sign with FCG", concordant, comparable),
               "median |rho*| over the pairs BH-significant in FCG"),
  value = c(d1, d2, d2_nominal, binom$p.value, d3),
  prespecified_threshold = c(sprintf(">= %.2f", D1_MIN), sprintf(">= %.2f", D2_MIN), "none",
                             "two-sided exact binomial against 0.5",
                             sprintf("robust >= %.2f, fragile < %.2f", D3_ROBUST, D3_FRAGILE)),
  verdict = c(if (d1 >= D1_MIN) "supported" else "not supported",
              if (d2 >= D2_MIN) "replicated" else "not replicated",
              "reported only", "reported only", d3_call),
  stringsAsFactors = FALSE)
w(decision, "decision_rule.csv")
cat("\nPrespecified decision rule:\n"); print(decision[, c("rule", "value", "prespecified_threshold", "verdict")],
                                             row.names = FALSE, digits = 3)
claim_gate <- (d1 >= D1_MIN) && (d2 >= D2_MIN) && !identical(d3_call, "fragile")
cat(sprintf("\nClaim gate (D1 and D2 and D3 not fragile): %s\n", if (claim_gate) "OPEN" else "CLOSED"))
record("decision", "D1, FCG share BH-significant with matching sign", d1, sprintf("threshold >= %.2f", D1_MIN))
record("decision", "D2, GDX_A share BH-significant with FCG sign", d2, sprintf("threshold >= %.2f", D2_MIN))
record("decision", "D2, GDX_A share nominally significant with FCG sign", d2_nominal, "reported only")
record("decision", "D2, sign concordance FCG vs GDX_A", concordant / comparable,
       sprintf("%d of %d, exact binomial p = %.3g", concordant, comparable, binom$p.value))
record("decision", "D3, median |rho*| over FCG-significant pairs", d3, d3_call)
record("decision", "claim gate open", as.numeric(claim_gate), "D1 and D2 and D3 not fragile")

# ------------------------------------------- a worked sensitivity curve, FCG
# The single pair with the largest |ACME| in FCG, as a concrete illustration.
top <- which.max(abs(fcg$acme))
rho_grid <- seq(-0.9, 0.9, by = 0.05)
curve <- data.frame(rho = rho_grid,
  acme = acme_at_rho(fcg$a_path[top], fcg$sigma_total_model[top], fcg$sigma_mediator_model[top],
                     fcg$rho_star[top], rho_grid))
at_03 <- curve$acme[which.min(abs(curve$rho - 0.3))]
record("sensitivity example", sprintf("%s -> %s, ACME at rho = 0", fcg$gene[top], fcg$lipid[top]),
       fcg$acme[top], sprintf("rho* = %.3f; ACME at rho = 0.3 is %.4f", fcg$rho_star[top], at_03))
w(curve, "sensitivity_curve_example.csv")

# --------------------------------------------------------------------- panels
suppressWarnings(suppressMessages(library(ggplot2)))
msp <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"),
        axis.line = element_line(linewidth = .25),
        axis.ticks = element_line(linewidth = .25),
        axis.ticks.length = grid::unit(.8, "mm"),
        legend.key.size = grid::unit(3, "mm"),
        plot.margin = margin(2, 2, 2, 2, "mm"),
        plot.title = element_text(size = 7, face = "plain"))

pA <- ggplot(fcg, aes(total_effect, acme)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_point(size = .35, alpha = .45, colour = "#333333") +
  labs(x = "Total effect of gonadal sex (log2 lipid)", y = "Indirect effect, ACME (log2 lipid)",
       title = sprintf("FCG, %d enzyme-lipid pairs", P)) + msp

pB <- ggplot(fcg, aes(abs(rho_star))) +
  geom_histogram(bins = 40, fill = "#999999", colour = NA) +
  geom_vline(xintercept = c(D3_FRAGILE, D3_ROBUST), linetype = "dashed", linewidth = .25, colour = "grey30") +
  labs(x = "|rho| at which the indirect effect crosses zero", y = "Pairs",
       title = sprintf("FCG sensitivity, median |rho*| = %.2f", stats::median(abs(fcg$rho_star)))) + msp

cmp <- data.frame(fcg_acme = fcg$acme, gdx_acme = gdxa$acme)
pC <- ggplot(cmp, aes(fcg_acme, gdx_acme)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_point(size = .35, alpha = .45, colour = "#333333") +
  labs(x = "ACME in FCG (log2 lipid)", y = "ACME in GDX sham (log2 lipid)",
       title = sprintf("Replication, sign agreement %.0f%%", 100 * concordant / comparable)) + msp

grDevices::cairo_pdf(file.path(OUT, "Task9_mediation.pdf"), width = 7.1, height = 2.4,
                     onefile = TRUE, family = "Arial")
print(patchwork::wrap_plots(pA, pB, pC, nrow = 1))
grDevices::dev.off()

# ----------------------------------------------------------------- bookkeeping
w(do.call(rbind, inventory), "input_inventory.csv")
all_stats <- do.call(rbind, stats_rows)
all_stats$seed <- SEED
all_stats$bootstrap_resamples <- B
w(all_stats, "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat(sprintf("\nWrote %d files to %s\n", length(list.files(OUT)), OUT))
