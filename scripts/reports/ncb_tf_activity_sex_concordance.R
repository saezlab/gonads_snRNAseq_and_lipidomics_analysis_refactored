# Does our inferred transcription-factor activity reproduce when the same inference is run on
# an independent cohort's own sex contrast - overall, and zone by zone?
#
# Why this is the test that matters. The TF layers of Figure 3 and Figure 5 are inferred from
# expression by decoupleR ULM over a literature prior, so a reader may object that they report
# the prior rather than the data. Two different objections follow, and they need two different
# answers:
#   (i)  "the prior is doing the work"  -> answered by the eRegulon tests below and, more
#        strongly, by the chromatin arm in scripts/reports/ncb_atac_tf_activity_validation.R;
#   (ii) "the inference is unstable"    -> answered here: run the same inference, unchanged, on
#        a different cohort measured on a different platform in a different laboratory, and ask
#        whether it says the same thing about the same factors, with the same sign.
#
# External cohort: Sarker et al., "A sex-resolved single-cell multi-omic atlas of mouse liver
# ageing", Nat Cell Biol (2026), doi:10.1038/s41556-026-02138-w, CC BY 4.0, GEO GSE328206;
# the eight 3-month multiome libraries only (four per sex), as in
# scripts/reports/ncb_young_multiome_crossval.R, whose hepatocyte calls, zone assignment and
# male-versus-female gene contrasts this script re-uses unchanged.
#
# SIGN CONVENTIONS, stated once and checked in the output:
#   ours   - our gene-level contrasts are oriented TESTES minus OVARIES, so a positive TF
#            activity means the factor is more active in gonadal males. The stored column
#            Ova_vs_testes_tval_Hepatocytes runs the other way; the check in
#            sign_convention_check.csv confirms it is the negative of the contrast used here.
#            The Factor 1 activities of Figure 3 are oriented to the testes-associated pole.
#   theirs - their contrast is MALE minus FEMALE, so positive again means more active in males.
#   zonation interaction - ours (testes_effect_zonation) is the gonad effect in PERIPORTAL
#            minus the gonad effect in PERICENTRAL; theirs is built the same way round.
#
# THE LIMIT THAT MATTERS: their mice are gonadally intact, so their male-versus-female contrast
# mixes gonadal and chromosomal sex. In wild-type mice the two coincide, which is exactly why
# the comparison with our gonadal contrast is meaningful; but agreement here corroborates the
# TF-activity inference, never the gonadal attribution, which only the FCG design separates.
#
# Also done here: the Figure 3 eRegulon test of scripts/reports/ncb_tf_layer_external_validation.R
# extended to the four sex-and-zone networks of Figure 5, with the same logic and the same
# honest background of the 367 TFs we score.
#
# Usage: Rscript scripts/reports/ncb_tf_activity_sex_concordance.R [output_dir] [h5_dir]

suppressPackageStartupMessages({
  library(decoupleR); library(reshape2); library(limma); library(edgeR); library(Matrix)
})
set.seed(1)

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else
  "results/current/05_sex_polarised_zonation_gene_lipid_interactions/external_validation/ncb_liver_multiome"
h5_dir <- if (length(args) >= 2) args[[2]] else "../misc/data/ncb_liver_multiome"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

STRONG_CUTOFF <- 2   # scripts/moon/config/factor1_lipid_to_tf_relaxed.json: strong_tf_cutoff
MINSIZE <- 20        # as in scripts/core/engines/05_zonation_analysis_legacy.R
SEED <- 1L
N_PERM <- 10000L

NCB_RNA <- paste0("results/current/04_pericentral_and_periportal_hepatocyte_bias/",
                  "external_validation/ncb_young_multiome")
NET_DIR <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"

# --- the regulon prior, built exactly as the zonation engine builds it ------------------------
load("support/TF_regulons.RData")
ghg <- read.csv("support/Gonadal_Hormone_Genes.csv", stringsAsFactors = FALSE)
ghg$source <- gsub("_spec", "", ghg$source)
ghg$source <- gsub("ESR1", "Esr1", ghg$source)
ghg$source <- gsub("AR", "Ar", ghg$source)
REG <- TF_regulons[complete.cases(TF_regulons), ]
REG <- REG[!REG$source %in% c("Ar", "Esr1"), ]
REG <- rbind(REG, ghg)

ulm <- function(mat) {
  r <- decoupleR::run_ulm(mat = as.matrix(mat), network = REG, minsize = MINSIZE)
  m <- reshape2::dcast(r, source ~ condition, value.var = "score")
  rownames(m) <- m$source
  as.matrix(m[, -1, drop = FALSE])
}

# --- our side ---------------------------------------------------------------------------------
tv <- read.csv("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/tval_full_df.csv",
               check.names = FALSE, stringsAsFactors = FALSE)
rownames(tv) <- tv$ID
ours_hep <- ulm(tv[, "Testes vs Ovaries_tval_Hepatocytes", drop = FALSE])[, 1]

tz <- read.csv("results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv",
               stringsAsFactors = FALSE)
rownames(tz) <- tz$gene
ours_zon <- ulm(tz[, c("testes_vs_ova", "centraltestes_vs_centralova",
                       "portaltestes_vs_portalova", "testes_effect_zonation")])

e <- new.env()
load("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/TFs/TF_scores_df_all.RData",
     envir = e)
stored <- e$TF_scores_df_all
rownames(stored) <- stored$source
sc <- intersect(names(ours_hep), rownames(stored))
sign_check <- data.frame(
  check = c("recomputed testes-vs-ovaries vs stored Ova_vs_testes_tval_Hepatocytes",
            "Factor 1 activity vs recomputed testes-vs-ovaries"),
  n = NA_integer_, pearson_r = NA_real_, expectation = c("strongly negative", "strongly positive"),
  stringsAsFactors = FALSE)
sign_check$n[1] <- length(sc)
sign_check$pearson_r[1] <- cor(ours_hep[sc], stored[sc, "Ova_vs_testes_tval_Hepatocytes"])

f1 <- readRDS("miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds")$tf_activity
names(f1) <- sub("^Gene__", "", names(f1))
fc <- intersect(names(f1), names(ours_hep))
sign_check$n[2] <- length(fc)
sign_check$pearson_r[2] <- cor(f1[fc], ours_hep[fc])
write.csv(sign_check, file.path(out_dir, "sign_convention_check.csv"), row.names = FALSE)
stopifnot(sign_check$pearson_r[1] < -0.9, sign_check$pearson_r[2] > 0.5)

# --- their side: TF activity from their own male-versus-female contrasts ----------------------
th <- lapply(c(overall = "overall", pericentral = "pc", periportal = "pp"), function(k)
  read.csv(file.path(NCB_RNA, sprintf("ncb_young_sex_contrast_%s.csv", k)), stringsAsFactors = FALSE))
g_common <- Reduce(intersect, lapply(th, `[[`, "gene"))
M <- sapply(th, function(d) d$t[match(g_common, d$gene)])
rownames(M) <- g_common

# The sex-by-zone interaction is not in the tracked contrasts, so it is fitted here on their
# pseudobulk with the same structure our own zonation model uses: both zones in one fit, mouse
# as a blocking factor through duplicateCorrelation, interaction coefficient taken directly.
cache <- file.path(out_dir, "ncb_rna_pseudobulk_counts.rds")
if (file.exists(cache)) {
  cp <- readRDS(cache)
} else {
  suppressPackageStartupMessages(library(Seurat))
  za_path <- file.path(out_dir, "hepatocyte_zone_assignment.csv.gz")
  if (!file.exists(za_path))
    stop("run scripts/reports/ncb_multiome_atac_sex_contrast.R first: it writes ", za_path)
  za <- read.csv(za_path, stringsAsFactors = FALSE)
  za <- za[!is.na(za$zone), ]
  labs <- sort(unique(za$sample))
  files <- list.files(h5_dir, pattern = "_filtered_feature_bc_matrix.h5$", full.names = TRUE)
  prof <- list()
  for (lab in labs) {
    f <- grep(paste0("_", lab, "_"), files, value = TRUE)
    stopifnot(length(f) == 1)
    m <- Read10X_h5(f)[["Gene Expression"]]
    colnames(m) <- paste0(lab, "_", colnames(m))
    sub <- za[za$sample == lab, ]
    m <- m[, sub$barcode, drop = FALSE]
    z <- factor(sub$zone, levels = c("Pericentral", "Periportal"))
    C <- sparseMatrix(i = seq_along(z), j = as.integer(z), x = 1, dims = c(length(z), nlevels(z)))
    a <- as.matrix(m %*% C)
    colnames(a) <- paste(lab, levels(z), sep = "__")
    prof[[lab]] <- a
    rm(m, C, a); invisible(gc())
  }
  genes <- Reduce(intersect, lapply(prof, rownames))
  cp <- do.call(cbind, lapply(prof, function(a) a[genes, , drop = FALSE]))
  saveRDS(cp, cache)
}
cp_meta <- data.frame(profile = colnames(cp), sample = sub("__.*", "", colnames(cp)),
                      zone = sub(".*__", "", colnames(cp)), stringsAsFactors = FALSE)
cp_meta$sex <- factor(ifelse(grepl("^YM", cp_meta$sample), "male", "female"),
                      levels = c("female", "male"))
cp_meta$zone <- factor(cp_meta$zone, levels = c("Pericentral", "Periportal"))
y <- DGEList(cp)
y <- calcNormFactors(y[filterByExpr(y, model.matrix(~ zone * sex, data = cp_meta)), ,
                       keep.lib.sizes = FALSE])
d_int <- model.matrix(~ zone * sex, data = cp_meta)
v <- voom(y, d_int, adaptive.span = FALSE)
dc <- duplicateCorrelation(v, d_int, block = cp_meta$sample)
v <- voom(y, d_int, block = cp_meta$sample, correlation = dc$consensus, adaptive.span = FALSE)
dc <- duplicateCorrelation(v, d_int, block = cp_meta$sample)
fit_int <- eBayes(lmFit(v, d_int, block = cp_meta$sample, correlation = dc$consensus))
# zonePeriportal:sexmale is (male - female in periportal) - (male - female in pericentral),
# the same way round as our testes_effect_zonation.
tt_int <- topTable(fit_int, coef = "zonePeriportal:sexmale", number = Inf, sort.by = "none")
int_t <- setNames(tt_int$t, rownames(tt_int))

gi <- intersect(rownames(M), names(int_t))
Mall <- cbind(M[gi, , drop = FALSE], interaction = int_t[gi])
theirs <- ulm(Mall)

# --- 1. directional concordance ---------------------------------------------------------------
cc <- intersect(names(ours_hep), rownames(theirs))
concord <- function(o, t, label, subset_tfs = NULL, strong_on = o) {
  idx <- if (is.null(subset_tfs)) cc else intersect(cc, subset_tfs)
  if (length(idx) < 5) return(NULL)
  s <- suppressWarnings(cor.test(o[idx], t[idx], method = "spearman", exact = FALSE))
  strong <- idx[abs(strong_on[idx]) > STRONG_CUTOFF]
  ag <- sum(sign(o[strong]) == sign(t[strong]))
  bt <- if (length(strong) >= 3) binom.test(ag, length(strong), 0.5) else NULL
  data.frame(comparison = label, n_tf = length(idx), spearman_rho = unname(s$estimate),
    spearman_p = s$p.value, n_strong = length(strong), n_strong_agree = ag,
    pct_strong_agree = if (length(strong)) 100 * ag / length(strong) else NA_real_,
    strong_binomial_p = if (is.null(bt)) NA_real_ else bt$p.value, stringsAsFactors = FALSE)
}
nm <- function(v) setNames(v[cc], cc)
oh <- nm(ours_hep); of1 <- nm(f1[cc])
oz <- lapply(colnames(ours_zon), function(k) nm(ours_zon[cc, k])); names(oz) <- colnames(ours_zon)
tv_ <- lapply(colnames(theirs), function(k) nm(theirs[cc, k])); names(tv_) <- colnames(theirs)

net_files <- c(ova_central = "cormat_ova_central", Ovaries_portal = "cormat_Ovaries_portal",
               testes_central = "cormat_testes_central", testes_portal = "cormat_testes_portal")
net_tfs <- lapply(net_files, function(f) {
  a <- read.csv(file.path(NET_DIR, paste0(f, "_ATT.csv")), check.names = FALSE,
                stringsAsFactors = FALSE)
  a$gene[a$type == "TF"]
})
f1_strong <- names(f1)[abs(f1) > STRONG_CUTOFF]
f3_att <- read.csv(paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/",
                          "networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
f3_nodes <- f3_att[[1]][f3_att$type == "TF"]   # the 21 TF nodes drawn in Figure 3B and S14A

rows <- list(
  concord(oh, tv_$overall, "Figure 3 layer: hepatocyte gonadal TF activity (ours) vs their male-vs-female (both zones)"),
  concord(oh, tv_$overall,
    sprintf("Figure 3 network TF nodes only (%d drawn in Figure 3B and S14A)", length(f3_nodes)),
    f3_nodes),
  concord(of1, tv_$overall, "Figure 3 layer: Factor 1 TF activity vs their male-vs-female (both zones)"),
  concord(of1, tv_$overall,
    sprintf("Figure 3 strong TF layer only (|Factor 1 activity| > %g, %d TFs)",
            STRONG_CUTOFF, length(f1_strong)), f1_strong),
  concord(oz$testes_vs_ova, tv_$overall, "Figure 5 dataset: gonadal TF activity (both zones) vs theirs"),
  concord(oz$centraltestes_vs_centralova, tv_$pericentral, "Figure 5 pericentral: ours vs theirs, zone-matched"),
  concord(oz$portaltestes_vs_portalova, tv_$periportal, "Figure 5 periportal: ours vs theirs, zone-matched"),
  concord(oz$testes_effect_zonation, tv_$interaction, "Figure 5 sex-by-zone interaction of TF activity: ours vs theirs"))
for (n in names(net_tfs)) {
  col <- if (grepl("central", n)) "centraltestes_vs_centralova" else "portaltestes_vs_portalova"
  tcol <- if (grepl("central", n)) "pericentral" else "periportal"
  rows[[length(rows) + 1]] <- concord(oz[[col]], tv_[[tcol]],
    sprintf("Figure 5 network TFs only: %s (%d TF nodes)", n, length(net_tfs[[n]])), net_tfs[[n]])
}
net_union <- sort(unique(unlist(net_tfs)))
rows[[length(rows) + 1]] <- concord(oz$testes_vs_ova, tv_$overall,
  sprintf("Figure 5 network TFs, union of the four sex-zone networks (%d TF nodes)",
          length(net_union)), net_union)
concordance <- do.call(rbind, rows)
write.csv(concordance, file.path(out_dir, "tf_activity_sex_concordance.csv"), row.names = FALSE)

# The per-TF table covers every TF we score, not only those also scorable in their RNA, so that
# the chromatin arm (ncb_atac_tf_activity_validation.R) is not restricted by their transcriptome.
all_tf <- rownames(ours_zon)
th_col <- function(k) { v <- rep(NA_real_, length(all_tf)); i <- match(all_tf, rownames(theirs))
  v[!is.na(i)] <- theirs[i[!is.na(i)], k]; v }
per_tf <- data.frame(TF = all_tf,
  ours_hepatocyte_gonadal = unname(ours_hep[all_tf]), ours_factor1 = unname(f1[all_tf]),
  ours_pericentral = ours_zon[all_tf, "centraltestes_vs_centralova"],
  ours_periportal = ours_zon[all_tf, "portaltestes_vs_portalova"],
  ours_interaction = ours_zon[all_tf, "testes_effect_zonation"],
  theirs_overall = th_col("overall"), theirs_pericentral = th_col("pericentral"),
  theirs_periportal = th_col("periportal"), theirs_interaction = th_col("interaction"),
  in_figure3_strong_layer = all_tf %in% f1_strong, in_figure3_network = all_tf %in% f3_nodes,
  in_any_figure5_network = all_tf %in% net_union, stringsAsFactors = FALSE)
per_tf <- per_tf[order(-abs(per_tf$ours_hepatocyte_gonadal)), ]
write.csv(per_tf, file.path(out_dir, "tf_activity_sex_per_tf.csv"), row.names = FALSE)

# --- 2. the Figure 3 eRegulon test, extended to the Figure 5 zonal TF layers ------------------
ncb <- read.csv("data/external/ncb_liver_multiome/hepatocyte_eregulon_triplets.csv.gz",
                stringsAsFactors = FALSE)
universe <- rownames(ours_zon)                       # the 367 TFs we score: the honest background
ncb_in_universe <- intersect(sort(unique(ncb$TF)), universe)
reg_u <- REG[REG$target %in% tz$gene, ]
size <- tapply(reg_u$target, reg_u$source, function(t) length(unique(t)))

enrich <- function(layer, label) {
  layer <- intersect(layer, universe)
  a <- length(intersect(layer, ncb_in_universe))
  b <- length(layer) - a
  c_ <- length(ncb_in_universe) - a
  d <- length(universe) - length(layer) - c_
  ft <- fisher.test(matrix(c(a, b, c_, d), nrow = 2, byrow = TRUE))
  dat <- data.frame(tf = universe, stringsAsFactors = FALSE)
  dat$in_layer <- dat$tf %in% layer
  dat$has_eRegulon <- dat$tf %in% ncb_in_universe
  dat$prior_targets <- as.numeric(size[dat$tf]); dat$prior_targets[is.na(dat$prior_targets)] <- 0
  g_full <- glm(has_eRegulon ~ log1p(prior_targets) + in_layer, data = dat, family = binomial)
  adj <- summary(g_full)$coefficients["in_layerTRUE", ]
  set.seed(SEED)
  dat$size_bin <- cut(log1p(dat$prior_targets),
    breaks = quantile(log1p(dat$prior_targets), probs = 0:5 / 5), include.lowest = TRUE)
  null <- replicate(N_PERM, {
    picked <- unlist(lapply(split(dat, dat$size_bin), function(s) {
      k <- sum(s$in_layer); pool <- which(!s$in_layer)
      if (k == 0L || length(pool) == 0L) return(character(0))
      s$tf[sample(pool, min(k, length(pool)))]
    }), use.names = FALSE)
    sum(dat$has_eRegulon[dat$tf %in% picked])
  })
  data.frame(layer = label, n_layer = length(layer), n_with_eRegulon = a,
    pct_layer = 100 * a / length(layer),
    pct_other = 100 * c_ / (length(universe) - length(layer)),
    fisher_or = unname(ft$estimate), fisher_ci_low = ft$conf.int[1],
    fisher_ci_high = ft$conf.int[2], fisher_p = ft$p.value,
    size_adjusted_log_or = adj[["Estimate"]], size_adjusted_p = adj[["Pr(>|z|)"]],
    perm_null_mean = mean(null), perm_p = (1 + sum(null >= a)) / (1 + length(null)),
    stringsAsFactors = FALSE)
}
enr <- do.call(rbind, c(
  list(enrich(f1_strong, sprintf("Figure 3 strong TF layer (|activity| > %g)", STRONG_CUTOFF)),
       enrich(f3_nodes, "Figure 3 network TF nodes (Figure 3B, S14A)")),
  lapply(names(net_tfs), function(n) enrich(net_tfs[[n]], paste("Figure 5 network:", n))),
  list(enrich(net_union, "Figure 5 networks, union"))))
write.csv(enr, file.path(out_dir, "figure5_tf_layer_vs_ncb_eregulons.csv"), row.names = FALSE)

# target-set agreement for the Figure 5 network TFs that have an eRegulon
expressed <- unique(tz$gene)
shared5 <- sort(intersect(net_union, ncb_in_universe))
tg <- do.call(rbind, lapply(shared5, function(tf) {
  ours_t <- intersect(unique(REG$target[REG$source == tf]), expressed)
  theirs_t <- intersect(unique(ncb$gene[ncb$TF == tf]), expressed)
  ov <- length(intersect(ours_t, theirs_t))
  data.frame(TF = tf,
    networks = paste(names(net_tfs)[vapply(net_tfs, function(s) tf %in% s, logical(1))],
                     collapse = ";"),
    our_targets = length(ours_t), their_targets = length(theirs_t), overlap = ov,
    expected = length(ours_t) * length(theirs_t) / length(expressed),
    p = phyper(ov - 1L, length(ours_t), length(expressed) - length(ours_t), length(theirs_t),
               lower.tail = FALSE), stringsAsFactors = FALSE)
}))
tg$fdr <- p.adjust(tg$p, "BH")
tg <- tg[order(tg$p), ]
write.csv(tg, file.path(out_dir, "figure5_shared_tf_target_overlap.csv"), row.names = FALSE)

# --- README ------------------------------------------------------------------------------------
r <- function(lbl) concordance[grep(lbl, concordance$comparison, fixed = TRUE)[1], ]
f3 <- r("Figure 3 layer: hepatocyte gonadal")
f5c <- r("Figure 5 pericentral")
f5p <- r("Figure 5 periportal")
f5i <- r("Figure 5 sex-by-zone interaction")
f5u <- r("union of the four sex-zone networks")
e3 <- enr[1, ]; e5 <- enr[nrow(enr), ]

writeLines(c(
  "# Transcription-factor activity by sex, ours against an independent cohort's own re-analysis",
  "",
  "Produced by `scripts/reports/ncb_tf_activity_sex_concordance.R`.",
  "External cohort: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0,",
  "GEO GSE328206, the eight 3-month multiome libraries. Their hepatocytes were re-called, zoned",
  "with our workflow and contrasted male versus female by",
  "`scripts/reports/ncb_young_multiome_crossval.R`; the sex-by-zone interaction is fitted here on",
  "the same pseudobulk, with mouse as a blocking factor, the same way round as our",
  "`testes_effect_zonation`.",
  "",
  "## What is compared",
  "The same inference, unchanged, on both sides: decoupleR ULM over the regulon prior of the",
  sprintf("manuscript (CollecTRI with the curated ESR1 and AR target sets), minsize %d, %d TFs scored",
          MINSIZE, length(universe)),
  sprintf("in our data and %d of them also scorable in theirs.", nrow(theirs)),
  "Ours is testes minus ovaries, theirs is male minus female; positive means more active in males",
  "on both sides (`sign_convention_check.csv`).",
  "",
  "## Directional agreement",
  sprintf("Figure 3 hepatocyte TF layer: Spearman rho %.2f (p = %.2g, %d TFs); of the %d factors we",
          f3$spearman_rho, f3$spearman_p, f3$n_tf, f3$n_strong),
  sprintf("call strongly active, %d (%.0f%%) move the same way in their cohort (binomial p = %.2g).",
          f3$n_strong_agree, f3$pct_strong_agree, f3$strong_binomial_p),
  sprintf("Figure 5, zone-matched: pericentral rho %.2f (p = %.2g), %d of %d strong factors agree;",
          f5c$spearman_rho, f5c$spearman_p, f5c$n_strong_agree, f5c$n_strong),
  sprintf("periportal rho %.2f (p = %.2g), %d of %d agree.",
          f5p$spearman_rho, f5p$spearman_p, f5p$n_strong_agree, f5p$n_strong),
  sprintf("Restricted to the TF nodes of the four sex-and-zone networks: rho %.2f (p = %.2g, %d TFs).",
          f5u$spearman_rho, f5u$spearman_p, f5u$n_tf),
  "The sex-by-zone interaction, which is the harder test, is weaker but in the same",
  sprintf("direction: rho %.2f (p = %.2g), %d of %d strong factors agree (binomial p = %.2g).",
          f5i$spearman_rho, f5i$spearman_p, f5i$n_strong_agree, f5i$n_strong,
          f5i$strong_binomial_p),
  "",
  "## eRegulon membership, the Figure 3 test extended to the zonal layers",
  "Independent of the above: do the TFs in our networks carry a hepatocyte eRegulon defined from",
  "paired snRNA and snATAC (their Supplementary Table 5), against the background of the TFs we",
  "score, adjusted for regulon size?",
  sprintf("Figure 3 strong layer: %d of %d (%.0f%%) versus %.0f%% of the rest, Fisher OR %.2f, p = %.2g;",
          e3$n_with_eRegulon, e3$n_layer, e3$pct_layer, e3$pct_other, e3$fisher_or, e3$fisher_p),
  sprintf("  size-adjusted p = %.2g, size-matched permutation p = %.2g.",
          e3$size_adjusted_p, e3$perm_p),
  sprintf("Figure 5 networks (union, %d TF nodes): %d with an eRegulon (%.0f%% versus %.0f%%),",
          e5$n_layer, e5$n_with_eRegulon, e5$pct_layer, e5$pct_other),
  sprintf("  Fisher OR %.2f, p = %.2g; size-adjusted p = %.2g; permutation p = %.2g.",
          e5$fisher_or, e5$fisher_p, e5$size_adjusted_p, e5$perm_p),
  sprintf("Target-set agreement for the %d network TFs with an eRegulon: %d shared targets against",
          nrow(tg), sum(tg$overlap)),
  sprintf("  %.1f expected; %d significant at FDR < 0.05.", sum(tg$expected), sum(tg$fdr < 0.05)),
  "",
  "## The limit that matters",
  "Their mice are gonadally intact, so their male-versus-female contrast mixes gonadal and",
  "chromosomal sex; in wild-type mice the two coincide, which is what makes the comparison",
  "meaningful at all. Agreement corroborates the TF-activity inference and nothing about the",
  "gonadal attribution, which only the FCG design separates. Both sides also use the same",
  "regulon prior, so this tests reproducibility of the inference across cohorts and platforms,",
  "not independence from the prior; that is what the eRegulon test above and the chromatin arm",
  "in `README_atac_tf_activity.md` are for.",
  "",
  "## Files",
  "`tf_activity_sex_concordance.csv`, `tf_activity_sex_per_tf.csv`, `sign_convention_check.csv`,",
  "`figure5_tf_layer_vs_ncb_eregulons.csv`, `figure5_shared_tf_target_overlap.csv`."
), file.path(out_dir, "README_tf_activity_sex_concordance.md"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo_tf_activity_sex_concordance.txt"))
print(concordance, row.names = FALSE, digits = 3)
print(enr, row.names = FALSE, digits = 3)
cat("Wrote ", out_dir, "\n", sep = "")
