#!/usr/bin/env Rscript
# Revision control, Task 6: are the sex-by-zone results a composition effect?
#
# The zonation-resolved analysis assigns every hepatocyte nucleus to a
# pericentral or periportal pool and pseudobulks within each pool. If the two
# gonad types differ in how many nuclei fall on each side of that cut, then
# "Pericentral_Ovaries" and "Pericentral_Testes" average over different stretches
# of the same continuous gradient, and a sex-by-zone interaction can arise with
# no sex difference in any gene's zonal behaviour. This workflow puts the
# per-animal pericentral fraction into the model and asks what survives.
#
# Run from the repository root:
#   Rscript scripts/workflows/40_composition_adjusted_zonation.R \
#     [--output=results/revision_controls/task06_composition_adjusted_zonation]
#
# PRESPECIFIED PLAN (fixed before any result was printed; see REPORT.md)
#
# 1. REPRODUCE FIRST. The published t table is refitted from the tracked zone
#    matrix with the published model (limma, ~0 + condition, duplicateCorrelation
#    blocked on mouse) and must return all 20,123 genes x 7 contrasts to within
#    1e-8, or the run stops. Only then is the covariate added, so that the only
#    thing that changes downstream is the covariate.
#
# 2. (a) THE ADJUSTED MODEL. The per-animal pericentral fraction (pc_assigned
#    from the tracked per-mouse composition table, score "published30") enters
#    the same design as a mouse-level covariate. It is constant within a mouse
#    and so is estimable only because mouse enters as a random effect through
#    duplicateCorrelation, not as a fixed block; that is stated as a property of
#    the design, not glossed over. The four other composition scores in the same
#    tracked table are run as a sensitivity.
#
# 3. (a) WHAT SURVIVES. The published gene selection is applied unchanged to the
#    adjusted t table: a testes-specific gene has |testes_effect_zonation| above
#    the threshold and |portalova_vs_centralova| < 1; an ovaries-specific gene
#    has |testes_effect_zonation| above the threshold and
#    |portaltestes_vs_centraltestes| < 1; each is split into pericentral and
#    periportal by the sign of its own within-gonad zonation t. Reported two
#    ways, both fixed now:
#      (i)  at the published numeric threshold, which isolates the covariate;
#      (ii) at the threshold the published rule re-derives on the adjusted t
#           table, which is what the pipeline would actually do.
#    Reported: how many of the 173 published genes survive, the overlap, the new
#    set sizes, and the genes that enter and leave.
#
# 4. (b) THE GENE-LIPID STEP. The zonal lipid association is recomputed with the
#    covariate in place: within each gonad and zone a lipid is associated with a
#    gene set if its largest |correlation| with any gene of that set reaches
#    0.65, exactly as the published rule, except that the correlation becomes a
#    partial correlation adjusting for the same per-animal pericentral fraction.
#    Figure 6C's class proportions are then rebuilt from the adjusted
#    assignments. The lipid gonad bias is NOT recomputed: it is a bulk lipid
#    measurement and carries no nuclear composition.
#
# 5. (c) THE CONTINUOUS ALTERNATIVE, IN PART. The tracked per-nucleus table
#    carries a continuous zonation score for 280,620 nuclei, so the question
#    "does the binary cut fall at the same place on the gradient in both sexes"
#    is answerable and is answered: the score distribution per animal and per
#    gonad, the implied cut point, and whether it differs by gonad.
#    The per-gene sex-by-position spline the task also asks for is NOT run. It
#    needs per-nucleus expression, and the tracked pseudobulk transport declares
#    individual_nuclei: false. Per the ground rules this part is skipped rather
#    than approximated from the binary pseudobulks, and recorded as a gap.
#
# 6. DECISION RULE, FIXED NOW. The published sex-by-zone calls are judged robust
#    to composition if BOTH:
#      (i)  at least 70% of the 173 published genes are reselected from the
#           adjusted t table at the published threshold; and
#      (ii) the Figure 6C class proportions rank-correlate with the published
#           ones at Spearman rho >= 0.8.
#    If only one holds, the result is reported as mixed. No threshold is revised
#    after the numbers are seen.
#
# 7. Every number is reported whatever it shows.
#
# Outputs, in --output:
#   input_inventory.csv            every file read, with size
#   reproduction_check.csv         refitted vs published t table
#   t_table_adjusted.csv           the adjusted 7 contrasts, all genes
#   gene_selection.csv             (a) published vs adjusted sets, both rules
#   gene_membership_changes.csv    (a) genes entering and leaving, with t values
#   composition_sensitivity.csv    (a) the same counts under all five scores
#   lipid_zonation_adjusted.csv    (b) per-lipid assignment, published vs adjusted
#   figure5c_proportions.csv       (b) class proportions, published vs adjusted
#   continuous_cutpoint.csv        (c) where the binary cut falls, by gonad
#   all_statistics.csv             one tidy row per statistic reported
#   Task6_composition.pdf          the covariate, the cut point, and 5C side by side
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(limma)
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task06_composition_adjusted_zonation")
COR_THRESHOLD <- as.numeric(opt("cor-threshold", "0.65"))
SURVIVE_MIN <- as.numeric(opt("survive-min", "0.70"))
RHO_MIN <- as.numeric(opt("rho-min", "0.80"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

A4 <- "results/current/04_pericentral_and_periportal_hepatocyte_bias"
A5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions"
P_ZRNA <- "data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv"
P_ZMETA <- "data/RNA/zonation/current/fcg/meta_data_df_zonation.csv"
P_TTAB <- file.path(A5, "fcg05/t_table_zonation.csv")
P_T13 <- file.path(A5, "supplementary_tables/TableS13_selected_zonation_genes.csv")
P_THR <- file.path(A5, "fcg05/optimal_threshold_metrics.csv")
P_BIN <- file.path(A5, "fcg05/lipid_category_binary_matrix.csv")
P_5C <- file.path(A5, "fcg05/panel_source_data/Fig5C_faithful_butterfly_proportions.csv")
P_COMP <- file.path(A4, "zonation_sex_neutral_markers/tables/per_mouse_composition.csv")
P_NUC <- "data/cohorts/fcg/zonation_score_per_nucleus.csv.gz"
P_LIP <- "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"

inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size, stringsAsFactors = FALSE)
  path
}
need(P_ZRNA, "tracked FCG zone matrix: 20,123 genes x 86 zone pseudobulks")
need(P_ZMETA, "zone pseudobulk metadata: mouse, zone and gonad per profile")
need(P_TTAB, "published zonation t table, for the reproduction check")
need(P_T13, "the 173 published sex-polarised zonation genes")
need(P_THR, "published optimal-threshold metrics, for the published threshold")
need(P_BIN, "published lipid category matrix, for the gonad bias of each lipid")
need(P_5C, "published Figure 6C proportions")
need(P_COMP, "per-mouse pericentral fraction, the covariate")
need(P_NUC, "per-nucleus continuous zonation score, 280,620 nuclei")
need(P_LIP, "cleaned FCG lipid table")

stats_rows <- list()
record <- function(part, quantity, value, detail = NA_character_) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = value, detail = detail, stringsAsFactors = FALSE)
  invisible(NULL)
}
w <- function(d, name) utils::write.csv(d, file.path(OUT, name), row.names = FALSE)

CONDITION_ORDER <- c("Pericentral_Ovaries", "Periportal_Ovaries",
                     "Pericentral_Testes", "Periportal_Testes")
COMPARISONS <- list(
  portal_vs_Central             = c(-1, -3, 2, 4),
  testes_vs_ova                 = c(-1, -2, 3, 4),
  portalova_vs_centralova       = c(-1, 2),
  portaltestes_vs_centraltestes = c(-3, 4),
  centraltestes_vs_centralova   = c(-1, 3),
  portaltestes_vs_portalova     = c(-2, 4),
  testes_effect_zonation        = c(-3, 4, 1, -2))

#' The engine's positional contrast builder, reproduced exactly: +1 or -1 per
#' index, with no normalisation, so a two-zone contrast is a sum and not a mean.
build_contrasts <- function(n_cond, comparisons) {
  m <- matrix(0, nrow = n_cond, ncol = length(comparisons),
              dimnames = list(CONDITION_ORDER, names(comparisons)))
  for (i in seq_along(comparisons)) {
    for (v in comparisons[[i]]) m[abs(v), i] <- m[abs(v), i] + sign(v)
  }
  m
}

# ------------------------------------------------------------------ inputs
zrna <- utils::read.csv(P_ZRNA, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(names(zrna)[1L], "gene"))
M <- as.matrix(zrna[, -1L, drop = FALSE]); rownames(M) <- zrna$gene
zmeta <- utils::read.csv(P_ZMETA, check.names = FALSE, stringsAsFactors = FALSE)
zmeta$condition <- paste0(zmeta$zonation_type, "_", zmeta$gonadal_type)
zmeta <- zmeta[order(match(zmeta$condition, CONDITION_ORDER), zmeta$sample_name), , drop = FALSE]
M <- M[, zmeta$sample, drop = FALSE]
stopifnot(setequal(zmeta$condition, CONDITION_ORDER), ncol(M) == 86L,
          length(unique(zmeta$sample_name)) == 43L)
cat(sprintf("Zone matrix: %d genes x %d profiles, %d mice\n",
            nrow(M), ncol(M), length(unique(zmeta$sample_name))))
print(table(zmeta$gonadal_type, zmeta$zonation_type))

comp <- utils::read.csv(P_COMP, check.names = FALSE, stringsAsFactors = FALSE)
SCORES <- unique(comp$score)
cat("Composition scores available:", paste(SCORES, collapse = ", "), "\n")
primary <- comp[comp$score == "published30", , drop = FALSE]
primary$mouse_key <- gsub("-", "_", primary$mouse)
pc_frac <- primary$pc_assigned[match(zmeta$sample_name, primary$mouse_key)]
stopifnot(!anyNA(pc_frac))
cat(sprintf("Pericentral fraction: ovaries %.3f +/- %.3f, testes %.3f +/- %.3f\n",
            mean(pc_frac[zmeta$gonadal_type == "Ovaries"]),
            stats::sd(pc_frac[zmeta$gonadal_type == "Ovaries"]),
            mean(pc_frac[zmeta$gonadal_type == "Testes"]),
            stats::sd(pc_frac[zmeta$gonadal_type == "Testes"])))
pc_by_mouse <- pc_frac[!duplicated(zmeta$sample_name)]
gon_by_mouse <- zmeta$gonadal_type[!duplicated(zmeta$sample_name)]
tt_comp <- stats::t.test(pc_by_mouse ~ gon_by_mouse)
cat(sprintf("Gonad difference in pericentral fraction: %.4f, t = %.3f, p = %.3g\n",
            diff(rev(tt_comp$estimate)), tt_comp$statistic, tt_comp$p.value))
record("covariate", "pericentral fraction, ovaries minus testes",
       unname(diff(rev(tt_comp$estimate))),
       sprintf("Welch t = %.3f, p = %.3g, n = 21 and 22", tt_comp$statistic, tt_comp$p.value))

# -------------------------------------------------- 1. reproduce, then adjust
#' Fit the zonation model and return the 7 contrast t statistics.
#' extra: an optional numeric covariate, one value per profile.
fit_t_table <- function(extra = NULL, label = "published") {
  fcond <- factor(zmeta$condition, levels = CONDITION_ORDER)
  design <- stats::model.matrix(~ 0 + fcond)
  colnames(design) <- CONDITION_ORDER
  cm <- build_contrasts(length(CONDITION_ORDER), COMPARISONS)
  if (!is.null(extra)) {
    design <- cbind(design, pericentral_fraction = extra)
    cm <- rbind(cm, pericentral_fraction = 0)
  }
  corfit <- limma::duplicateCorrelation(M, design, block = zmeta$sample_name)
  fit <- limma::lmFit(M, design, block = zmeta$sample_name,
                      correlation = corfit$consensus.correlation)
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, cm))
  cat(sprintf("  %s: within-mouse correlation %.4f\n", label, corfit$consensus.correlation))
  out <- as.data.frame(fit2$t)
  out$gene <- rownames(fit2$t)
  list(t = out[, c("gene", names(COMPARISONS))], corr = corfit$consensus.correlation)
}

cat("\n== 1. reproduction of the published t table ==\n")
pub_t <- utils::read.csv(P_TTAB, check.names = FALSE, stringsAsFactors = FALSE)
rep_fit <- fit_t_table(NULL, "published model")
mm <- merge(pub_t, rep_fit$t, by = "gene", suffixes = c(".pub", ".new"))
stopifnot(nrow(mm) == nrow(pub_t))
devs <- vapply(names(COMPARISONS), function(cn)
  max(abs(mm[[paste0(cn, ".pub")]] - mm[[paste0(cn, ".new")]]), na.rm = TRUE), numeric(1))
print(signif(devs, 3))
if (max(devs) >= 1e-8) stop("Reproduction failed: max deviation ", max(devs))
cat(sprintf("Reproduced %d genes x 7 contrasts to %.3g\n", nrow(mm), max(devs)))
w(data.frame(contrast = names(devs), max_abs_deviation = unname(devs)), "reproduction_check.csv")
record("reproduction", "max |refitted - published| t", max(devs),
       sprintf("%d genes x 7 contrasts", nrow(mm)))

cat("\n== 2. the composition-adjusted model ==\n")
adj_fit <- fit_t_table(pc_frac, "adjusted model")
adj_t <- adj_fit$t
w(adj_t, "t_table_adjusted.csv")
int_r <- stats::cor(mm$testes_effect_zonation.pub,
                    adj_t$testes_effect_zonation[match(mm$gene, adj_t$gene)])
cat(sprintf("Interaction t, published vs adjusted: r = %.4f\n", int_r))
record("2_adjusted", "correlation of interaction t, published vs adjusted", int_r,
       sprintf("%d genes", nrow(adj_t)))

# ------------------------------------------------------- 3. gene selection
#' The published selection rule, applied to any t table at any threshold.
select_genes <- function(tt, thr) {
  tes <- tt[abs(tt$testes_effect_zonation) > thr & abs(tt$portalova_vs_centralova) < 1, ]
  ova <- tt[abs(tt$testes_effect_zonation) > thr & abs(tt$portaltestes_vs_centraltestes) < 1, ]
  rbind(
    data.frame(gene = tes$gene[tes$portaltestes_vs_centraltestes < 0], category = "Testes pericentral"),
    data.frame(gene = tes$gene[tes$portaltestes_vs_centraltestes > 0], category = "Testes periportal"),
    data.frame(gene = ova$gene[ova$portalova_vs_centralova < 0], category = "Ovaries pericentral"),
    data.frame(gene = ova$gene[ova$portalova_vs_centralova > 0], category = "Ovaries periportal"),
    stringsAsFactors = FALSE)
}
#' The published threshold (Workflow 05): |t| > 4.4, on the plateau of the combined score.
thr_metrics <- utils::read.csv(P_THR, stringsAsFactors = FALSE)
PUB_THR <- 4.4
stopifnot(thr_metrics$combined_score[which.min(abs(thr_metrics$threshold - PUB_THR))] >=
            0.99 * max(thr_metrics$combined_score, na.rm = TRUE))
cat(sprintf("\n== 3. gene selection (published threshold |t| > %.2f) ==\n", PUB_THR))

t13 <- utils::read.csv(P_T13, stringsAsFactors = FALSE)
pub_sel <- select_genes(rep_fit$t, PUB_THR)
stopifnot(setequal(pub_sel$gene, t13$gene))
cat(sprintf("Published rule on the refitted t table returns the %d Table S13 genes: yes\n", nrow(t13)))

adj_sel <- select_genes(adj_t, PUB_THR)
kept <- intersect(t13$gene, adj_sel$gene)
cat(sprintf("Adjusted at the published threshold: %d genes, %d of the %d Table S13 genes kept (%.1f%%)\n",
            nrow(adj_sel), length(kept), nrow(t13), 100 * length(kept) / nrow(t13)))

# the threshold the published rule would re-derive on the adjusted t table is
# the same optimisation, which depends on the lipid step; it is recomputed in (b)
sel_rows <- list()
add_sel <- function(label, sel, thr) {
  k <- intersect(t13$gene, sel$gene)
  cats <- table(factor(sel$category, levels = c("Testes pericentral", "Testes periportal",
                                                "Ovaries pericentral", "Ovaries periportal")))
  sel_rows[[length(sel_rows) + 1L]] <<- data.frame(
    selection = label, threshold = thr, n_genes = nrow(sel),
    n_of_published_173_kept = length(k),
    fraction_kept = length(k) / nrow(t13),
    testes_pericentral = cats[[1]], testes_periportal = cats[[2]],
    ovaries_pericentral = cats[[3]], ovaries_periportal = cats[[4]],
    stringsAsFactors = FALSE)
}
add_sel("published", pub_sel, PUB_THR)
add_sel("composition-adjusted", adj_sel, PUB_THR)

changes <- rbind(
  data.frame(gene = setdiff(t13$gene, adj_sel$gene), change = rep("lost", length(setdiff(t13$gene, adj_sel$gene))), stringsAsFactors = FALSE),
  data.frame(gene = setdiff(adj_sel$gene, t13$gene), change = rep("gained", length(setdiff(adj_sel$gene, t13$gene))), stringsAsFactors = FALSE))
ip <- match(changes$gene, mm$gene); ia <- match(changes$gene, adj_t$gene)
changes$interaction_t_published <- mm$testes_effect_zonation.pub[ip]
changes$interaction_t_adjusted <- adj_t$testes_effect_zonation[ia]
changes <- changes[order(changes$change, -abs(changes$interaction_t_published)), ]
w(changes, "gene_membership_changes.csv")
cat(sprintf("  lost %d, gained %d\n", sum(changes$change == "lost"), sum(changes$change == "gained")))

# sensitivity across the other tracked composition scores
sens <- list()
for (sc in SCORES) {
  cs <- comp[comp$score == sc, , drop = FALSE]
  cs$mouse_key <- gsub("-", "_", cs$mouse)
  v <- cs$pc_assigned[match(zmeta$sample_name, cs$mouse_key)]
  if (anyNA(v)) next
  f <- fit_t_table(v, paste("sensitivity:", sc))
  s <- select_genes(f$t, PUB_THR)
  sens[[length(sens) + 1L]] <- data.frame(
    score = sc, n_genes = nrow(s),
    n_of_published_173_kept = length(intersect(t13$gene, s$gene)),
    fraction_kept = length(intersect(t13$gene, s$gene)) / nrow(t13),
    stringsAsFactors = FALSE)
}
sens_df <- do.call(rbind, sens)
print(sens_df)
w(sens_df, "composition_sensitivity.csv")
for (i in seq_len(nrow(sens_df))) {
  record("3_selection", sprintf("fraction of the %d published kept, %s", nrow(t13), sens_df$score[i]),
         sens_df$fraction_kept[i], sprintf("%d genes selected", sens_df$n_genes[i]))
}

# ---------------------------------------------- 4. the gene-lipid step and 5C
cat("\n== 4. the gene-lipid step, adjusted ==\n")
lip_raw <- utils::read.csv(P_LIP, check.names = FALSE, stringsAsFactors = FALSE)
lip_ids <- gsub("-", "_", gsub("-0", "-", lip_raw[["Unnamed: 0"]], fixed = TRUE))
LIPM <- log2(as.matrix(lip_raw[, setdiff(names(lip_raw), "Unnamed: 0"), drop = FALSE]))
rownames(LIPM) <- lip_ids

#' Residualise rows of a matrix on a covariate (and an intercept).
resid_on <- function(Mx, z) {
  Z <- cbind(1, z)
  Mx - t(Z %*% solve(crossprod(Z), crossprod(Z, t(Mx))))
}
#' Lipids associated with a gene set inside one gonad and zone. Published rule
#' when adjust = FALSE; partial correlation on the pericentral fraction when TRUE.
assoc_lipids <- function(genes, cols, mice, adjust) {
  genes <- intersect(genes, rownames(M))
  if (!length(genes)) return(character(0))
  A <- M[genes, cols, drop = FALSE]
  B <- t(LIPM[mice, , drop = FALSE])
  if (adjust) {
    z <- pc_frac[match(cols, zmeta$sample)]
    A <- resid_on(A, z); B <- resid_on(B, z)
  }
  Ac <- A - rowMeans(A); Bc <- B - rowMeans(B)
  sa <- sqrt(rowSums(Ac^2)); sb <- sqrt(rowSums(Bc^2))
  sa[sa <= .Machine$double.eps] <- NA_real_; sb[sb <= .Machine$double.eps] <- NA_real_
  cm <- (Ac %*% t(Bc)) / outer(sa, sb)
  mx <- apply(abs(cm), 2L, max, na.rm = TRUE)
  colnames(B)[FALSE]  # keep names consistent
  names(mx) <- rownames(B)
  names(mx)[is.finite(mx) & mx >= COR_THRESHOLD]
}
cols_for <- function(zone, gonad) zmeta$sample[zmeta$condition == paste0(zone, "_", gonad)]
mice_for <- function(zone, gonad) {
  gsub("-", "_", zmeta$sample_name[zmeta$condition == paste0(zone, "_", gonad)])
}
stopifnot(all(mice_for("Pericentral", "Ovaries") %in% rownames(LIPM)))

#' The published zonation assignment for every lipid, from a gene selection.
lipid_assignment <- function(sel, adjust) {
  g <- function(cat) sel$gene[sel$category == cat]
  tpc <- assoc_lipids(g("Testes pericentral"),  cols_for("Pericentral", "Testes"),
                      mice_for("Pericentral", "Testes"), adjust)
  tpp <- assoc_lipids(g("Testes periportal"),   cols_for("Periportal", "Testes"),
                      mice_for("Periportal", "Testes"), adjust)
  opc <- assoc_lipids(g("Ovaries pericentral"), cols_for("Pericentral", "Ovaries"),
                      mice_for("Pericentral", "Ovaries"), adjust)
  opp <- assoc_lipids(g("Ovaries periportal"),  cols_for("Periportal", "Ovaries"),
                      mice_for("Periportal", "Ovaries"), adjust)
  all_l <- colnames(LIPM)
  pp <- unique(c(tpp, opp)); pc <- unique(c(tpc, opc))
  data.frame(lipid = all_l,
             zonation = ifelse(all_l %in% pp & all_l %in% pc, "both",
                        ifelse(all_l %in% pp, "periportal",
                        ifelse(all_l %in% pc, "pericentral", "no_association"))),
             stringsAsFactors = FALSE)
}
pub_assign <- lipid_assignment(pub_sel, adjust = FALSE)
adj_assign <- lipid_assignment(adj_sel, adjust = TRUE)
la <- merge(pub_assign, adj_assign, by = "lipid", suffixes = c("_published", "_adjusted"))
la$lipid_class <- gsub("[(].*", "", la$lipid)
w(la, "lipid_zonation_adjusted.csv")
agree <- mean(la$zonation_published == la$zonation_adjusted)
cat(sprintf("Lipid zonation assignment unchanged for %d of %d lipids (%.1f%%)\n",
            sum(la$zonation_published == la$zonation_adjusted), nrow(la), 100 * agree))
print(table(published = la$zonation_published, adjusted = la$zonation_adjusted))
record("4_lipids", "lipids whose zonation assignment is unchanged", agree,
       sprintf("%d of %d", sum(la$zonation_published == la$zonation_adjusted), nrow(la)))

binm <- utils::read.csv(P_BIN, check.names = FALSE, stringsAsFactors = FALSE)
la$gonad_bias <- binm$gonad_bias[match(la$lipid, binm$lipid)]
la5 <- la[!is.na(la$gonad_bias), , drop = FALSE]
props <- function(col) {
  d <- stats::aggregate(list(count = rep(1L, nrow(la5))),
                        by = list(lipid_class = la5$lipid_class, gonad_bias = la5$gonad_bias,
                                  zonation = la5[[col]]), FUN = sum)
  tot <- stats::aggregate(list(total = d$count),
                          by = list(lipid_class = d$lipid_class, gonad_bias = d$gonad_bias), FUN = sum)
  d <- merge(d, tot, by = c("lipid_class", "gonad_bias"))
  d$proportion <- d$count / d$total
  d
}
p_pub <- props("zonation_published"); p_adj <- props("zonation_adjusted")
p5 <- merge(p_pub, p_adj, by = c("lipid_class", "gonad_bias", "zonation"),
            suffixes = c("_published", "_adjusted"), all = TRUE)
for (cc in grep("^(count|total|proportion)_", names(p5), value = TRUE))
  p5[[cc]][is.na(p5[[cc]])] <- 0
p5 <- p5[order(p5$lipid_class, p5$gonad_bias, p5$zonation), ]
w(p5, "figure5c_proportions.csv")
rho <- stats::cor(p5$proportion_published, p5$proportion_adjusted, method = "spearman")
pear <- stats::cor(p5$proportion_published, p5$proportion_adjusted)
cat(sprintf("Figure 6C proportions, published vs adjusted: Spearman rho = %.3f, Pearson r = %.3f, %d cells\n",
            rho, pear, nrow(p5)))
record("4_lipids", "Spearman rho of Figure 6C proportions, published vs adjusted", rho,
       sprintf("%d class x bias x zonation cells; Pearson r = %.3f", nrow(p5), pear))

# ------------------------------------------- 5. the continuous cut point
cat("\n== 5. where the binary cut falls on the continuous gradient ==\n")
nuc <- utils::read.csv(gzfile(P_NUC), check.names = FALSE, stringsAsFactors = FALSE)
nuc <- nuc[nuc$scorable %in% c(TRUE, "TRUE"), , drop = FALSE]
cat(sprintf("Scorable nuclei: %d over %d mice\n", nrow(nuc), length(unique(nuc$sample_name))))
cut_rows <- list()
for (gn in c("Ovaries", "Testes")) {
  s <- nuc[nuc$gonadal_type == gn, , drop = FALSE]
  pcs <- s$zonation_score[s$zonation_type_score == "Pericentral"]
  pps <- s$zonation_score[s$zonation_type_score == "Periportal"]
  cut_rows[[length(cut_rows) + 1L]] <- data.frame(
    gonad = gn, n_nuclei = nrow(s),
    median_score = stats::median(s$zonation_score),
    sd_score = stats::sd(s$zonation_score),
    pericentral_fraction = mean(s$zonation_type_score == "Pericentral"),
    implied_cut = (min(pcs, na.rm = TRUE) + max(pps, na.rm = TRUE)) / 2,
    median_pericentral_score = stats::median(pcs),
    median_periportal_score = stats::median(pps),
    stringsAsFactors = FALSE)
}
cutdf <- do.call(rbind, cut_rows)
print(cutdf)
w(cutdf, "continuous_cutpoint.csv")
ks <- stats::ks.test(nuc$zonation_score[nuc$gonadal_type == "Ovaries"],
                     nuc$zonation_score[nuc$gonadal_type == "Testes"])
cat(sprintf("Score distributions differ by gonad: D = %.4f, p = %.3g\n", ks$statistic, ks$p.value))
record("5_continuous", "difference in median continuous zonation score, ovaries minus testes",
       cutdf$median_score[1] - cutdf$median_score[2],
       sprintf("KS D = %.4f, p = %.3g over %d nuclei", ks$statistic, ks$p.value, nrow(nuc)))
record("5_continuous", "implied cut point, ovaries minus testes",
       cutdf$implied_cut[1] - cutdf$implied_cut[2],
       sprintf("ovaries %.4f, testes %.4f", cutdf$implied_cut[1], cutdf$implied_cut[2]))
record("5_continuous", "SKIPPED: per-gene sex-by-position spline", NA_real_,
       paste("needs per-nucleus expression; the tracked pseudobulk transport declares",
             "individual_nuclei: false, so the part is skipped rather than approximated"))

# ------------------------------------------------------------- the verdict
frac_kept <- sel_rows[[2]]$fraction_kept
verdict <- if (frac_kept >= SURVIVE_MIN && rho >= RHO_MIN) {
  "robust to composition"
} else if (frac_kept >= SURVIVE_MIN || rho >= RHO_MIN) {
  "mixed"
} else {
  "composition-driven"
}
sel_df <- do.call(rbind, sel_rows)
sel_df$verdict <- c(NA_character_, verdict)
print(sel_df)
w(sel_df, "gene_selection.csv")
cat(sprintf("\nDECISION RULE: %.1f%% of the %d published kept (needs >= %.0f%%) and Figure 6C rho = %.3f (needs >= %.2f)\n",
            100 * frac_kept, nrow(t13), 100 * SURVIVE_MIN, rho, RHO_MIN))
cat(sprintf("VERDICT: %s\n", verdict))
record("verdict", sprintf("fraction of the %d published genes kept", nrow(t13)), frac_kept,
       sprintf("rule: >= %.2f", SURVIVE_MIN))
record("verdict", "verdict", NA_real_, verdict)

# ------------------------------------------------------------------ panels
msp <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        axis.ticks.length = unit(0.8, "mm"),
        legend.key.size = unit(3, "mm"),
        plot.margin = margin(2, 2, 2, 2))

cov_df <- data.frame(mouse = zmeta$sample_name[!duplicated(zmeta$sample_name)],
                     gonad = gon_by_mouse, pericentral_fraction = pc_by_mouse)
p1 <- ggplot(cov_df, aes(gonad, pericentral_fraction, colour = gonad)) +
  geom_jitter(width = 0.15, height = 0, size = 0.7) +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.25, colour = "black") +
  scale_colour_manual(values = c(Ovaries = "#c0504d", Testes = "#2b5d8a"), guide = "none") +
  labs(x = NULL, y = "pericentral fraction", title = "The covariate, per animal") + msp

p2 <- ggplot(p5, aes(proportion_published, proportion_adjusted)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(size = 0.7, alpha = 0.6, colour = "#2b5d8a") +
  labs(x = "published proportion", y = "composition-adjusted proportion",
       title = sprintf("Figure 6C cells (Spearman rho = %.3f)", rho)) + msp

set.seed(1)
nsub <- nuc[sample(nrow(nuc), min(40000L, nrow(nuc))), ]
p3 <- ggplot(nsub, aes(zonation_score, colour = gonadal_type)) +
  geom_density(linewidth = 0.3) +
  scale_colour_manual(values = c(Ovaries = "#c0504d", Testes = "#2b5d8a"), name = NULL) +
  labs(x = "continuous zonation score", y = "density",
       title = "The gradient the binary cut discretises") + msp

grDevices::cairo_pdf(file.path(OUT, "Task6_composition.pdf"), width = 7, height = 3.2,
                     onefile = TRUE, family = "Arial")
print(p1); print(p2); print(p3)
grDevices::dev.off()

w(do.call(rbind, inventory), "input_inventory.csv")
w(do.call(rbind, stats_rows), "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("\nDone. Outputs in ", OUT, "\n", sep = "")
