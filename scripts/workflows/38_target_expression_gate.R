#!/usr/bin/env Rscript
# Revision control, Task 4: the target-expression gate, applied symmetrically.
#
# The manuscript excuses one failed knockdown arm on the grounds that the target
# was not expressed in culture. If low culture expression makes an arm
# uninterpretable, it has to do so for the arms that SUCCEEDED as well. This
# script applies that gate to every arm at once and recomputes the hit rate
# among the arms the gate leaves standing.
#
# It also produces, as a by-product, the round-1 concordance scores. The audit of
# 19 December 2026 recorded that the letter's round-1 ULM figures sat in no
# tracked file. The round-1 lipidomics IS tracked, so they are recomputed here
# from first principles rather than quoted.
#
# Run from the repository root:
#   Rscript scripts/workflows/38_target_expression_gate.R \
#     [--output=results/revision_controls/task04_target_expression_gate] [--gate=5]
#
# ANALYSIS PLAN (see REPORT.md)
#
# 1. Arms. All 27 rows of Table S19, which covers five transfection rounds. The
#    eleven round-1 (19 and 25 March 2025) and five round-2 (23 April 2025) arms
#    are the ones scored against an in vivo gene-lipid network; CSB334 and CSB336
#    are carried through the expression comparison but have no network score.
#    Control-well CPM comes from the tracked Table S19, which computes it the same
#    way for every round (TMM CPM in that round's Neg2 wells). In vivo hepatocyte
#    CPM is the mean CPM across the FCG hepatocyte zonal pseudobulks, so that
#    "expressed in the liver" and "expressed in culture" are measured alike.
#
# 2. Round-1 concordance. The round-1 lipidomics are fitted as the other rounds
#    were: log2 of the delivered intensities, limma with one coefficient per siRNA
#    and an additive replicate block, each siRNA against that round's own
#    lipidomics control (luciferase on 19 March, where no Neg2 wells were
#    measured; Neg2 on 25 March). The concordance score is then the MATCHED-LIPID
#    ULM of the arm against its own gene's in vivo lipid set, computed by the same
#    repository function that produces Figures 4G and 6F
#    (fig3fg_matched_ulm in scripts/core/validation_fig3fg.R). The whole-matrix
#    variant that Table S9 reports is computed alongside and written out, so the
#    two are never mixed. Round-2 scores are recomputed here from the tracked
#    knockdown t-table by the same code and must reproduce the tracked panel and
#    Workflow 35 values.
#
#    Which network supplies a gene's set is fixed by the round it was picked for:
#    the 19 March P450s and the 23 April Figure 3 candidates are scored against
#    the global (Figure 4) network, the 25 March zonation candidates and the
#    23 April Figure 5 candidates against the zonal (Figure 6) network of their
#    own context. An arm whose gene carries lipid edges in neither network cannot
#    be scored and is reported as such.
#
# 3. DECISION RULE, FIXED NOW.
#    GATE: an arm is INTERPRETABLE if its control-well CPM is >= 5. The threshold
#    is fixed here, independently of any hit rate, and applies to every arm
#    whatever its outcome. The manuscript's own threshold for "not expressed"
#    (0.1 CPM) is reported beside it as a sensitivity, unchanged after the fact.
#    HIT: an arm is a HIT if its matched-lipid ULM against its own gene's set is
#    NEGATIVE with nominal p < 0.05 - negative because the validation claim is
#    that knocking the gene down reverses its in vivo lipid associations.
#    The published hit rate is recomputed under this rule and any disagreement is
#    reported, not reconciled.
#
# 4. (c) Spearman correlation between control-well CPM and the concordance score
#    across the round-1 arms, and across every scored arm as a secondary. Spearman
#    is rank-based, so the zero-CPM arms are kept rather than dropped by a log.
#
# 5. (d) Off-target burden for EVERY arm, positive and negative alike, by the
#    criterion the reviewer letter uses: genes significant at FDR < 0.05, the
#    correlation of the arm's log2FC with the across-arm mean (the shared
#    component), the median log2FC of the six interferon genes the letter names,
#    and the count of target-specific genes, meaning significant with a residual
#    |log2FC| > 1 after subtracting that across-arm mean. For round 2 and CSB336
#    these come from the tracked shared-response summary. For round 1 they are
#    computed here with the same definitions, within each round, because the
#    tracked analysis never covered the March rounds. The 19 March luciferase arm
#    is reported but kept out of the shared-component mean: it is a second
#    non-targeting control, not a knockdown.
#
# 6. Every arm is reported whatever the outcome, including the arms the gate
#    excludes and the arms that cannot be scored.
#
# Outputs, in --output:
#   input_inventory.csv          every file read, with size
#   reproduction_check.csv       recomputed vs tracked round-2 scores
#   round1_lipid_fits.csv        canonical lipids x round-1 arms, limma statistics
#   concordance_scores.csv       matched-lipid and whole-matrix ULM per scored arm
#   round1_versus_letter.csv     the letter's quoted round-1 values beside these
#   arm_table.csv                THE table: one row per arm, gate, hit, burden
#   gate_summary.csv             hit rate before and after the gate
#   expression_comparison.csv    culture CPM beside in vivo hepatocyte CPM
#   off_target_burden.csv        (d) burden for every arm
#   all_statistics.csv           one tidy row per statistic reported
#   Task4_gate.pdf               concordance against culture CPM, gate marked
#   sessionInfo.txt

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task04_target_expression_gate")
GATE_CPM <- as.numeric(opt("gate", "5"))
stopifnot(is.finite(GATE_CPM), GATE_CPM > 0)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

A3 <- "results/current/03_gonadal_sex_biased_regulatory_circuitry"
A5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions"
# Workflow 49 tables, read through the Workflow 50 crosswalk (22 Dec 2026, task 28/30); the
# retired ../misc/data/metabolomics/lipidomics_2025031{9,25}transfections.csv were the facility merges.
P_LIP <- c("2025-03-19" = "data/metabolomics/transfections_hepatocytes_20250319_merged.csv",
           "2025-03-25" = "data/metabolomics/transfections_hepatocytes_20250325_merged.csv")
source("scripts/core/lipid_crosswalk.R")
LIP_CONTROL <- c("2025-03-19" = "luc", "2025-03-25" = "neg2")
P_S19 <- file.path(A3, "supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv")
P_KDT <- file.path(A3, "in_vitro_validation/knockdown_t_table.csv")
P_FIG <- file.path(A3, "in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv")
P_GLOB <- file.path(A3, "mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv")
P_ZDIR <- file.path(A5, "fcg05/networks")
P_T13 <- file.path(A5, "supplementary_tables/TableS13_selected_zonation_genes.csv")
P_PB <- "data/RNA/pseudobulk_csv/current_fcg_zonation/counts_part001.csv"
P_SHARED <- file.path(A3, "knockdown_shared_response/FigureS10A_april_knockdown_summary.csv")
P_S20A <- file.path(A3, "supplementary_tables/TableS20a_csb334_Cers6_Elovl3_Elovl6_Scd1_Sgms1_knockdowns_limma_vs_Neg2.csv")
P_S20B <- file.path(A3, "supplementary_tables/TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv")
P_WF35 <- "results/revision_controls/task01_knockdown_cross_scoring/scores_5x5_design.csv"
P_RNA <- c("2025-03-19" = "data/RNA/primary_hepatocytes/20250319transfections/merged_counts_matrix_20250319transfections_with_gene_symbols.csv",
           "2025-03-25" = "data/RNA/primary_hepatocytes/20250325transfections/merged_counts_matrix_20250325transfections_with_gene_symbols.csv")
P_MET <- c("2025-03-19" = "data/RNA/primary_hepatocytes/20250319transfections/metadata.csv",
           "2025-03-25" = "data/RNA/primary_hepatocytes/20250325transfections/metadata.csv")

CONTEXT <- c("Ovaries pericentral" = "ova_central", "Ovaries periportal" = "Ovaries_portal",
             "Testes pericentral" = "testes_central", "Testes periportal" = "testes_portal")
INTERFERON <- c("Ifit1", "Ifit3", "Isg15", "Irf7", "Oasl1", "Rsad2")
# Which network each round's candidates were picked from (stated, see 2).
ROUND_NETWORK <- c("2025-03-19" = "global", "2025-03-25" = "zonal")
APRIL_NETWORK <- c(Cyp2b9 = "global", Cyp2c38 = "global", Cyp2d9 = "global",
                   Mtmr11 = "zonal", Sult3a1 = "zonal")

inventory <- list()
need <- function(path, what) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, used_for = what, bytes = file.info(path)$size, stringsAsFactors = FALSE)
  path
}
for (r in names(P_LIP)) need(P_LIP[[r]], paste("round-1 lipidomics,", r))
for (r in names(P_RNA)) need(P_RNA[[r]], paste("round-1 RNA-seq counts,", r))
for (r in names(P_MET)) need(P_MET[[r]], paste("round-1 sample sheet,", r))
need(P_S19, "Table S19: control-well CPM and knockdown efficiency, every arm")
need(P_KDT, "tracked round-2 lipid t-table")
need(P_FIG, "tracked Figure 4F / 3F matched-lipid ULM, for reproduction")
need(P_GLOB, "global (Figure 4) gene-lipid network")
need(P_T13, "the sex-polarised zonation-biased genes and their contexts")
need(P_PB, "FCG hepatocyte zonal pseudobulk counts, for in vivo CPM")
need(P_SHARED, "tracked round-2 and CSB336 off-target burden")
need(P_S20A, "CSB334 genome-wide limma vs Neg2, for the off-target burden of the enzyme cohort")
need(P_S20B, "CSB336 genome-wide limma vs Neg2, for the off-target burden of the enzyme cohort")
need(P_WF35, "Workflow 35 design scores, for reproduction")
for (ctx in CONTEXT) need(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)), "zonal network")

stats_rows <- list()
record <- function(part, quantity, value, detail = NA_character_) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, value = value, detail = detail, stringsAsFactors = FALSE)
  invisible(NULL)
}
w <- function(d, name) utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
cap <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))

source("scripts/core/cyp2c38_reference.R", local = TRUE)   # wp1_canonical_lipid
source("scripts/core/validation_fig3fg.R", local = TRUE)   # fig3fg_matched_ulm

# ----------------------------------------------------------- 1. the networks
t13 <- utils::read.csv(P_T13)
gene_context <- stats::setNames(unname(CONTEXT[t13$category]), t13$gene)
sif_global <- utils::read.csv(P_GLOB)
names(sif_global) <- c("source", "target", "mor")
contexts <- unique(stats::na.omit(gene_context))
zonal_sifs <- stats::setNames(lapply(contexts, function(ctx) {
  s <- utils::read.csv(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx)))
  names(s) <- c("source", "target", "mor"); s
}), contexts)

#' The network a gene's lipid set is taken from, and the set itself.
design_network <- function(gene, which) {
  if (identical(which, "zonal")) {
    ctx <- unname(gene_context[gene])
    if (length(ctx) != 1L || is.na(ctx)) return(list(net = NULL, label = NA_character_))
    s <- zonal_sifs[[ctx]]
    s <- s[s$source == gene & grepl("[(]", s$target), ]
    if (!nrow(s)) return(list(net = NULL, label = NA_character_))
    return(list(net = s, label = paste0("zonal, ", ctx, " (Figure 6)")))
  }
  s <- sif_global[sif_global$source == gene & grepl("[(]", sif_global$target), ]
  if (!nrow(s)) return(list(net = NULL, label = NA_character_))
  list(net = s, label = "global (Figure 4)")
}
#' Whole-matrix ULM: the decoupleR convention Table S9 reports, in which every
#' measured lipid enters the fit and those outside the gene's set carry weight 0.
whole_matrix_ulm <- function(net, readout) {
  edges <- net[net$target %in% names(readout), ]
  if (nrow(edges) < 2L) return(c(score = NA_real_, p = NA_real_))
  mat <- matrix(readout, ncol = 1L, dimnames = list(names(readout), "x"))
  u <- decoupleR::run_ulm(mat, edges, .source = "source", .target = "target",
                          .mor = "mor", minsize = 2L)
  c(score = u$score[[1L]], p = u$p_value[[1L]])
}

# -------------------------------------------- 2. round-1 lipid limma fits
read_lipids <- function(path, control) {
  raw <- lipid_crosswalk_wide(sub("_merged\\.csv$", "", basename(path)))  # historical column order
  names(raw)[1L] <- "metabolite_name"
  values <- as.matrix(raw[, -1L, drop = FALSE])
  storage.mode(values) <- "double"
  stopifnot(all(is.finite(values)), all(values > 0))
  lipid <- wp1_canonical_lipid(raw$metabolite_name)  # unchanged: crosswalk names are canonical
  condition <- sub("_rep[0-9]+$", "", colnames(values))
  replicate <- sub("^.*_rep", "", colnames(values))
  stopifnot(control %in% condition, length(unique(replicate)) >= 2L)
  o <- order(lipid, -rowMeans(values))           # one row per canonical lipid
  keep <- sort(o[!duplicated(lipid[o])])
  values <- values[keep, , drop = FALSE]
  rownames(values) <- lipid[keep]
  list(y = log2(values), condition = condition, replicate = replicate, control = control)
}
fit_lipids <- function(d, round_label) {
  condition <- factor(d$condition, levels = c(d$control, setdiff(unique(d$condition), d$control)))
  block <- factor(d$replicate)
  design <- stats::model.matrix(~ 0 + condition + block)
  colnames(design)[seq_along(levels(condition))] <- make.names(levels(condition))
  arms <- setdiff(make.names(levels(condition)), make.names(d$control))
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(d$y, design),
    limma::makeContrasts(contrasts = paste0(arms, "-", make.names(d$control)), levels = design)))
  do.call(rbind, lapply(seq_along(arms), function(i) {
    tt <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(round = round_label, arm = arms[i], control = d$control, ID = rownames(d$y),
               logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t, P.Value = tt$P.Value,
               adj.P.Val = tt$adj.P.Val, stringsAsFactors = FALSE)
  }))
}
round1_fits <- do.call(rbind, lapply(names(P_LIP), function(r)
  fit_lipids(read_lipids(P_LIP[[r]], LIP_CONTROL[[r]]), r)))
LIPID1 <- unique(round1_fits$ID)
cat(sprintf("Round 1: %d canonical lipids, %d arms (%s)\n", length(LIPID1),
            length(unique(round1_fits$arm)), paste(unique(round1_fits$arm), collapse = ", ")))
record("round1_fit", "canonical lipids measured in round 1", length(LIPID1),
       sprintf("%d arms over two rounds; controls %s", length(unique(round1_fits$arm)),
               paste(LIP_CONTROL, collapse = " and ")))

# a t-table in the shape fig3fg_matched_ulm expects: ID plus one column per arm
t_table_round1 <- data.frame(ID = LIPID1, stringsAsFactors = FALSE)
for (a in unique(round1_fits$arm)) {
  s <- round1_fits[round1_fits$arm == a, ]
  t_table_round1[[a]] <- s$t[match(LIPID1, s$ID)]
}
stopifnot(!anyNA(t_table_round1))
t_table_round2 <- utils::read.csv(P_KDT, check.names = FALSE, stringsAsFactors = FALSE)

# -------------------------------------------------- 3. concordance per arm
score_arm <- function(t_table, gene, which, round_label) {
  dn <- design_network(gene, which)
  empty <- data.frame(round = round_label, gene = gene, network = NA_character_,
    n_set_lipids = NA_integer_, n_matched = NA_integer_, matched_ulm = NA_real_,
    matched_p = NA_real_, whole_matrix_ulm = NA_real_, whole_matrix_p = NA_real_,
    note = "the gene carries no lipid edges in the network its round was picked from",
    stringsAsFactors = FALSE)
  if (is.null(dn$net)) return(empty)
  matched <- try(fig3fg_matched_ulm(t_table, dn$net, gene, paste("Task 4", gene)), silent = TRUE)
  readout <- stats::setNames(t_table[[tolower(gene)]], t_table$ID)
  g <- whole_matrix_ulm(dn$net, readout)
  if (inherits(matched, "try-error")) {
    empty$network <- dn$label
    empty$n_set_lipids <- nrow(dn$net)
    empty$whole_matrix_ulm <- unname(g[["score"]])
    empty$whole_matrix_p <- unname(g[["p"]])
    empty$note <- "fewer than three of the gene's lipids were measured in this round"
    return(empty)
  }
  data.frame(round = round_label, gene = gene, network = dn$label,
    n_set_lipids = nrow(dn$net), n_matched = matched$n_matched_lipids,
    matched_ulm = matched$score, matched_p = matched$p_value,
    whole_matrix_ulm = unname(g[["score"]]), whole_matrix_p = unname(g[["p"]]),
    note = NA_character_, stringsAsFactors = FALSE)
}

concordance <- do.call(rbind, c(
  lapply(names(P_LIP), function(r) {
    arms <- setdiff(unique(round1_fits$arm[round1_fits$round == r]), c("luc", "neg2"))
    do.call(rbind, lapply(arms, function(a)
      score_arm(t_table_round1, cap(a), ROUND_NETWORK[[r]], r)))
  }),
  list(do.call(rbind, lapply(setdiff(names(t_table_round2), "ID"), function(a)
    score_arm(t_table_round2, cap(a), APRIL_NETWORK[[cap(a)]], "2025-04-23"))))))
cat("\nConcordance scores, matched-lipid ULM against each gene's own in vivo set:\n")
print(concordance[, c("round", "gene", "network", "n_matched", "matched_ulm", "matched_p",
                      "whole_matrix_ulm", "note")], row.names = FALSE, digits = 4)
for (i in seq_len(nrow(concordance))) {
  record("concordance", paste(concordance$round[i], concordance$gene[i],
                              "matched-lipid ULM"), concordance$matched_ulm[i],
         sprintf("n = %s matched lipids, p = %s, set from %s%s", concordance$n_matched[i],
                 format(concordance$matched_p[i], digits = 3), concordance$network[i],
                 if (is.na(concordance$note[i])) "" else paste0("; ", concordance$note[i])))
}

# reproduction: the two tracked matched-lipid panel values and the Workflow 35
# whole-matrix design diagonal must come back from this code unchanged
fig <- utils::read.csv(P_FIG)
wf35 <- utils::read.csv(P_WF35, check.names = FALSE)
wf35 <- wf35[wf35$quantity == "ULM score", ]
diag35 <- vapply(wf35$knockdown, function(g) as.numeric(wf35[[g]][wf35$knockdown == g]), numeric(1L))
r2 <- concordance[concordance$round == "2025-04-23", ]
repro <- rbind(
  data.frame(quantity = paste0("matched-lipid ULM, ", fig$gene), tracked = fig$ULM_score,
             recomputed = r2$matched_ulm[match(fig$gene, r2$gene)], stringsAsFactors = FALSE),
  data.frame(quantity = paste0("whole-matrix ULM, ", names(diag35)), tracked = unname(diag35),
             recomputed = r2$whole_matrix_ulm[match(names(diag35), r2$gene)],
             stringsAsFactors = FALSE))
repro$abs_difference <- abs(repro$tracked - repro$recomputed)
cat("\nReproduction of the tracked round-2 scores:\n"); print(repro, row.names = FALSE, digits = 4)
if (!all(is.finite(repro$abs_difference)) || max(repro$abs_difference) > 1e-8) {
  stop("Task 4 does not reproduce the tracked round-2 ULM scores; max |difference| = ",
       format(max(repro$abs_difference, na.rm = TRUE)))
}
record("reproduction", "max |difference| against the tracked round-2 ULM scores",
       max(repro$abs_difference), sprintf("%d values compared", nrow(repro)))

# the letter quotes round-1 figures: report the comparison, do not reconcile it
LETTER_ROUND1 <- c(Sult3a1 = -3.45, Mtmr11 = -2.93, Cyp2c38 = -2.89, Abcb1a = 4.42)
r1 <- concordance[concordance$round != "2025-04-23", ]
k <- match(names(LETTER_ROUND1), r1$gene)
cmp <- data.frame(gene = names(LETTER_ROUND1), letter_value = unname(LETTER_ROUND1),
                  matched_ulm = r1$matched_ulm[k], whole_matrix_ulm = r1$whole_matrix_ulm[k],
                  network = r1$network[k], note = r1$note[k], stringsAsFactors = FALSE)
cat("\nThe round-1 values quoted in the reviewer letter, beside these:\n")
print(cmp, row.names = FALSE, digits = 4)
for (i in seq_len(nrow(cmp))) {
  record("round1_letter_check", paste0(cmp$gene[i], ", value quoted in the letter"),
         cmp$letter_value[i], sprintf("recomputed matched %s, whole-matrix %s",
           format(cmp$matched_ulm[i], digits = 4), format(cmp$whole_matrix_ulm[i], digits = 4)))
}

# ------------------------------------------- 4. (a) culture versus in vivo CPM
s19 <- utils::read.csv(P_S19, check.names = FALSE, stringsAsFactors = FALSE)
pb <- utils::read.csv(P_PB, check.names = FALSE, stringsAsFactors = FALSE)
pbm <- as.matrix(pb[, -1L, drop = FALSE]); rownames(pbm) <- pb[[1L]]
invivo <- rowMeans(t(t(pbm) / colSums(pbm)) * 1e6)
cat(sprintf("\nIn vivo hepatocyte pseudobulks: %d genes x %d pseudobulks\n", nrow(pbm), ncol(pbm)))

arm_table <- data.frame(round = s19$round, sirna = s19$sirna, gene = s19$gene,
  control_cpm = s19$control_cpm, frac_remaining = s19$frac_remaining,
  efficiency_status = s19$status, stringsAsFactors = FALSE)
arm_table$in_vivo_hepatocyte_cpm <- unname(invivo[arm_table$gene])
m <- match(paste(arm_table$round, arm_table$gene), paste(concordance$round, concordance$gene))
arm_table$concordance_network <- concordance$network[m]
arm_table$concordance_n_matched <- concordance$n_matched[m]
arm_table$concordance_ulm <- concordance$matched_ulm[m]
arm_table$concordance_p <- concordance$matched_p[m]
arm_table$concordance_note <- concordance$note[m]
arm_table$scored <- !is.na(arm_table$concordance_ulm)
arm_table$network_round <- arm_table$round %in% c(names(P_LIP), "2025-04-23")

# ------------------------------------------------------ 5. (b) gate and hits
arm_table$interpretable <- arm_table$control_cpm >= GATE_CPM
arm_table$is_hit <- arm_table$scored & arm_table$concordance_ulm < 0 & arm_table$concordance_p < .05
sel <- arm_table$network_round & arm_table$scored
gate_summary <- do.call(rbind, lapply(list(
  list("all scored arms of the network-validation rounds", sel),
  list(sprintf("interpretable only (control CPM >= %g)", GATE_CPM), sel & arm_table$interpretable),
  list(sprintf("excluded by the %g CPM gate", GATE_CPM), sel & !arm_table$interpretable),
  list("sensitivity: the manuscript's own 0.1 CPM threshold", sel & arm_table$control_cpm >= 0.1)),
  function(x) data.frame(set = x[[1L]], n_arms = sum(x[[2L]]),
    n_hits = sum(arm_table$is_hit[x[[2L]]]),
    hit_rate = sum(arm_table$is_hit[x[[2L]]]) / max(sum(x[[2L]]), 1L), stringsAsFactors = FALSE)))
cat("\n(b) hit rate before and after the gate:\n"); print(gate_summary, row.names = FALSE, digits = 3)
cat("\nArms of the network-validation rounds the gate excludes:\n")
print(arm_table[arm_table$network_round & !arm_table$interpretable,
  c("round", "gene", "control_cpm", "concordance_ulm", "concordance_p", "is_hit")],
  row.names = FALSE, digits = 4)
cat("\nArms of the network-validation rounds that cannot be scored:\n")
print(arm_table[arm_table$network_round & !arm_table$scored,
  c("round", "gene", "control_cpm", "concordance_note")], row.names = FALSE, digits = 4)
for (i in seq_len(nrow(gate_summary))) {
  record("b_gate", gate_summary$set[i], gate_summary$hit_rate[i],
         sprintf("%d hits of %d arms", gate_summary$n_hits[i], gate_summary$n_arms[i]))
}

# --------------------------------------- 6. (c) expression versus concordance
spear <- do.call(rbind, lapply(list(
  list("round 1 only", arm_table$round %in% names(P_LIP) & arm_table$scored),
  list("every scored arm", sel)), function(x) {
    d <- arm_table[x[[2L]], ]
    if (nrow(d) < 4L) return(NULL)
    ct <- suppressWarnings(stats::cor.test(d$control_cpm, d$concordance_ulm, method = "spearman"))
    data.frame(set = x[[1L]], n_arms = nrow(d), spearman_rho = unname(ct$estimate),
               p_value = ct$p.value, stringsAsFactors = FALSE)
  }))
cat("\n(c) Spearman, control-well CPM against concordance score:\n")
print(spear, row.names = FALSE, digits = 4)
for (i in seq_len(nrow(spear))) {
  record("c_expression_vs_concordance", spear$set[i], spear$spearman_rho[i],
         sprintf("n = %d arms, p = %s", spear$n_arms[i], format(spear$p_value[i], digits = 3)))
}

# ----------------------------------------------------- 7. (d) off-target burden
read_counts <- function(count_path, metadata_path) {
  input <- utils::read.csv(count_path, check.names = FALSE, row.names = 1L,
                           stringsAsFactors = FALSE)
  sheet <- utils::read.csv(metadata_path, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  counts <- as.matrix(input)
  stopifnot(setequal(colnames(counts), sheet$sample))
  list(counts = counts[, sheet$sample, drop = FALSE], target = sheet$target)
}
burden_for_round <- function(round_label, control = "neg2", not_a_knockdown = "luc") {
  d <- read_counts(P_RNA[[round_label]], P_MET[[round_label]])
  condition <- factor(d$target, levels = c(control, setdiff(unique(d$target), control)))
  block <- factor(stats::ave(seq_along(condition), condition, FUN = seq_along))
  design <- stats::model.matrix(~ 0 + condition + block)
  colnames(design)[seq_along(levels(condition))] <- make.names(levels(condition))
  dge <- edgeR::DGEList(counts = d$counts)
  keep <- edgeR::filterByExpr(dge, design = design)
  dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  v <- limma::voom(dge, design, adaptive.span = FALSE)
  arms <- setdiff(make.names(levels(condition)), make.names(control))
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design),
    limma::makeContrasts(contrasts = paste0(arms, "-", make.names(control)), levels = design)))
  tabs <- stats::setNames(lapply(seq_along(arms), function(i)
    limma::topTable(fit, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")), arms)
  L <- vapply(tabs, function(t) t$logFC, numeric(nrow(v)))
  rownames(L) <- rownames(v)
  shared <- rowMeans(L[, setdiff(arms, not_a_knockdown), drop = FALSE])
  ifn <- rownames(L) %in% INTERFERON
  do.call(rbind, lapply(arms, function(a) data.frame(
    round = round_label, gene = cap(a), genes_tested = nrow(L),
    genes_fdr_05 = sum(tabs[[a]]$adj.P.Val < .05),
    r_with_shared_component = stats::cor(L[, a], shared),
    interferon_median_log2FC = if (any(ifn)) stats::median(L[ifn, a]) else NA_real_,
    interferon_genes_measured = sum(ifn),
    target_specific_genes = sum(tabs[[a]]$adj.P.Val < .05 & abs(L[, a] - shared) > 1),
    source = if (identical(a, not_a_knockdown))
      "computed here; a second non-targeting control, kept out of the shared component"
      else "computed here (the tracked analysis never covered round 1)",
    stringsAsFactors = FALSE)))
}
#' The same burden definition applied to a tracked limma-versus-Neg2 table.
#' The two later enzyme cohorts (CSB334, CSB336) are already fitted and shipped
#' as Tables S20a and S20b, so they are not refitted here; only the shared
#' component is removed, exactly as for the three transfections above. Keyed on
#' gene_id, which is unique; gene_name is not, and keying on it silently drops
#' arms.
burden_from_limma_table <- function(path, round_label) {
  d <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  d <- d[is.finite(d$logFC), ]
  stopifnot(!anyDuplicated(paste(d$contrast, d$gene_id)))
  arms <- sort(unique(d$contrast))
  ids <- Reduce(intersect, split(d$gene_id, d$contrast))
  L <- vapply(arms, function(a) {
    s <- d[d$contrast == a, ]; s$logFC[match(ids, s$gene_id)] }, numeric(length(ids)))
  rownames(L) <- ids
  symbol <- d$gene_name[match(ids, d$gene_id)]
  shared <- rowMeans(L)
  ifn <- symbol %in% INTERFERON
  do.call(rbind, lapply(arms, function(a) {
    s <- d[d$contrast == a, ]
    fdr <- s$adj.P.Val[match(ids, s$gene_id)]
    sig <- !is.na(fdr) & fdr < .05
    data.frame(round = round_label, gene = a, genes_tested = length(ids),
      genes_fdr_05 = sum(sig),
      r_with_shared_component = stats::cor(L[, a], shared),
      interferon_median_log2FC = if (any(ifn)) stats::median(L[ifn, a]) else NA_real_,
      interferon_genes_measured = sum(ifn),
      target_specific_genes = sum(sig & abs(L[, a] - shared) > 1),
      source = paste("computed here from the tracked limma table;",
                     "every arm of the cohort is a knockdown, so the shared",
                     "component is the mean over all of them"),
      stringsAsFactors = FALSE)
  }))
}

shared_tracked <- utils::read.csv(P_SHARED, stringsAsFactors = FALSE)
burden <- rbind(
  do.call(rbind, lapply(names(P_RNA), burden_for_round)),
  data.frame(round = "2025-04-23", gene = shared_tracked$knockdown,
    genes_tested = shared_tracked$genes_tested, genes_fdr_05 = shared_tracked$genes_fdr_05,
    r_with_shared_component = shared_tracked$r_with_shared_component,
    interferon_median_log2FC = shared_tracked$interferon_median_log2FC,
    interferon_genes_measured = lengths(strsplit(shared_tracked$interferon_genes, ";")),
    target_specific_genes = shared_tracked$target_specific_genes,
    source = "tracked FigureS10A_april_knockdown_summary.csv", stringsAsFactors = FALSE),
  burden_from_limma_table(P_S20A, "CSB334 (2026-10)"),
  burden_from_limma_table(P_S20B, "CSB336 (2026-11)"))
cat("\n(d) off-target burden, every arm with RNA-seq:\n")
print(burden[, c("round", "gene", "genes_tested", "genes_fdr_05", "r_with_shared_component",
                 "interferon_median_log2FC", "target_specific_genes")],
      row.names = FALSE, digits = 3)
for (i in seq_len(nrow(burden))) {
  record("d_off_target_burden", paste(burden$round[i], burden$gene[i], "target-specific genes"),
         burden$target_specific_genes[i],
         sprintf("%d of %d significant at FDR<0.05; r with the shared component %.3f; interferon median log2FC %.2f",
                 burden$genes_fdr_05[i], burden$genes_tested[i],
                 burden$r_with_shared_component[i], burden$interferon_median_log2FC[i]))
}
bm <- match(paste(arm_table$round, arm_table$gene), paste(burden$round, burden$gene))
# An arm that depleted another gene than its label names is listed under the label.
bm <- ifelse(is.na(bm), match(paste(arm_table$round, arm_table$sirna), paste(burden$round, burden$gene)), bm)
for (col in c("genes_fdr_05", "r_with_shared_component", "interferon_median_log2FC",
              "target_specific_genes")) arm_table[[col]] <- burden[[col]][bm]

# ------------------------------------------------------------------ 8. figure
msp <- function(size = 7) {
  ggplot2::theme_classic(base_size = size, base_family = "Arial") +
    ggplot2::theme(axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      legend.key.size = grid::unit(3, "mm"),
      plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"),
      plot.title = ggplot2::element_text(size = size, face = "plain"))
}
pd <- arm_table[arm_table$scored, ]
pd$x <- pd$control_cpm + 0.01     # a pseudocount so the zero-CPM arms are drawn
p <- ggplot2::ggplot(pd, ggplot2::aes(x, concordance_ulm)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = .25) +
  ggplot2::geom_vline(xintercept = GATE_CPM, linetype = "dashed", colour = "#B2182B",
                      linewidth = .35) +
  ggplot2::geom_point(ggplot2::aes(shape = is_hit, colour = round), size = 1.8) +
  ggrepel::geom_text_repel(ggplot2::aes(label = gene), size = 2, max.overlaps = Inf,
                           seed = 19, min.segment.length = 0, segment.size = .2) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "hit") +
  ggplot2::labs(x = "Control-well CPM in culture (log scale, +0.01)",
    y = "Concordance: matched-lipid ULM against the gene's own set", colour = NULL,
    title = sprintf("Task 4: the %g CPM interpretability gate applied to every arm", GATE_CPM)) +
  msp(7)
ggplot2::ggsave(file.path(OUT, "Task4_gate.pdf"), p, width = 140, height = 90,
                units = "mm", device = grDevices::cairo_pdf)

# ------------------------------------------------------------------ 9. outputs
w(do.call(rbind, inventory), "input_inventory.csv")
w(repro, "reproduction_check.csv")
w(round1_fits, "round1_lipid_fits.csv")
w(concordance, "concordance_scores.csv")
w(cmp, "round1_versus_letter.csv")
w(arm_table, "arm_table.csv")
w(gate_summary, "gate_summary.csv")
w(spear, "expression_versus_concordance.csv")
w(arm_table[, c("round", "sirna", "gene", "control_cpm", "in_vivo_hepatocyte_cpm",
                "frac_remaining", "efficiency_status", "interpretable")],
  "expression_comparison.csv")
w(burden, "off_target_burden.csv")
w(do.call(rbind, stats_rows), "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("\nWrote Task 4 outputs to ", OUT, "\n", sep = "")
