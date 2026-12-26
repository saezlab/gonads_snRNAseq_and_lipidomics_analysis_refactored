#!/usr/bin/env Rscript
# CSB336 (Exp4) knockdown lipidomics: lipid outcomes per arm, both ion modes MERGED.
#
# Fills the "The lipid outcomes of these knockdowns were XYZ (Figure S17B)" placeholder in
# the COSMOS paragraph.
#
# The two ion modes are merged and deduplicated, NOT fitted separately (James, 21 December
# 2026: "for every lipidomics dataset in the paper, you should be merging positive and
# negative mode, and taking only the duplicate with the higher QC score in case of
# duplicates - so we dont double count"). This is the convention the rest of the paper
# already uses: ekd_merge() in scripts/core/validation_enzyme_kd.R does it for CSB334, and
# the Methods describe the CSB334 fit over "the 758 lipid species retained after merging
# ion modes as for the in vivo data". This script now calls that same function, so CSB336
# and CSB334 are merged by identical code rather than by two descriptions of one rule.
#
# Since 22 Dec 2026 (task 28/30, option 1) ekd_merge() reads the Workflow 49 table, where the
# modes are already merged and deduplicated paper-wide (same annotation, or same formula
# co-eluting; values from the most intense QC ion; internal standards, isotope-labelled
# features and non-lipids removed), names lipids through the Workflow 50 crosswalk and drops
# the repository-excluded classes and acyl-sphingolipid ontologies.
#
# For CSB336 that takes 1,295 delivered features (757 positive, 538 negative) to the 851
# rows of its Workflow 49 table and, after the 48 of excluded classes, to 803 lipids. An
# unmerged, per-mode fit would have counted a lipid seen in both modes twice.
#
# Design: 24 wells, six arms in four blocks of six
# (data/metabolomics/enzyme_kd_csb336_exp4_20261119/raw/samples_csb336.csv). Arms: Control, Cebpb, Rxra (the two transcription-factor designs of
# the COSMOS network), Pla2g4a, Pld1 and Pld1+Pld2 (the phospholipase designs).
#
# Fit follows ekd_fit(): log2 of the TIC-normalised merged table, limma with the replicate
# block as a fixed effect, each arm contrasted against Control, BH across lipids within
# each contrast; the unblocked fit is reported as a sensitivity.
#
# Usage: Rscript scripts/reports/csb336_lipidomics_fit.R [output_dir]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages({ library(limma) })
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/cyp2c38_reference.R")        # wp1_canonical_lipid
source("scripts/core/validation_enzyme_kd.R")     # ekd_read_mode, ekd_merge, lipid_classes

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/tf_knockdown_csb336"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

DELIVERY <- "data/metabolomics/enzyme_kd_csb336_exp4_20261119/raw"
# Fixed by the revised 21 December 2026 delivery; a different input fails loudly, as for
# CSB334. qc is named by mode because this delivery is not balanced: 9 QC injections in
# positive mode, 7 in negative.
# kept 799 -> 803 on 24 December 2026, for the reason given in validation_enzyme_kd.R:
# the CSB336 Workflow 49 table carries 851 rows instead of 847 once BMP is no longer
# merged into the PG of the same formula and isomeric pairs no longer set the shift.
CSB336_EXPECTED <- list(rows = c(neg = 538L, pos = 757L), kept = 803L, qc = c(neg = 7L, pos = 9L),
  experiment = "enzyme_kd_csb336_exp4_20261119")

samples <- utils::read.csv(file.path("data/metabolomics/enzyme_kd_csb336_exp4_20261119/raw", "samples_csb336.csv"),
  stringsAsFactors = FALSE)
stopifnot(nrow(samples) == 24L)
paths <- stats::setNames(file.path(DELIVERY, c("neg", "pos"),
  "Normalized_TIC/Normalized-TIC_curated_TIC.txt"), c("neg", "pos"))
stopifnot(all(file.exists(paths)))

ARMS <- c("Control", "Cebpb", "Rxra", "Pla2g4a", "Pld1", "Pld1_Pld2")
stopifnot(setequal(samples$sirna, ARMS), all(table(samples$sirna, samples$replicate_block) == 1L))

merged <- ekd_merge(paths, samples, CSB336_EXPECTED)
y <- merged$y
cat(sprintf("CSB336 intake: %d lipids x %d wells; %s\n", nrow(y), ncol(y),
  paste(names(table(merged$ledger$fate)), table(merged$ledger$fate), sep = " ", collapse = ", ")))
utils::write.csv(merged$ledger, file.path(out_dir, "csb336_feature_ledger.csv"), row.names = FALSE, na = "")

# Which mode each kept lipid came from, and the QC that decided it. Carried onto every
# effect row so a reader can see that a lipid is one measurement, not two.
kept <- merged$ledger[merged$ledger$fate == "kept", ]
annot <- kept[match(rownames(y), kept$canonical_lipid),
  c("canonical_lipid", "metabolite_name", "ontology", "ion_mode", "adduct", "avg_qc", "qc_cv_percent")]
stopifnot(identical(annot$canonical_lipid, rownames(y)))
cat(sprintf("kept by mode: %s; median QC CV %.1f%%\n",
  paste(names(table(annot$ion_mode)), table(annot$ion_mode), sep = " ", collapse = ", "),
  median(annot$qc_cv_percent)))

# --- fit --------------------------------------------------------------------------------
condition <- factor(samples$sirna, levels = ARMS)
block <- factor(samples$replicate_block)
contrasts <- paste0(ARMS[-1L], "-Control")
kd <- ARMS[-1L]
one <- function(design) {
  colnames(design)[seq_along(ARMS)] <- ARMS
  limma::eBayes(limma::contrasts.fit(limma::lmFit(y, design),
    limma::makeContrasts(contrasts = contrasts, levels = design)))
}
primary <- one(stats::model.matrix(~ 0 + condition + block))
unblocked <- one(stats::model.matrix(~ 0 + condition))

effects <- do.call(rbind, lapply(seq_along(contrasts), function(i) {
  a <- limma::topTable(primary, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
  b <- limma::topTable(unblocked, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
  j <- match(rownames(a), annot$canonical_lipid)
  data.frame(lipid = rownames(a), sirna = ARMS[i + 1L],
    contrast = paste(ARMS[i + 1L], "vs Control"), ion_mode = annot$ion_mode[j],
    lipid_class = harmonised_lipid_class(rownames(a)),
    logFC = a$logFC, AveExpr = a$AveExpr, t = a$t, P.Value = a$P.Value, adj.P.Val = a$adj.P.Val,
    t_unblocked = b$t, adj.P.Val_unblocked = b$adj.P.Val,
    qc_cv_percent = annot$qc_cv_percent[j], avg_qc = annot$avg_qc[j],
    stringsAsFactors = FALSE)
}))

# --- how much of each arm's response is its own? -------------------------------------------
# Every arm shifts hundreds of lipids in the same direction, which is the signature of the
# generic transfection response already documented for the April and round-2 duplexes
# (TASKS 20 Dec #15), not of five specific effects. Two measures are reported.
# 1. The shared axis: Spearman between arms' logFC, and the variance on PC1 across arms.
# 2. The specific component: each arm against the mean of the OTHER knockdown arms, which
#    cancels anything common to transfection. Counts from this contrast, not the counts
#    against Control, are what may be called arm-specific.
wide <- reshape(effects[, c("lipid", "sirna", "logFC")], idvar = "lipid",
                timevar = "sirna", direction = "wide")
rownames(wide) <- wide$lipid
wide <- as.matrix(wide[, -1L, drop = FALSE])
colnames(wide) <- sub("^logFC\\.", "", colnames(wide))
shared_rho <- cor(wide, method = "spearman")
pc <- prcomp(t(scale(wide, scale = FALSE)))
pc_var <- 100 * pc$sdev^2 / sum(pc$sdev^2)
cat(sprintf("shared axis: median inter-arm rho %.2f (range %.2f-%.2f), PC1 %.1f%% of variance\n",
            median(shared_rho[upper.tri(shared_rho)]), min(shared_rho[upper.tri(shared_rho)]),
            max(shared_rho[upper.tri(shared_rho)]), pc_var[1]))
write.csv(data.frame(shared_rho, check.names = FALSE),
          file.path(out_dir, "csb336_interarm_spearman.csv"))

design_sp <- stats::model.matrix(~ 0 + condition + block)
colnames(design_sp)[seq_along(ARMS)] <- ARMS
spec_contrasts <- vapply(kd, function(g)
  sprintf("%s - (%s)/%d", g, paste(setdiff(kd, g), collapse = " + "), length(kd) - 1L), "")
spec <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, design_sp),
  limma::makeContrasts(contrasts = spec_contrasts, levels = design_sp)))
specific <- do.call(rbind, lapply(seq_along(kd), function(i) {
  a <- limma::topTable(spec, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
  data.frame(lipid = rownames(a), sirna = kd[i], logFC_vs_other_kd = a$logFC,
             adj.P.Val_vs_other_kd = a$adj.P.Val, stringsAsFactors = FALSE)
}))
write.csv(specific[order(specific$sirna, specific$adj.P.Val_vs_other_kd), ],
          file.path(out_dir, "csb336_arm_specific_effects.csv"), row.names = FALSE)

summary_df <- do.call(rbind, lapply(kd, function(g) {
  e <- effects[effects$sirna == g, ]
  sp <- specific[specific$sirna == g, ]
  sig <- e[e$adj.P.Val < 0.05, ]
  data.frame(sirna = g, n_tested = nrow(e), n_sig = nrow(sig),
    n_sig_up = sum(sig$logFC > 0), n_sig_down = sum(sig$logFC < 0),
    n_sig_unblocked = sum(e$adj.P.Val_unblocked < 0.05),
    n_specific_vs_other_kd = sum(sp$adj.P.Val_vs_other_kd < 0.05),
    min_adj_P = min(e$adj.P.Val), max_abs_logFC = max(abs(e$logFC)),
    top_lipid = e$lipid[which.min(e$adj.P.Val)],
    top_classes = paste(names(sort(table(sig$lipid_class), decreasing = TRUE))[1:2], collapse = ", "),
    stringsAsFactors = FALSE)
}))
print(summary_df, row.names = FALSE, digits = 3)

write.csv(effects[order(effects$sirna, effects$P.Value), ],
          file.path(out_dir, "csb336_lipid_effects.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "csb336_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("Wrote ", out_dir, "\n", sep = "")
