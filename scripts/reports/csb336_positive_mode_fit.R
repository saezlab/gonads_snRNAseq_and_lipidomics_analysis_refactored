# CSB336 (Exp4) knockdown lipidomics, positive mode only: lipid outcomes per arm.
#
# Fills the "The lipid outcomes of these knockdowns were XYZ (Figure S16A)" placeholder in the
# COSMOS paragraph as far as the delivered half allows. The negative-mode half has not been
# delivered, so every count here is positive mode only and must be reported as such: negative
# mode carries most of the phospholipid and all of the sulfo/phospho-serine coverage, so a null
# in an arm whose prediction is a phospholipid change is NOT evidence against that prediction.
#
# Design: 24 wells, six arms in four blocks of six (data/metabolomics/enzyme_knockdown/
# samples_csb336.csv). Arms: Control, Cebpb, Rxra (the two transcription-factor designs of the
# COSMOS network), Pla2g4a, Pld1 and Pld1+Pld2 (the phospholipase designs).
#
# Fit follows ekd_fit() in scripts/core/validation_enzyme_kd.R: log2 of the TIC-normalised
# curated table, limma with the replicate block as a fixed effect, each arm contrasted against
# Control, BH across lipids within each contrast; the unblocked fit is reported as a sensitivity.
#
# Usage: Rscript scripts/reports/csb336_positive_mode_fit.R [output_dir]

suppressPackageStartupMessages({ library(limma) })
source("scripts/core/lipid_classes.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/tf_knockdown_csb336"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

delivery <- "data/metabolomics/enzyme_knockdown/20261119_Lipidomics_Hepatocytes_Exp4"
tic <- file.path(delivery, "pos/Normalized_TIC/Normalized-TIC_curated_TIC.txt")
samples <- read.csv("data/metabolomics/enzyme_knockdown/samples_csb336.csv", stringsAsFactors = FALSE)
stopifnot(file.exists(tic), nrow(samples) == 24L)

ARMS <- c("Control", "Cebpb", "Rxra", "Pla2g4a", "Pld1", "Pld1_Pld2")
stopifnot(setequal(samples$sirna, ARMS), all(table(samples$sirna, samples$replicate_block) == 1L))

# --- read the curated export ------------------------------------------------------------
lines <- sub("\r$", "", readLines(tic, warn = FALSE))
stopifnot(grepl("^\t*Class\t", lines[1L]), startsWith(lines[5L], "Alignment ID\t"))
header <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
tab <- utils::read.delim(text = lines[-(1:4)], check.names = FALSE, quote = "",
  stringsAsFactors = FALSE, colClasses = c("Alignment ID" = "character"))
tab <- tab[nzchar(tab[["Metabolite name"]]), , drop = FALSE]
first <- match("MS/MS spectrum", names(tab)) + 1L
cols <- names(tab)[first:ncol(tab)]
cls <- header[first:length(header)]
qc <- cols[cls == "QC"]
stopifnot(all(samples$sample_id %in% cols), length(qc) > 0L)

# Drop internal standards and isotope-labelled features, as ekd_merge() does.
keep <- !grepl("^IS[[:space:]|_]|\\(d[0-9]+\\)|^Unknown|^w/o MS2", tab[["Metabolite name"]])
tab <- tab[keep, , drop = FALSE]

vals <- as.matrix(tab[c(samples$sample_id, qc)])
storage.mode(vals) <- "double"
stopifnot(all(is.finite(vals)), all(vals > 0))
qc_vals <- vals[, qc, drop = FALSE]
qc_cv <- 100 * apply(qc_vals, 1L, stats::sd) / rowMeans(qc_vals)

y <- log2(vals[, samples$sample_id, drop = FALSE])
rownames(y) <- make.unique(tab[["Metabolite name"]])
cat(sprintf("features %d, QC injections %d, median QC CV %.1f%%\n", nrow(y), length(qc), median(qc_cv)))

# --- fit --------------------------------------------------------------------------------
condition <- factor(samples$sirna, levels = ARMS)
block <- factor(samples$replicate_block)
contrasts <- paste0(ARMS[-1L], "-Control")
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
  data.frame(lipid = rownames(a), sirna = ARMS[i + 1L],
    contrast = paste(ARMS[i + 1L], "vs Control"), ion_mode = "pos",
    lipid_class = harmonised_lipid_class(rownames(a)),
    logFC = a$logFC, AveExpr = a$AveExpr, t = a$t, P.Value = a$P.Value, adj.P.Val = a$adj.P.Val,
    t_unblocked = b$t, adj.P.Val_unblocked = b$adj.P.Val, qc_cv_percent = qc_cv[match(rownames(a), rownames(y))],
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
cat(sprintf("shared axis: median inter-arm rho %.2f, PC1 %.1f%% of variance across arms\n",
            median(shared_rho[upper.tri(shared_rho)]), pc_var[1]))
write.csv(data.frame(shared_rho, check.names = FALSE),
          file.path(out_dir, "csb336_pos_interarm_spearman.csv"))

design_sp <- stats::model.matrix(~ 0 + condition + block)
colnames(design_sp)[seq_along(ARMS)] <- ARMS
kd <- ARMS[-1L]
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
          file.path(out_dir, "csb336_pos_arm_specific_effects.csv"), row.names = FALSE)

summary_df <- do.call(rbind, lapply(ARMS[-1L], function(g) {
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
          file.path(out_dir, "csb336_pos_lipid_effects.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "csb336_pos_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("Wrote ", out_dir, "\n", sep = "")
