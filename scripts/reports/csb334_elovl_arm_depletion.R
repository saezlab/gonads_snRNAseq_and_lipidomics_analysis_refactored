#!/usr/bin/env Rscript
# What did the CSB334 siRNA ordered against Elovl3 deplete?
#
# Elovl3 is not expressed in cultured primary hepatocytes (Neg2 mean CPM < 0.1,
# asserted below and recorded in this script's own elovl_arm_depletion.csv), so the
# siRNA ordered against it has no on-target effect. The
# matched RNA-seq shows that it depletes Elovl1 instead, as deeply as the
# intended knockdowns deplete their targets, and the manuscript (Methods,
# enzyme-knockdown lipidomics) and reviewer response therefore report this arm
# as an Elovl1 knockdown, and so do Table S19 and Figure S10B, which report this
# arm's depletion of Elovl1. Sample and contrast labels keep the name of the siRNA
# as ordered ("Elovl3"), which is what the `sirna` column of Table S19 holds.
#
# Statistic quoted in the Methods ("reduced Elovl1 to 25% of control (log2 fold
# change -1.98, paired p = 1.4 x 10^-5 across the four replicate sets)"):
# library-size log2(CPM + 1), each arm paired with the Neg2 well of the same
# replicate set (wells 1-6, 7-12, 13-18, 19-24), two-sided paired t-test.
# TMM log-CPM and the blocked limma-voom fit (Table S20a) are reported alongside.
#
# Run from the repository root:
#   Rscript scripts/reports/csb334_elovl_arm_depletion.R
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))

COUNTS <- "data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv"
S19A <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20a_csb334_Cers6_Elovl3_Elovl6_Scd1_Sgms1_knockdowns_limma_vs_Neg2.csv"
OUT <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/elovl_arm"
ARMS <- c("Elovl3", "Cers6", "Elovl6", "Scd1", "Sgms1")
GENES <- c("Elovl1", "Elovl3", "Elovl6", "Elovl7", "Cers6", "Scd1", "Sgms1")

labels <- trimws(strsplit(readLines(COUNTS, n = 1L), "\t")[[1]][-(1:2)])
x <- utils::read.delim(COUNTS, skip = 1L, check.names = FALSE)
counts <- as.matrix(x[, -(1:2)])
rownames(counts) <- make.unique(x[[2]])
replicate_set <- rep(1:4, each = 6L)
stopifnot(length(labels) == 24L, identical(labels[1:6], c("Neg2", "Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1")),
  all(vapply(split(labels, replicate_set), identical, logical(1), labels[1:6])), all(GENES %in% rownames(counts)),
  TRUE)

cpm <- t(t(counts) / colSums(counts)) * 1e6
stopifnot(mean(cpm["Elovl3", labels == "Neg2"]) < 0.1)  # not expressed
log_cpm1 <- log2(cpm + 1)
tmm <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE, prior.count = 1)
s20a <- utils::read.csv(S19A)

rows <- list()
for (arm in ARMS) for (gene in GENES) {
  treated <- labels == arm; control <- labels == "Neg2"
  stopifnot(identical(replicate_set[treated], 1:4), identical(replicate_set[control], 1:4))
  d_lib <- log_cpm1[gene, treated] - log_cpm1[gene, control]
  d_tmm <- tmm[gene, treated] - tmm[gene, control]
  fit <- s20a[s20a$contrast == arm & s20a$control == "Neg2" & s20a$gene_name == gene, ]
  stopifnot(nrow(fit) <= 1L)
  rows[[length(rows) + 1L]] <- data.frame(
    sirna_as_ordered = arm, reported_as = if (arm == "Elovl3") "Elovl1 knockdown" else paste(arm, "knockdown"),
    gene = gene, neg2_mean_cpm = mean(cpm[gene, control]), arm_mean_cpm = mean(cpm[gene, treated]),
    fraction_remaining = if (gene == "Elovl3") NA_real_ else 2^mean(d_lib),
    paired_log2FC_libsize_log2cpm1 = mean(d_lib),
    paired_p_libsize_log2cpm1 = if (all(d_lib == 0)) NA_real_ else stats::t.test(d_lib)$p.value,
    paired_log2FC_tmm = mean(d_tmm), paired_p_tmm = if (all(d_tmm == 0)) NA_real_ else stats::t.test(d_tmm)$p.value,
    tableS20a_logFC = if (nrow(fit)) fit$logFC else NA_real_, tableS20a_adj_p = if (nrow(fit)) fit$adj.P.Val else NA_real_)
}
result <- do.call(rbind, rows)

elovl1 <- result[result$sirna_as_ordered == "Elovl3" & result$gene == "Elovl1", ]
stopifnot(round(elovl1$fraction_remaining, 2) == 0.25, round(elovl1$paired_log2FC_libsize_log2cpm1, 2) == -1.98,
  signif(elovl1$paired_p_libsize_log2cpm1, 2) == 1.4e-5)
# The Elovl1 depletion is as deep as each intended knockdown of its own target.
own <- result[result$gene == result$sirna_as_ordered & result$sirna_as_ordered != "Elovl3", ]
message(sprintf("Elovl3-ordered siRNA: Elovl1 at %.1f%% of Neg2 (log2FC %.3f, paired p = %.2g); intended knockdowns: %s",
  100 * elovl1$fraction_remaining, elovl1$paired_log2FC_libsize_log2cpm1, elovl1$paired_p_libsize_log2cpm1,
  paste(sprintf("%s %.1f%%", own$gene, 100 * own$fraction_remaining), collapse = ", ")))

dir.create(file.path(OUT, "tables"), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(result, file.path(OUT, "tables/elovl_arm_depletion.csv"), row.names = FALSE)
utils::write.csv(data.frame(path = c(COUNTS, S19A),
  sha256 = vapply(c(COUNTS, S19A), digest::digest, character(1L), file = TRUE, algo = "sha256")),
  file.path(OUT, "input_provenance.csv"), row.names = FALSE)
message("Wrote ", file.path(OUT, "tables/elovl_arm_depletion.csv"))
