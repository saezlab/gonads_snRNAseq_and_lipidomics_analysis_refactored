### Figure S22 panels ###
#
# MALDI-MS imaging and magnetically sorted pericentral/periportal hepatocytes.
#
# Sections in this file:
#   Data 1: sorted hepatocytes, metabolite sex bias within each compartment (S22C)
#   Data 2: sorted hepatocytes, sorting check on zonal metabolites (S22C)
#   Data 3: sorted hepatocytes, zonal marker gene expression, paired RNA-seq (S22C)
#   S22C:   sorting check (marker genes, FACS benchmark, zonal metabolites)
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S22A, S22B, S22D. (The positive-ion panel was dropped on 15 December 2026, and the former S22D-J are now S22C-I.)
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS22*.pdf, assembled into
# supp_figures/FigureS22.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.
#
# NOTE (the FigS22D_ file names below are NOT a reletter lag, 25 December 2026).
# Three sorts of name live in this file and only the first follows the published
# letters:
#   - panel ids in the prose above: current, S22C.
#   - fcgl_path("fcgl_paper/figure_source_data/FigS22D_*.csv"): a KEY into the
#     first column of fcgl_ported_paths.csv, which is the path the file had off
#     the repository before the 12 December import. Those keys are frozen by
#     design (docs/handoffs/2026-12-15_since_95c2d62.md), and they resolve to
#     results/current/04_*/sorted_fractions/source_data/FigS22C_*.csv - the very
#     files cohort_panels_sorted_rna.R and sorted_rnaseq_nuclei_crossval.R read.
#     Renaming a key here without its row in fcgl_ported_paths.csv would stop it
#     resolving and send the write off the repository.
#   - supp_figures/.build/panels/FigS22D_*.pdf: the legacy assembler's own
#     letters, which assemble_supp_figures.py deliberately keeps at their
#     pre-16-December values (FIGS[22] still lists a positive-mode C). Renaming
#     this one would leave the assembler's FigS22D_* glob empty.


### Fig. S22 - Data 1: sorted hepatocytes, metabolite sex bias within each compartment (S22C) ###
#
# Added 2026-12-01. Spatially (magnetically) sorted pericentral (PC) and
# periportal (PP) hepatocytes, 5 male (M1-M5) and 5 female (M6-M10) mice, both
# fractions from every mouse; bulk metabolomics, run 20261103 "Exp1". So far
# only the first of four data blocks: NEGATIVE-mode SMALL MOLECULES (95
# features, 17 internal standards, 8 pooled QCs, one batch).
# Scope: sex differences WITHIN each compartment only (male vs female PC; male
# vs female PP). PC and PP are not compared directly: the fractions differ
# technically (PC fractions carry 1.1-4.2x more endogenous signal than their PP
# pair while the internal standards are flat, i.e. unequal material).
# Normalisation: the facility's TIC and BMIS files do not remove loading
# differences, so the primary values are the RAW areas, log2, centred on each
# sample's median over the endogenous metabolites (internal standards removed).
# The facility TIC and BMIS values are fitted the same way as a sensitivity check.
# Model: per compartment, limma ~ sex on the 10 samples of that compartment
# (5 vs 5, unpaired), BH FDR within compartment.
# Writes figure_source_data/FigS22D_sorted_hepatocyte_metabolomics_sex.csv, i.e.
# the repository's sorted_fractions/source_data/FigS22C_sorted_hepatocyte_
# metabolomics_sex.csv. The FigS22D_ here is a path KEY, not a panel letter: see
# the note on the ported-path keys above.

## ---- locate this script's own directory ------------------------------------
## Replaces the dead absolute path /home/j083d/scripts/fcgl_paper (2026-12-08).
## Works under `Rscript file.R` and under run_on_cluster.sh; override with
## FCGL_FIGDIR=/path when sourcing interactively.
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", "")
if (!nzchar(FCGL_FIGDIR)) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  FCGL_FIGDIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
}
source(file.path(FCGL_FIGDIR, "fcgl_paths.R"))  # repository paths (2026-12-12)
## ---------------------------------------------------------------------------

library(limma)

dir_s22d <- "fcgl_paper/spatial_sorting_metabolomics/20261103_Metabolomics_Hepatocytes_Exp1_neg"  # old-path key; files resolved by fcgl_path()
files_s22d <- c(median_centred = "RawData/RawData_curated_raw.txt",
                TIC = "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
                BMIS = "Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt")
read_s22d <- function(f) { # MS-DIAL export: 4 header rows above the column names
  l <- sub("\r$", "", readLines(fcgl_path(dir_s22d, f)))
  read.delim(text = l[-(1:4)], check.names = FALSE, quote = "")
}

sex_s22d <- function(norm) {
  x <- read_s22d(files_s22d[[norm]])
  x <- x[!grepl("^IS", x$`Metabolite name`), ]
  smp <- grep("^\\d+_M\\d+_P[CP]$", names(x), value = TRUE)
  qc <- grep("^QC", names(x), value = TRUE)
  stopifnot(length(smp) == 20, length(qc) == 8, !anyDuplicated(x$`Metabolite name`))
  m <- log2(as.matrix(x[, smp])); rownames(m) <- x$`Metabolite name`
  stopifnot(all(is.finite(m)))
  if (norm == "median_centred") m <- sweep(m, 2, apply(m, 2, median))
  mouse <- as.integer(sub("^\\d+_M(\\d+)_.*$", "\\1", smp))
  sex <- factor(ifelse(mouse <= 5, "male", "female"), levels = c("female", "male"))
  zone <- sub("^.*_", "", smp)
  qc_cv <- apply(x[, qc], 1, function(v) sd(v) / mean(v))
  do.call(rbind, lapply(c("PC", "PP"), function(z) {
    i <- zone == z
    stopifnot(sum(i & sex == "male") == 5, sum(i & sex == "female") == 5)
    d <- model.matrix(~ sex[i])
    tt <- topTable(eBayes(lmFit(m[, i], d)), coef = 2, number = Inf, sort.by = "none")
    data.frame(normalisation = norm, compartment = z, metabolite = rownames(m), class = x$Ontology,
               qc_cv = round(qc_cv, 3), logFC_male_vs_female = tt$logFC, t = tt$t,
               P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
  }))
}
res_s22d <- do.call(rbind, lapply(names(files_s22d), sex_s22d))

## ---- summary ----
for (nm in names(files_s22d)) for (z in c("PC", "PP")) {
  r <- res_s22d[res_s22d$normalisation == nm & res_s22d$compartment == z, ]
  cat(sprintf("%-15s %s: %d metabolites; FDR < 0.05: %2d (male %2d, female %2d); nominal p < 0.05: %2d\n",
              nm, z, nrow(r), sum(r$adj.P.Val < 0.05), sum(r$adj.P.Val < 0.05 & r$t > 0),
              sum(r$adj.P.Val < 0.05 & r$t < 0), sum(r$P.Value < 0.05)))
}
p_s22d <- res_s22d[res_s22d$normalisation == "median_centred", ]
w_s22d <- merge(p_s22d[p_s22d$compartment == "PC", c("metabolite", "class", "qc_cv", "logFC_male_vs_female", "t", "adj.P.Val")],
                p_s22d[p_s22d$compartment == "PP", c("metabolite", "logFC_male_vs_female", "t", "adj.P.Val")],
                by = "metabolite", suffixes = c("_PC", "_PP"))
cat(sprintf("PC vs PP sex t: Pearson r = %.2f, Spearman rho = %.2f\n",
            cor(w_s22d$t_PC, w_s22d$t_PP), cor(w_s22d$t_PC, w_s22d$t_PP, method = "spearman")))
# robustness: same direction and FDR < 0.05 under all three normalisations
rob_s22d <- do.call(rbind, lapply(c("PC", "PP"), function(z) {
  r <- res_s22d[res_s22d$compartment == z, ]
  a <- tapply(r$adj.P.Val < 0.05, r$metabolite, all)
  s <- tapply(sign(r$t), r$metabolite, function(v) length(unique(v)) == 1)
  data.frame(metabolite = names(a), compartment = z, robust = a & s[names(a)])
}))
w_s22d$robust_PC <- rob_s22d$robust[rob_s22d$compartment == "PC"][match(w_s22d$metabolite, rob_s22d$metabolite[rob_s22d$compartment == "PC"])]
w_s22d$robust_PP <- rob_s22d$robust[rob_s22d$compartment == "PP"][match(w_s22d$metabolite, rob_s22d$metabolite[rob_s22d$compartment == "PP"])]
hit_s22d <- w_s22d[w_s22d$adj.P.Val_PC < 0.05 | w_s22d$adj.P.Val_PP < 0.05, ]
hit_s22d <- hit_s22d[order(-pmax(abs(hit_s22d$t_PC), abs(hit_s22d$t_PP))), ]
cat("Sex-biased in either compartment (median-centred; positive = higher in males):\n")
print(transform(hit_s22d[, c("metabolite", "logFC_male_vs_female_PC", "adj.P.Val_PC", "logFC_male_vs_female_PP",
                             "adj.P.Val_PP", "robust_PC", "robust_PP", "qc_cv")],
                logFC_male_vs_female_PC = round(logFC_male_vs_female_PC, 2), logFC_male_vs_female_PP = round(logFC_male_vs_female_PP, 2),
                adj.P.Val_PC = signif(adj.P.Val_PC, 2), adj.P.Val_PP = signif(adj.P.Val_PP, 2)), row.names = FALSE)
write.csv(res_s22d, fcgl_path("fcgl_paper/figure_source_data/FigS22D_sorted_hepatocyte_metabolomics_sex.csv"),
          row.names = FALSE)


### Fig. S22 - Data 2: sorted hepatocytes, sorting check on zonal metabolites (S22C) ###
#
# Added 2026-12-01. Purpose of the small-molecule block: confirm that the PC and
# PP fractions are enriched for the intended zones. Paired within mouse
# (PC - PP per mouse), on raw areas centred on each sample's median (internal
# standards removed; see Data 1), so the loading difference between fractions
# does not enter. Pre-specified checks:
#   Glutamine     - glutamine synthetase (Glul) is exclusively pericentral: expect PC > PP
#   Cholic acid   - primary bile acid synthesis (Cyp7a1, Cyp8b1) is pericentral: expect PC > PP
#   Taurocholic acid - its conjugate, same expectation
# Glutamic acid is printed for contrast only (QC CV 52%, no firm expectation).
# NOTE (numbers, computed): glutamine PC > PP in 10/10 mice, median log2 0.49,
# paired t p = 2.4e-4 (QC CV 12%); cholic acid 9/10, p = 0.0035 (QC CV 3%);
# taurocholic acid 10/10, p = 0.0013 (QC CV 2%). The glutamine difference
# (~1.4-fold) is far smaller than the all-or-none Glul pattern in situ, so the
# fractions are enriched for, not pure, pericentral and periportal hepatocytes.

dir_s22c <- "fcgl_paper/spatial_sorting_metabolomics/20261103_Metabolomics_Hepatocytes_Exp1_neg"  # old-path key; files resolved by fcgl_path()
l_s22c <- sub("\r$", "", readLines(fcgl_path(dir_s22c, "RawData/RawData_curated_raw.txt")))
x_s22c <- read.delim(text = l_s22c[-(1:4)], check.names = FALSE, quote = "")
x_s22c <- x_s22c[!grepl("^IS", x_s22c$`Metabolite name`), ]
smp_s22c <- grep("^\\d+_M\\d+_P[CP]$", names(x_s22c), value = TRUE)
m_s22c <- log2(as.matrix(x_s22c[, smp_s22c])); rownames(m_s22c) <- x_s22c$`Metabolite name`
m_s22c <- sweep(m_s22c, 2, apply(m_s22c, 2, median))
mouse_s22c <- as.integer(sub("^\\d+_M(\\d+)_.*$", "\\1", smp_s22c)); zone_s22c <- sub("^.*_", "", smp_s22c)
qc_s22c <- grep("^QC", names(x_s22c), value = TRUE)
chk_s22c <- do.call(rbind, lapply(c("Glutamine", "Cholic acid", "Taurocholic acid", "Glutamic acid"), function(g) {
  d <- sapply(1:10, function(k) m_s22c[g, mouse_s22c == k & zone_s22c == "PC"] - m_s22c[g, mouse_s22c == k & zone_s22c == "PP"])
  data.frame(metabolite = g, n_PC_higher = sum(d > 0), median_log2_PC_vs_PP = round(median(d), 2),
             paired_t_p = signif(t.test(d)$p.value, 2),
             qc_cv = round(sd(unlist(x_s22c[x_s22c$`Metabolite name` == g, qc_s22c])) /
                           mean(unlist(x_s22c[x_s22c$`Metabolite name` == g, qc_s22c])), 3))
}))
print(chk_s22c)
stopifnot(chk_s22c$n_PC_higher[chk_s22c$metabolite == "Glutamine"] == 10)


### Fig. S22 - Data 3: sorted hepatocytes, zonal marker gene expression (S22C) ###
#
# Added 2026-12-01. Paired bulk RNA-seq of the same sorted fractions as the
# metabolomics (TFN29: 10 mice, M1-M5 male, M6-M10 female, one PC and one PP
# fraction each, sorted 2026-10-05 to 10-09). Analysed de novo with the paper's
# bulk RNA-seq pipeline (as the primary-hepatocyte knockdowns, figure_s15.R):
# nf-core/rnaseq star_salmon length-scaled gene counts (read in place from
# oskar/TFN29_RNASEQ; not modified), filterByExpr(group = zone) + TMM + voom,
# limma ~ mouse + zone (paired), BH. Oskar's thesis scripts are not used.
# Checks:
#   1. the paper's zonation marker list (james_misc/gene_lists/Zonation_Genes.csv,
#      Halpern et al. 2017): markers higher in their own fraction at FDR < 0.05;
#   2. Ben-Moshe et al. 2019 FACS reference (Supp. Table 2, CPM, 5 male mice x 8
#      gates; gates 1-4 pericentral, 5-8 periportal; read in place from
#      oskar/TFN27_RNASEQ/data/reference): per-gene reference log2((PC + 1) /
#      (PP + 1)) averaged over mice; over clearly zonated genes (|ref log2FC| >= 1,
#      reference mean CPM >= 10, tested here): % same direction, Spearman rho,
#      and the enrichment efficiency = least-squares slope through the origin of
#      our log2FC on the reference log2FC (1 = as strong a split as FACS).
# Writes figure_source_data/FigS22D_sorted_hepatocyte_rnaseq_zone.csv, i.e. the
# repository's sorted_fractions/source_data/FigS22C_sorted_hepatocyte_rnaseq_
# zone.csv - the file cohort_panels_sorted_rna.R and sorted_rnaseq_nuclei_
# crossval.R read. FigS22D_ is a path KEY, not a panel letter; see above.
# NOTE (numbers, computed): 12,999 genes; PC vs PP FDR < 0.05: 2,408 (935 PC,
# 1,473 PP). Zonal markers (34; midlobular and the sort antigen Cdh1 excluded):
# 28 in the expected fraction at FDR < 0.05 (13 of 16 PC, 15 of 18 PP), none
# opposite; 34 of 34 in the expected direction. Ben-Moshe: 351 clearly zonated
# genes, 94.6% same direction, Spearman rho 0.86, efficiency 0.27 (about a
# quarter of the FACS split; Oskar's thesis analysis: 94.0%, 0.86, 0.26). No
# sample is an outlier (lowest within-group correlation 0.956, M8_PP).

library(edgeR)
library(limma)

oskar_s22e <- "oskar"  # old-path key; files resolved by fcgl_path()
x_s22e <- read.delim(fcgl_path(oskar_s22e, "TFN29_RNASEQ/results/results_nextflow/star_salmon/salmon.merged.gene_counts_length_scaled.tsv"),
                     check.names = FALSE, stringsAsFactors = FALSE)
cnt_s22e <- round(as.matrix(x_s22e[, -(1:2)])); rownames(cnt_s22e) <- x_s22e$gene_id
stopifnot(ncol(cnt_s22e) == 20)
mouse_s22e <- factor(sub("_P[CP]$", "", colnames(cnt_s22e)), levels = paste0("M", 1:10))
zone_s22e <- factor(sub("^M\\d+_", "", colnames(cnt_s22e)), levels = c("PP", "PC"))
stopifnot(all(table(mouse_s22e, zone_s22e) == 1))
y_s22e <- DGEList(cnt_s22e, genes = data.frame(gene_name = x_s22e$gene_name))
y_s22e <- calcNormFactors(y_s22e[filterByExpr(y_s22e, group = zone_s22e), , keep.lib.sizes = FALSE])
des_s22e <- model.matrix(~ mouse_s22e + zone_s22e)
v_s22e <- voom(y_s22e, des_s22e, adaptive.span = FALSE)
tt_s22e <- topTable(eBayes(lmFit(v_s22e, des_s22e)), coef = "zone_s22ePC", number = Inf, sort.by = "none")
cat(sprintf("TFN29: %d genes tested; PC vs PP FDR < 0.05: %d (PC %d, PP %d)\n", nrow(tt_s22e),
            sum(tt_s22e$adj.P.Val < 0.05), sum(tt_s22e$adj.P.Val < 0.05 & tt_s22e$logFC > 0),
            sum(tt_s22e$adj.P.Val < 0.05 & tt_s22e$logFC < 0)))
# sample check: correlation of each sample with its group (flags handling notes)
lc_s22e <- cpm(y_s22e, log = TRUE, prior.count = 2)
cor_s22e <- sapply(seq_len(ncol(lc_s22e)), function(i)
  cor(lc_s22e[, i], rowMeans(lc_s22e[, zone_s22e == zone_s22e[i] & seq_len(ncol(lc_s22e)) != i])))
names(cor_s22e) <- colnames(lc_s22e); print(round(sort(cor_s22e), 4)[1:5])

## ---- 1. paper's zonation markers ----
zl_s22e <- read.csv(fcgl_path("james_misc/gene_lists/Zonation_Genes.csv"),
                    check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(zl_s22e)[1:2] <- c("gene", "zone")
mk_s22e <- merge(zl_s22e[, 1:2], data.frame(gene = tt_s22e$gene_name, logFC_PC_vs_PP = tt_s22e$logFC,
                                            t = tt_s22e$t, adj.P.Val = tt_s22e$adj.P.Val), by = "gene")
# midlobular markers have no PC/PP expectation; Cdh1 (E-cadherin) is the sort
# antigen itself, so it is reported but not counted as independent evidence
mk_s22e$expected <- ifelse(mk_s22e$zone == "Pericentral", 1, ifelse(mk_s22e$zone == "Periportal", -1, NA))
mk_s22e$counted <- !is.na(mk_s22e$expected) & mk_s22e$gene != "Cdh1"
mk_s22e$correct_fdr <- mk_s22e$adj.P.Val < 0.05 & sign(mk_s22e$logFC_PC_vs_PP) == mk_s22e$expected
mk_s22e$opposite_fdr <- mk_s22e$adj.P.Val < 0.05 & sign(mk_s22e$logFC_PC_vs_PP) != mk_s22e$expected
cm_s22e <- mk_s22e[mk_s22e$counted, ]
cat(sprintf("zonal markers counted: %d (PC %d, PP %d; midlobular and Cdh1 excluded); in the expected fraction at FDR < 0.05: %d (PC %d, PP %d); opposite at FDR < 0.05: %d; expected direction (any p): %d\n",
            nrow(cm_s22e), sum(cm_s22e$zone == "Pericentral"), sum(cm_s22e$zone == "Periportal"),
            sum(cm_s22e$correct_fdr), sum(cm_s22e$correct_fdr & cm_s22e$zone == "Pericentral"),
            sum(cm_s22e$correct_fdr & cm_s22e$zone == "Periportal"), sum(cm_s22e$opposite_fdr),
            sum(sign(cm_s22e$logFC_PC_vs_PP) == cm_s22e$expected)))
print(mk_s22e[order(mk_s22e$zone, -abs(mk_s22e$t)), c("gene", "zone", "logFC_PC_vs_PP", "adj.P.Val")], digits = 2, row.names = FALSE)

## ---- 2. Ben-Moshe et al. 2019 FACS reference ----
bm_s22e <- read.csv(fcgl_path(oskar_s22e, "TFN27_RNASEQ/data/reference/BenMoshe2019_SuppTable2_cpm.csv"), check.names = FALSE)
gate_s22e <- as.integer(sub("^m\\d+_(\\d)_cpm$", "\\1", names(bm_s22e)[-(1:2)]))
bmouse_s22e <- sub("^(m\\d+)_.*$", "\\1", names(bm_s22e)[-(1:2)])
bcpm_s22e <- as.matrix(bm_s22e[, -(1:2)])
ref_lfc_s22e <- rowMeans(sapply(unique(bmouse_s22e), function(k) {
  pc <- rowMeans(bcpm_s22e[, bmouse_s22e == k & gate_s22e <= 4, drop = FALSE])
  pp <- rowMeans(bcpm_s22e[, bmouse_s22e == k & gate_s22e >= 5, drop = FALSE])
  log2((pc + 1) / (pp + 1))
}))
ref_s22e <- data.frame(gene_id = bm_s22e$ens_name, ref_lfc = ref_lfc_s22e, ref_cpm = rowMeans(bcpm_s22e))
stopifnot(ref_s22e$ref_lfc[bm_s22e$external_gene_name == "Glul"] > 1,
          ref_s22e$ref_lfc[bm_s22e$external_gene_name == "Cyp2f2"] < -1) # gates 1-4 are pericentral
bj_s22e <- merge(data.frame(gene_id = rownames(tt_s22e), gene_name = tt_s22e$gene_name, logFC_PC_vs_PP = tt_s22e$logFC,
                            t = tt_s22e$t, adj.P.Val = tt_s22e$adj.P.Val), ref_s22e, by = "gene_id")
cz_s22e <- bj_s22e[abs(bj_s22e$ref_lfc) >= 1 & bj_s22e$ref_cpm >= 10, ]
eff_s22e <- unname(coef(lm(logFC_PC_vs_PP ~ 0 + ref_lfc, data = cz_s22e)))
cat(sprintf("Ben-Moshe: %d genes matched, %d clearly zonated; same direction %.1f%%; Spearman rho %.2f; efficiency (slope) %.2f\n",
            nrow(bj_s22e), nrow(cz_s22e), 100 * mean(sign(cz_s22e$logFC_PC_vs_PP) == sign(cz_s22e$ref_lfc)),
            cor(cz_s22e$logFC_PC_vs_PP, cz_s22e$ref_lfc, method = "spearman"), eff_s22e))
out_s22e <- merge(data.frame(gene_id = rownames(tt_s22e), gene_name = tt_s22e$gene_name, tt_s22e[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]),
                  ref_s22e, by = "gene_id", all.x = TRUE)
out_s22e$zonation_marker <- zl_s22e$zone[match(out_s22e$gene_name, zl_s22e$gene)]
write.csv(out_s22e[order(out_s22e$P.Value), ],
          fcgl_path("fcgl_paper/figure_source_data/FigS22D_sorted_hepatocyte_rnaseq_zone.csv"), row.names = FALSE)


### Fig. S22 - Sorting check: zonal markers, FACS benchmark, zonal metabolites (S22C) ###
#
# Added 2026-12-01. Three sub-panels from Data 2 and Data 3 (10 mice, 5 per sex):
#   left   log2 PC/PP (limma-voom, paired) of the paper's zonal marker genes,
#          pericentral vs periportal markers (midlobular and the sort antigen
#          Cdh1 left out); filled = FDR < 0.05; classic markers labelled.
#   middle our log2 PC/PP against the FACS reference (Ben-Moshe et al. 2019,
#          gates 1-4 vs 5-8) for all matched genes; coloured = clearly zonated
#          in the reference (|log2FC| >= 1, CPM >= 10); dashed = identity (a split
#          as strong as FACS), solid = least-squares slope through the origin.
#   right  per-mouse log2 PC/PP of glutamine (glutamine synthetase, pericentral),
#          cholic acid and taurocholic acid (pericentral bile acid synthesis),
#          raw areas centred on each sample's median; colour = sex; bar = median.
# Reads figure_source_data/FigS22D_sorted_hepatocyte_rnaseq_zone.csv (Data 3),
# i.e. the FigS22C_ file in the repository, and the metabolomics raw export (as
# Data 2). FigS22D_ is a path key, not a panel letter; see above.

library(ggplot2)
library(ggrepel)
library(patchwork)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

rna_s22d <- read.csv(fcgl_path("fcgl_paper/figure_source_data/FigS22D_sorted_hepatocyte_rnaseq_zone.csv"))
th_s22d <- fcgl_theme_supp() + theme(
  axis.text = element_text(size = FCG$axis_text, colour = "black"),
  axis.title = element_text(size = FCG$axis_title),
  axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
  plot.title = element_text(size = FCG$axis_text, hjust = 0.5), plot.margin = margin(2, 4, 2, 2))
minus_s22d <- function(v) gsub("-", "−", format(v, trim = TRUE))
zcol_s22d <- c(Pericentral = "#2a9d8f", Periportal = "#9b5de5")

## ---- left: zonal markers ----
mk <- rna_s22d[rna_s22d$zonation_marker %in% c("Pericentral", "Periportal") & rna_s22d$gene_name != "Cdh1", ]
mk$zone <- factor(mk$zonation_marker, levels = c("Pericentral", "Periportal"))
mk$sig <- mk$adj.P.Val < 0.05
mk$lab <- ifelse(mk$gene_name %in% c("Glul", "Cyp2e1", "Oat", "Axin2", "Cyp2f2", "Hal", "Sds", "Pck1"), mk$gene_name, "")
p_mk <- ggplot(mk, aes(zone, logFC, colour = zone)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(aes(shape = sig), position = position_jitter(width = 0.15, seed = 1), size = 1.1, stroke = 0.4) +
  geom_text_repel(aes(label = lab), position = position_jitter(width = 0.15, seed = 1), size = pt(FCG$annot_small),
                  family = "Arial", fontface = "italic", colour = "black", min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.15, max.overlaps = Inf, seed = 1) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_colour_manual(values = zcol_s22d, guide = "none") +
  scale_x_discrete(labels = c("Pericentral\nmarkers", "Periportal\nmarkers")) +
  scale_y_continuous(labels = minus_s22d) +
  labs(x = NULL, y = "log₂ PC / PP fraction", title = sprintf("Marker genes (%d)", nrow(mk))) +
  th_s22d + theme(axis.ticks.x = element_blank(), axis.text.x = element_text(lineheight = 0.9))

## ---- middle: FACS benchmark ----
bm <- rna_s22d[!is.na(rna_s22d$ref_lfc), ]
bm$cz <- abs(bm$ref_lfc) >= 1 & bm$ref_cpm >= 10
bm$col <- ifelse(!bm$cz, "other", ifelse(bm$ref_lfc > 0, "Pericentral", "Periportal"))
cz <- bm[bm$cz, ]
eff <- unname(coef(lm(logFC ~ 0 + ref_lfc, data = cz)))
same <- 100 * mean(sign(cz$logFC) == sign(cz$ref_lfc))
rho <- cor(cz$logFC, cz$ref_lfc, method = "spearman")
bm <- bm[order(bm$cz), ]
p_bm <- ggplot(bm, aes(ref_lfc, logFC)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(aes(colour = col), size = 0.35, stroke = 0) +
  geom_abline(slope = eff, intercept = 0, linewidth = 0.5) +
  annotate("text", x = -7.8, y = 3.9, hjust = 0, vjust = 1, family = "Arial", size = pt(FCG$annot_small), lineheight = 0.9,
           label = sprintf("%d zonated genes\n%.0f%% same direction\nρ = %.2f; slope %.2f", nrow(cz), same, rho, eff)) +
  scale_colour_manual(values = c(other = "grey80", zcol_s22d), guide = "none") +
  scale_x_continuous(labels = minus_s22d) + scale_y_continuous(labels = minus_s22d) +
  coord_cartesian(xlim = c(-8, 8), ylim = c(-4, 4)) +
  labs(x = "FACS reference log₂ PC / PP", y = "Sorted log₂ PC / PP", title = "Against FACS (Ben-Moshe 2019)") +
  th_s22d

## ---- right: zonal metabolites per mouse ----
l <- sub("\r$", "", readLines(fcgl_path("fcgl_paper/spatial_sorting_metabolomics/20261103_Metabolomics_Hepatocytes_Exp1_neg", "RawData/RawData_curated_raw.txt")))
x <- read.delim(text = l[-(1:4)], check.names = FALSE, quote = "")
x <- x[!grepl("^IS", x$`Metabolite name`), ]
smp <- grep("^\\d+_M\\d+_P[CP]$", names(x), value = TRUE)
m <- log2(as.matrix(x[, smp])); rownames(m) <- x$`Metabolite name`; m <- sweep(m, 2, apply(m, 2, median))
mouse <- as.integer(sub("^\\d+_M(\\d+)_.*$", "\\1", smp)); zone <- sub("^.*_", "", smp)
mets <- c("Glutamine", "Cholic acid", "Taurocholic acid")
md <- do.call(rbind, lapply(mets, function(g) data.frame(metabolite = g, mouse = 1:10,
  d = sapply(1:10, function(k) m[g, mouse == k & zone == "PC"] - m[g, mouse == k & zone == "PP"]))))
md$sex <- ifelse(md$mouse <= 5, "Male", "Female")
md$metabolite <- factor(md$metabolite, levels = mets)
mm <- aggregate(d ~ metabolite, md, median)
np <- aggregate(d ~ metabolite, md, function(v) sum(v > 0))
p_mt <- ggplot(md, aes(metabolite, d)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_crossbar(data = mm, aes(ymin = d, ymax = d), width = 0.5, linewidth = 0.3, colour = "black") +
  geom_point(aes(colour = sex), position = position_jitter(width = 0.12, seed = 1), size = 1.1, stroke = 0) +
  geom_text(data = np, aes(y = 5.9, label = sprintf("%d/10", d)), family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(Female = "#e54141", Male = "#4173d8"), name = NULL) +
  scale_x_discrete(labels = c("Glutamine", "Cholic\nacid", "Tauro-\ncholic acid")) +
  scale_y_continuous(labels = minus_s22d) +
  coord_cartesian(ylim = c(-1, 6.2)) +
  labs(x = NULL, y = "log₂ PC / PP fraction", title = "Zonal metabolites") +
  th_s22d + theme(axis.ticks.x = element_blank(), axis.text.x = element_text(lineheight = 0.9),
                  legend.position = c(0.95, 0.55), legend.justification = c(1, 0.5),
                  legend.text = element_text(size = FCG$axis_text), legend.key.size = unit(2.5, "mm"))

p_s22d <- p_mk + p_bm + p_mt + plot_layout(widths = c(0.85, 1.2, 1))
ggsave(fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS22D_sorted_hepatocytes_sorting_check.pdf"),
       plot = p_s22d, width = SUPP$full / 25.4, height = 55 / 25.4, units = "in", device = cairo_pdf)


### Fig. S22 - Assemble full figure (supp_figures/FigureS22.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S22"))
