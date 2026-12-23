# Nuclei versus whole cells: cross-validate the snRNA-seq zonation with sorted hepatocytes.
#
# Question (raised at Oskar's thesis defence, 21 Dec 2026): does the zonal assignment of
# hepatocyte nuclei, and the sex-dependence of zonation it reports, reappear in whole
# hepatocytes separated physically by zone? Two independent whole-cell references:
#   1. TFN29 (Oskar): magnetically sorted pericentral (PC) and periportal (PP) hepatocyte
#      fractions from 5 male and 5 female wild-type mice, bulk RNA-seq
#      (data/RNA/sorted_hepatocytes/tfn29/). Fitted here with limma-voom, mouse blocked:
#      PC vs PP overall, within each sex, and female minus male (sex x zone).
#   2. FACS-sorted hepatocytes by zone (Ben-Moshe et al. 2019; the ref_lfc column of the
#      tracked Figure S21C table), a higher-purity separation.
# Nuclei: the FCG snRNA-seq hepatocyte pseudobulk zonation contrasts of Table S10
# (score-based assignment), and the 173 sex-polarized zonation-biased genes of Table S13.
#
# Sign convention throughout: positive = pericentral. Table S10 reports portal vs central,
# so its log fold changes are negated.
#
# Usage: Rscript scripts/reports/sorted_rnaseq_nuclei_crossval.R [output_dir]

suppressPackageStartupMessages({ library(limma); library(edgeR) })

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else
  "results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/nuclei_vs_sorted_cells"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
r04 <- "results/current/04_pericentral_and_periportal_hepatocyte_bias"

# --- Sorted fractions (TFN29) -------------------------------------------------------------
x <- read.delim("data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv",
  check.names = FALSE, stringsAsFactors = FALSE)
counts <- round(as.matrix(x[, -(1:2)])); rownames(counts) <- x$gene_id
stopifnot(ncol(counts) == 20L, !anyDuplicated(rownames(counts)))
mouse <- factor(sub("_P[CP]$", "", colnames(counts)), levels = paste0("M", 1:10))
zone <- factor(sub("^M[0-9]+_", "", colnames(counts)), levels = c("PP", "PC"))
sex <- factor(ifelse(as.integer(sub("^M", "", mouse)) <= 5L, "male", "female"), levels = c("female", "male"))
stopifnot(!anyNA(mouse), !anyNA(zone), all(table(mouse, zone) == 1L))

y <- DGEList(counts)
keep <- filterByExpr(y, group = zone)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])

d1 <- model.matrix(~ mouse + zone)
f1 <- eBayes(lmFit(voom(y, d1, adaptive.span = FALSE), d1))
overall <- topTable(f1, coef = "zonePC", number = Inf, sort.by = "none")

d2 <- cbind(model.matrix(~ mouse),
  female_PC = as.numeric(sex == "female" & zone == "PC"),
  male_PC = as.numeric(sex == "male" & zone == "PC"))
colnames(d2)[1] <- "Intercept"
f2 <- lmFit(voom(y, d2, adaptive.span = FALSE), d2)
f2 <- eBayes(contrasts.fit(f2, makeContrasts(female = female_PC, male = male_PC,
  female_minus_male = female_PC - male_PC, levels = d2)))
tt <- function(k) topTable(f2, coef = k, number = Inf, sort.by = "none")
fe <- tt("female"); ma <- tt("male"); ix <- tt("female_minus_male")

gene_name <- x$gene_name[match(rownames(y), x$gene_id)]
sorted <- data.frame(gene_id = rownames(y), gene = gene_name,
  sorted_lfc = overall$logFC, sorted_t = overall$t, sorted_q = overall$adj.P.Val,
  sorted_female_lfc = fe$logFC, sorted_male_lfc = ma$logFC,
  sorted_sexzone_lfc = ix$logFC, sorted_sexzone_t = ix$t, sorted_sexzone_p = ix$P.Value,
  row.names = NULL)
facs <- read.csv(file.path(r04, "sorted_fractions/source_data/FigS21C_sorted_hepatocyte_rnaseq_zone.csv"))
sorted$facs_lfc <- facs$ref_lfc[match(sorted$gene_id, facs$gene_id)]
sorted <- sorted[!is.na(sorted$gene) & !duplicated(sorted$gene), ]

# --- Nuclei (FCG snRNA-seq, Table S10) ----------------------------------------------------
de <- read.csv(file.path(r04, "supplementary_tables/TableS10_zonation_differential_results.csv"))
wide <- function(col) {
  w <- reshape(de[c("gene", "contrast", col)], idvar = "gene", timevar = "contrast", direction = "wide")
  names(w) <- sub(paste0("^", col, "\\."), "", names(w)); w
}
lf <- wide("logFC"); aq <- wide("adj.P.Val")
nuc <- data.frame(gene = lf$gene,
  nuclei_lfc = -lf$portal_vs_Central,
  nuclei_q = aq$portal_vs_Central[match(lf$gene, aq$gene)],
  nuclei_female_lfc = -lf$portalova_vs_centralova,
  nuclei_male_lfc = -lf$portaltestes_vs_centraltestes)
nuc$nuclei_sexzone_lfc <- nuc$nuclei_female_lfc - nuc$nuclei_male_lfc
sel <- read.csv("results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv")
stopifnot(nrow(sel) > 1L)  # 173 at 4.4

m <- merge(nuc, sorted, by = "gene")
m$sex_polarized_173 <- m$gene %in% sel$gene
m$category_173 <- sel$category[match(m$gene, sel$gene)]

# --- Comparisons --------------------------------------------------------------------------
row <- function(comparison, gene_set, a, b) {
  ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]
  agree <- sum(sign(a) == sign(b))
  data.frame(comparison, gene_set, n = length(a),
    spearman = cor(a, b, method = "spearman"), pearson = cor(a, b),
    slope_y_on_x = unname(coef(lm(b ~ a))[2]),
    sign_agreement = agree / length(a),
    sign_binom_p = binom.test(agree, length(a), 0.5)$p.value)
}
nsig <- m$nuclei_q < 0.05
both <- nsig & m$sorted_q < 0.05
strong <- is.finite(m$facs_lfc) & abs(m$facs_lfc) > 1
p173 <- m$sex_polarized_173
s173 <- p173 & m$sorted_sexzone_p < 0.05
res <- rbind(
  row("zonation: nuclei (x) vs FACS whole cells (y)", "all genes", m$nuclei_lfc, m$facs_lfc),
  row("zonation: nuclei (x) vs FACS whole cells (y)", "FACS |log2FC| > 1", m$nuclei_lfc[strong], m$facs_lfc[strong]),
  row("zonation: nuclei (x) vs magnetic sort (y)", "all genes", m$nuclei_lfc, m$sorted_lfc),
  row("zonation: nuclei (x) vs magnetic sort (y)", "q < 0.05 in nuclei", m$nuclei_lfc[nsig], m$sorted_lfc[nsig]),
  row("zonation: nuclei (x) vs magnetic sort (y)", "q < 0.05 in both", m$nuclei_lfc[both], m$sorted_lfc[both]),
  row("zonation: FACS (x) vs magnetic sort (y)", "all genes", m$facs_lfc, m$sorted_lfc),
  row("zonation within females: nuclei vs magnetic sort", "all genes", m$nuclei_female_lfc, m$sorted_female_lfc),
  row("zonation within males: nuclei vs magnetic sort", "all genes", m$nuclei_male_lfc, m$sorted_male_lfc),
  row("sex x zone (female - male): nuclei vs magnetic sort", "all genes", m$nuclei_sexzone_lfc, m$sorted_sexzone_lfc),
  row("sex x zone (female - male): nuclei vs magnetic sort", sprintf("%d sex-polarized genes", nrow(sel)), m$nuclei_sexzone_lfc[p173], m$sorted_sexzone_lfc[p173]),
  row("sex x zone (female - male): nuclei vs magnetic sort", sprintf("%d genes with sorted p < 0.05", nrow(sel)), m$nuclei_sexzone_lfc[s173], m$sorted_sexzone_lfc[s173]))
res$n_173_in_sorted <- sum(p173)

write.csv(m, file.path(out_dir, "nuclei_vs_sorted_per_gene.csv"), row.names = FALSE)
write.csv(res, file.path(out_dir, "nuclei_vs_sorted_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
print(res[, c("comparison", "gene_set", "n", "spearman", "pearson", "slope_y_on_x", "sign_agreement", "sign_binom_p")], digits = 3, row.names = FALSE)
