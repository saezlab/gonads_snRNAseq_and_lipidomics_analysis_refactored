#!/usr/bin/env Rscript
# Does the magnetic sorting separate male and female hepatocytes equally? The antigen used for the
# sort, E-cadherin (Cdh1), is male-biased in FCG hepatocytes. Methods, "Primary hepatocyte spatial
# sorting", quotes these statistics.
#
#   Rscript scripts/reports/sorted_hepatocyte_sex_checks.R [--output=DIRECTORY]
#
# 1. cdh1_sex_effect.csv        Cdh1, male versus female in each fraction: limma-voom, mouse as block.
# 2. zonal_position_tests.csv   Zonal position of each fraction (mean log2 CPM of pericentral minus
#                               periportal genes), male versus female, Welch t-test. The genes are
#                               zonated in FACS-sorted hepatocytes (Ben-Moshe et al. 2019; |log2 fold
#                               change| >= 1, CPM >= 10) without sex bias in FCG hepatocytes
#                               (FDR > 0.2, |log2 fold change| < 0.3), without Cdh1.
# 3. zonal_position_per_mouse.csv, zonal_position_genes.csv
# 4. lipid_sex_by_zone_adjusted.csv  Sex difference of log2(pericentral/periportal) of the lipids of
#                               Figures 4J and S15E, unadjusted and adjusted for the zonal separation
#                               of each mouse (position of the pericentral minus the periportal
#                               fraction).
# Mice 1-5 are male and 6-10 female; Xist confirms it.
suppressPackageStartupMessages({ library(limma); library(edgeR) })
args <- commandArgs(TRUE)
if (length(args) > 1L || !all(grepl("^--output=.+", args))) stop("Usage: [--output=DIRECTORY]")
ROOT <- "results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions"
OUT <- if (length(args)) sub("^--output=", "", args) else file.path(ROOT, "sex_checks")
COUNTS <- "data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv"
REFERENCE <- file.path(ROOT, "source_data/FigS15A_sorted_hepatocyte_rnaseq_zone.csv")
FCG <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv"
LIPIDS <- c("Figure 4J" = file.path(ROOT, "source_data/Figure4J_zonation_points.csv"),
  "Figure S15E" = file.path(ROOT, "source_data/FigureS15E_sorted_lipid_zonation_points.csv"))
stopifnot(file.exists(COUNTS, REFERENCE, FCG, LIPIDS))
sex_of <- function(mouse) ifelse(as.integer(sub("M", "", mouse)) <= 5L, "male", "female")

x <- utils::read.delim(COUNTS, check.names = FALSE)
counts <- as.matrix(x[, -(1:2)])
rownames(counts) <- x$gene_id
mouse <- sub("_.*", "", colnames(counts))
zone <- sub(".*_", "", colnames(counts))
sex <- sex_of(mouse)
stopifnot(ncol(counts) == 20L, setequal(zone, c("PC", "PP")), all(table(mouse, zone) == 1L), all(table(sex, zone) == 5L))
group <- factor(paste(sex, zone, sep = "_"))
y <- edgeR::DGEList(counts, genes = data.frame(gene = x$gene_name))
y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, group = group), ])
expression <- edgeR::cpm(y, log = TRUE, prior.count = 1)
gene <- y$genes$gene
xist <- expression[gene == "Xist", ]
stopifnot("The sexes and Xist disagree" = min(xist[sex == "female"]) > max(xist[sex == "male"]), sum(gene == "Cdh1") == 1L)

design <- stats::model.matrix(~ 0 + group)
colnames(design) <- levels(group)
v <- limma::voom(y, design)
block <- limma::duplicateCorrelation(v, design, block = mouse)
fit <- limma::lmFit(v, design, block = mouse, correlation = block$consensus)
contrasts <- limma::makeContrasts(pericentral = male_PC - female_PC, periportal = male_PP - female_PP,
  both_fractions = (male_PC + male_PP - female_PC - female_PP) / 2,
  sex_by_fraction = (male_PP - male_PC) - (female_PP - female_PC), levels = design)
fit <- limma::eBayes(limma::contrasts.fit(fit, contrasts))
cdh1 <- do.call(rbind, lapply(colnames(contrasts), function(k) {
  r <- limma::topTable(fit, coef = k, number = Inf, confint = TRUE)
  r <- r[r$gene == "Cdh1", ]
  data.frame(gene = "Cdh1", contrast = k, log2FC_male_vs_female = r$logFC, CI_low = r$CI.L, CI_high = r$CI.R,
    t = r$t, p = r$P.Value, FDR = r$adj.P.Val)
}))

reference <- utils::read.csv(REFERENCE)
reference <- reference[!is.na(reference$ref_lfc) & abs(reference$ref_lfc) >= 1 & reference$ref_cpm >= 10 &
  reference$gene_name != "Cdh1", ]
fcg <- utils::read.csv(FCG)
fcg <- fcg[fcg$cell_type == "Hepatocytes" & fcg$contrast == "Testes vs Ovaries", ]
neutral <- fcg$gene[fcg$adj.P.Val > 0.2 & abs(fcg$logFC) < 0.3]
genes <- list(pericentral = intersect(reference$gene_name[reference$ref_lfc > 0], neutral),
  periportal = intersect(reference$gene_name[reference$ref_lfc < 0], neutral))
genes <- lapply(genes, function(g) sort(g[g %in% gene]))
position <- colMeans(expression[gene %in% genes$pericentral, ]) - colMeans(expression[gene %in% genes$periportal, ])
wide <- tapply(position, list(mouse, zone), c)
separation <- wide[, "PC"] - wide[, "PP"]
per_mouse <- data.frame(mouse = rownames(wide), sex = sex_of(rownames(wide)), pericentral_fraction = wide[, "PC"],
  periportal_fraction = wide[, "PP"], separation = separation)
per_mouse <- per_mouse[order(as.integer(sub("M", "", per_mouse$mouse))), ]
tests <- do.call(rbind, lapply(c("pericentral_fraction", "periportal_fraction", "separation"), function(k) {
  t <- stats::t.test(per_mouse[[k]][per_mouse$sex == "male"], per_mouse[[k]][per_mouse$sex == "female"])
  data.frame(quantity = k, n_genes = sum(lengths(genes)), mean_male = t$estimate[[1L]], mean_female = t$estimate[[2L]],
    difference = t$estimate[[1L]] - t$estimate[[2L]], CI_low = t$conf.int[1L], CI_high = t$conf.int[2L], p = t$p.value)
}))

five_j <- utils::read.csv(LIPIDS[["Figure 4J"]])
s15e <- utils::read.csv(LIPIDS[["Figure S15E"]])
ratios <- rbind(
  do.call(rbind, lapply(unique(five_j$lipid), function(l) {
    d <- five_j[five_j$lipid == l, ]
    a <- tapply(d$log2_area, list(paste0("M", d$mouse), d$zone), mean)
    data.frame(figure = "Figure 4J", lipid = l, mouse = rownames(a), ratio = a[, "PC"] - a[, "PP"])
  })),
  data.frame(figure = "Figure S15E", lipid = s15e$lipid, mouse = s15e$mouse, ratio = s15e$log2_PC_vs_PP))
lipids <- do.call(rbind, lapply(split(ratios, paste(ratios$figure, ratios$lipid)), function(d) {
  stopifnot(nrow(d) == 10L, !anyDuplicated(d$mouse), d$mouse %in% names(separation))
  sex <- factor(sex_of(d$mouse), levels = c("female", "male"))
  raw <- summary(stats::lm(d$ratio ~ sex))$coefficients
  adjusted <- summary(stats::lm(d$ratio ~ sex + separation[d$mouse]))$coefficients
  data.frame(figure = d$figure[1L], lipid = d$lipid[1L], mean_female = mean(d$ratio[sex == "female"]),
    mean_male = mean(d$ratio[sex == "male"]), sex_difference = raw[2L, 1L], p = raw[2L, 4L],
    sex_difference_adjusted = adjusted[2L, 1L], p_adjusted = adjusted[2L, 4L],
    separation_slope = adjusted[3L, 1L], separation_p = adjusted[3L, 4L])
}))

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write <- function(d, file) utils::write.csv(d, file.path(OUT, file), row.names = FALSE)
write(cdh1, "cdh1_sex_effect.csv")
write(tests, "zonal_position_tests.csv")
write(per_mouse, "zonal_position_per_mouse.csv")
write(data.frame(gene = unlist(genes, use.names = FALSE), zone = rep(names(genes), lengths(genes))), "zonal_position_genes.csv")
write(lipids, "lipid_sex_by_zone_adjusted.csv")
inputs <- c(COUNTS, REFERENCE, FCG, unname(LIPIDS))
write(data.frame(path = inputs, sha256 = vapply(inputs, digest::digest, character(1L), file = TRUE, algo = "sha256")),
  "input_sha256.csv")
message("Wrote ", OUT)
