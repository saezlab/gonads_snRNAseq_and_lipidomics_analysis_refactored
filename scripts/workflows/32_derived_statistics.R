#!/usr/bin/env Rscript
# Workflow 32: statistics the manuscript or response letter quotes that are
# computed from other workflows' saved, tracked results.
#
# Run from the repository root:
#   Rscript scripts/workflows/32_derived_statistics.R --output=FRESH_DIRECTORY
#
# Each statistic is one row of derived_statistics.csv with the claim it backs,
# the value, and the tracked file(s) it is computed from. Base R plus edgeR (TMM); reads no
# RDS objects; edgeR supplies TMM normalisation. The promoted copy lives in results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/derived_statistics/ (it spans all sections).

args <- commandArgs(trailingOnly = TRUE)
out <- sub("^--output=", "", grep("^--output=", args, value = TRUE))
if (length(out) != 1 || !nzchar(out)) stop("--output=FRESH_DIRECTORY is required")
out <- normalizePath(out, mustWork = FALSE)
root <- normalizePath(".")
for (bad in c("results/current", "results/figure_panels", "data", "scripts", "docs")) {
  b <- file.path(root, bad)
  if (out == b || startsWith(out, paste0(b, "/"))) stop("--output must lie outside ", bad, "/")
}
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) stop("--output must be fresh")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

inputs <- character()
rd <- function(path, ...) {
  if (!file.exists(path)) stop("missing input: ", path)
  inputs <<- union(inputs, path)
  if (grepl("\\.gz$", path)) read.csv(gzfile(path), check.names = FALSE, ...) else read.csv(path, check.names = FALSE, ...)
}
rows <- list()
add <- function(id, claim, statistic, value, source, note = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, claim = claim, statistic = statistic,
    value = as.character(value), source = source, note = note, stringsAsFactors = FALSE)
}
fmt <- function(x, d = 3) formatC(x, digits = d, format = "g")

## 1. Figure 5A: male vs female zonation bias across genes -------------------
p5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv"
z <- rd(p5)
ok <- is.finite(z$portaltestes_vs_centraltestes) & is.finite(z$portalova_vs_centralova)
ct <- cor.test(z$portaltestes_vs_centraltestes[ok], z$portalova_vs_centralova[ok])
log10p <- (log(2) + pt(abs(ct$statistic), ct$parameter, lower.tail = FALSE, log.p = TRUE)) / log(10)
claim5 <- "Results: Pearson r = 0.78 across 20,123 genes, p < 1e-300 (Figure 5A)"
add("fig5a_zonation_r", claim5, "genes", sum(ok), p5)
add("fig5a_zonation_r", claim5, "pearson_r", fmt(unname(ct$estimate), 4), p5,
    "male (testes) vs female (ovaries) periportal-minus-pericentral t")
add("fig5a_zonation_r", claim5, "log10_p", fmt(log10p, 5), p5,
    "two-sided t-test on r with n - 2 df; p itself underflows double precision")

## 2. Human hepatocytes: gonadal rho in donors <= 50 vs > 50 years -------------
ps14 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS14_concordance_summary.csv"
pdon <- "data/external/GSE210077/human_rahman_fitted_donors.csv"
s14 <- rd(ps14); don <- rd(pdon)
r1 <- s14$spearman_rho[s14$run == "age_le50" & s14$contrast == "fcg_gonadal"]
r2 <- s14$spearman_rho[s14$run == "age_gt50" & s14$contrast == "fcg_gonadal"]
n1 <- sum(don$fitted_age_le50_min20 %in% c(TRUE, "TRUE"))
n2 <- sum(don$fitted_age_gt50_min20 %in% c(TRUE, "TRUE"))
zdiff <- (atanh(r1) - atanh(r2)) / sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
claimz <- "Results: with 13 and 22 donors the two gonadal correlations do not differ, Fisher z p = 0.76"
add("human_fisher_z", claimz, "rho_le50", fmt(r1, 4), ps14)
add("human_fisher_z", claimz, "rho_gt50", fmt(r2, 4), ps14)
add("human_fisher_z", claimz, "donors_le50", n1, pdon)
add("human_fisher_z", claimz, "donors_gt50", n2, pdon)
add("human_fisher_z", claimz, "z", fmt(zdiff, 4), paste(ps14, pdon, sep = "; "))
add("human_fisher_z", claimz, "p_two_sided", fmt(2 * pnorm(-abs(zdiff)), 3), paste(ps14, pdon, sep = "; "),
    "Fisher z with donor numbers as n, as the text describes")

## 3. Figure S20C: 33 of 40 selections retained ---------------------------------
pap <- "results/current/06_western_diet_and_gene_lipid_circuitry/anchor_persistence/tables/anchor_persistence_summary.csv"
ap <- rd(pap); k <- ap$value[ap$id == "retained"]; n <- ap$value[ap$id == "selections"]
w <- prop.test(k, n, correct = FALSE)$conf.int; cp <- binom.test(k, n)$conf.int
claimc <- "Discussion: 33 of 40 selections, 95% CI 68-91%"
add("fig6c_retention_ci", claimc, "retained_of_selections", paste0(k, "/", n), pap)
add("fig6c_retention_ci", claimc, "wilson_95ci_pct", sprintf("%.1f-%.1f", 100 * w[1], 100 * w[2]), pap, "Wilson score interval")
add("fig6c_retention_ci", claimc, "clopper_pearson_95ci_pct", sprintf("%.1f-%.1f", 100 * cp[1], 100 * cp[2]), pap, "exact interval, for comparison")

## 4. Figure 6: is the lipidome remodelled more strongly in males? -------------
pdl <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv"
dl <- rd(pdl)
wide <- reshape(dl[, c("lipid", "contrast", "effect", "q")], idvar = "lipid", timevar = "contrast", direction = "wide")
claimd <- "Discussion: under Western diet the lipidome was remodelled more strongly in males"
add("fig6_diet_by_sex", claimd, "lipids", nrow(wide), pdl)
add("fig6_diet_by_sex", claimd, "diet_q05_male", sum(wide$q.diet_male <= 0.05), pdl)
add("fig6_diet_by_sex", claimd, "diet_q05_female", sum(wide$q.diet_female <= 0.05), pdl)
add("fig6_diet_by_sex", claimd, "median_abs_diet_effect_male", fmt(median(abs(wide$effect.diet_male)), 3), pdl, "log2")
add("fig6_diet_by_sex", claimd, "median_abs_diet_effect_female", fmt(median(abs(wide$effect.diet_female)), 3), pdl, "log2")
ia <- wide[wide$q.sex_diet <= 0.05, ]
add("fig6_diet_by_sex", claimd, "interaction_q05", nrow(ia), pdl)
add("fig6_diet_by_sex", claimd, "interaction_more_positive_in_males", sum(ia$effect.diet_male > ia$effect.diet_female), pdl)
add("fig6_diet_by_sex", claimd, "interaction_larger_abs_in_males", sum(abs(ia$effect.diet_male) > abs(ia$effect.diet_female)), pdl)
add("fig6_diet_by_sex", claimd, "interaction_larger_abs_in_females", sum(abs(ia$effect.diet_male) < abs(ia$effect.diet_female)), pdl)

## 5. old Figure 6L: bootstrap draws behind the class intervals -----------------
pcs <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/tables/class_summary.csv"
cs <- rd(pcs)
claimb <- "old Figure 6L legend: bootstrap intervals (999 resamples); every interval includes zero"
add("fig6d_bootstrap", claimb, "requested", paste(unique(cs$bootstrap_requested), collapse = ";"), pcs)
add("fig6d_bootstrap", claimb, "valid_range", paste(range(cs$bootstrap_valid), collapse = "-"), pcs,
    "draws in which the class statistic is defined")
add("fig6d_bootstrap", claimb, "intervals", nrow(cs), pcs)
add("fig6d_bootstrap", claimb, "intervals_including_zero",
    sum(cs$bootstrap_low <= 0 & cs$bootstrap_high >= 0, na.rm = TRUE), pcs)

## 6. Letter, Reviewer 1 point 2: receptor and TF expression ----------------
# Primary hepatocytes: TMM-normalised CPM (edgeR) in each delivery, over all
# wells and over the control wells (Neg2 siRNA or vehicle only).
claimh <- "Letter R1 pt2: upstream TFs (Nr2f1, Nr4a2, Vdr) and lyso-PS receptors (Gpr34, P2ry10, Gpr174) barely expressed in primary hepatocytes"
genes_h <- c("Nr2f1", "Nr4a2", "Vdr", "Gpr34", "P2ry10", "Gpr174")
for (b in c("csb334", "csb335", "csb336")) {
  f <- sprintf("data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_%s.tsv", b)
  if (!file.exists(f)) stop("missing input: ", f)
  inputs <- union(inputs, f)
  grp <- strsplit(readLines(f, 1), "\t")[[1]][-(1:2)]
  x <- read.delim(f, skip = 1, check.names = FALSE)
  m <- as.matrix(x[, -(1:2)]); stopifnot(length(grp) == ncol(m))
  cpm <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(m)))
  ctrl <- grp %in% c("Neg2", "VO")
  for (g in genes_h) {
    i <- which(x$gene_name == g)[1]
    add("hepatocyte_receptor_cpm", claimh, sprintf("%s_%s_all_wells_tmm_cpm", g, b), fmt(mean(cpm[i, ]), 3), f, paste(ncol(m), "wells"))
    add("hepatocyte_receptor_cpm", claimh, sprintf("%s_%s_control_wells_tmm_cpm", g, b), fmt(mean(cpm[i, ctrl]), 3), f,
        paste(sum(ctrl), "control wells (", paste(unique(grp[ctrl]), collapse = ","), ")"))
  }
}
# FCG liver cell types: mean per-profile CPM of the pseudobulk counts.
pct <- "data/RNA/cell_type_counts/fcg_cell_types/counts.csv"; ppr <- "data/RNA/cell_type_counts/fcg_cell_types/profiles.csv"
ct <- rd(pct); pr <- rd(ppr)
cm <- as.matrix(ct[, -1]); rownames(cm) <- ct$gene
stopifnot(identical(colnames(cm), pr$profile_id))
cpm_ct <- t(t(cm) / colSums(cm)) * 1e6
claimi <- "Letter R1 pt2: lyso-PS receptors expressed in hepatic immune cells (P2ry10 22.5, Gpr174 40.1, Gpr34 3.18 CPM)"
for (g in c("Gpr34", "P2ry10", "Gpr174")) for (type in c("Immune cells", "Hepatocytes")) {
  add("liver_celltype_receptor_cpm", claimi, sprintf("%s_%s_mean_profile_cpm", g, gsub(" ", "_", type)),
      fmt(mean(cpm_ct[g, pr$cell_type == type]), 3), paste(pct, ppr, sep = "; "),
      paste(sum(pr$cell_type == type), "mouse pseudobulk profiles"))
}

## 7. Methods: P14 cohort size -----------------------------------------------
pp14 <- "data/cohorts/p14/sex_assignment.csv"
p14 <- rd(pp14)
claimp <- "Methods: P14 sci-RNA-seq of 6 mice (3 male, 3 female), 94,535 nuclei"
add("p14_nuclei", claimp, "mice", nrow(p14), pp14)
add("p14_nuclei", claimp, "male_female", paste0(sum(p14$sex_called == "male"), "/", sum(p14$sex_called == "female")), pp14,
    "sex called from chrY and Xist counts; agrees with the recorded sex for every mouse")
add("p14_nuclei", claimp, "nuclei", sum(p14$n_nuclei), pp14, "post-QC nuclei, all cell types (Workflow 00f)")

res <- do.call(rbind, rows)
write.csv(res, file.path(out, "derived_statistics.csv"), row.names = FALSE)
sha <- vapply(c(inputs, "scripts/workflows/32_derived_statistics.R"), function(f)
  system2("sha256sum", shQuote(f), stdout = TRUE), "")
write.csv(data.frame(path = c(inputs, "scripts/workflows/32_derived_statistics.R"),
  sha256 = sub(" .*", "", sha)), file.path(out, "input_sha256.csv"), row.names = FALSE)
print(res[, c("id", "statistic", "value")], row.names = FALSE)
cat("Wrote", file.path(out, "derived_statistics.csv"), "\n")
