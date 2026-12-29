# Workflow 11 phase 4: P4562 sample names, facility normalisation,
# lipid join and dose-response design algebra. No lipid model fits or outputs.
# Run from the repository root: Rscript tests/test_cyp2c38_protein_pairing.R
source("scripts/support_functions.R")
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
for (p in c("limma", "digest")) if (!requireNamespace(p, quietly = TRUE)) stop("Missing package: ", p)
source("scripts/core/cyp2c38_models.R")
source("scripts/core/cyp2c38_protein_pairing.R")
expect_error <- function(expr, text) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, "error"), grepl(text, conditionMessage(err), fixed = TRUE))
}
paths <- wp1_pairing_paths()

# 1. Both assays name the same 32 samples, in the same order.
key <- wp1_pairing_key(paths)
cyp_columns <- function(f) grep("^Cyp-", names(utils::read.csv(f, nrows = 1L, check.names = FALSE)), value = TRUE)
stopifnot(identical(cyp_columns(paths$matrix), key$sample_id))
for (f in c("neg", "pos", "merged"))
  stopifnot(identical(cyp_columns(sprintf("data/metabolomics/cyp2c38ko_liver_20260609_%s.csv", f)), key$sample_id))

# 2. A sample whose name and genotype disagree is caught.
tmp <- tempfile(fileext = ".csv")
bad <- key
bad$genotype[bad$mouse_id == "Cyp-11"] <- "WT"
utils::write.csv(bad, tmp, row.names = FALSE)
expect_error(wp1_pairing_key(utils::modifyList(paths, list(key = tmp))), "sample sheet checks failed")
unlink(tmp)

# 3. Facility filter and quantile normalisation.
protein <- wp1_pairing_protein(paths, key)
stopifnot(protein$n_supplied == 8999L, protein$n_retained == 8349L,
          identical(dim(protein$y), c(8349L, 32L)))

# 4. Join to the lipid sample names Workflow 11 builds from the KO export.
meta <- data.frame(sample_id = key$sample_id, mouse_id = key$mouse_id, sex = key$sex,
                   genotype = key$genotype, group = key$group, stringsAsFactors = FALSE)
meta <- meta[order(meta$sex, meta$genotype, decreasing = TRUE), ]
d <- wp1_pairing_join(meta, protein)
stopifnot(identical(d$sample_id, meta$sample_id), sum(d$CYP2C38_measured) == 29L,
          setequal(d$mouse_id[!d$CYP2C38_measured], c("Cyp-16", "Cyp-28", "Cyp-32")),
          all(d$log2_CYP2C38_floor[!d$CYP2C38_measured] == min(d$log2_CYP2C38[d$sex == "M"], na.rm = TRUE)),
          max(d$log2_CYP2C38[d$group == "F_KO"]) < min(d$log2_CYP2C38[d$group == "F_WT"]),
          d$log2_CYP2C38[d$mouse_id == "Cyp-11"] < min(d$log2_CYP2C38[d$group == "M_WT"]))
bad_meta <- meta
bad_meta$group[bad_meta$mouse_id == "Cyp-11"] <- "M_WT"
expect_error(wp1_pairing_join(bad_meta, protein), "disagree")

# 5. Design algebra: exact slopes are recovered, pooled is the equal-sex average,
# and the genotype-adjusted covariate is centred within each sex x genotype group.
set.seed(1)
x <- d$log2_CYP2C38_floor
slope <- ifelse(d$sex == "F", 0.7, -0.4)
toy <- t(vapply(1:40, function(k) 3 + slope * x + (d$genotype == "KO") * 0.2 + stats::rnorm(32, sd = 1e-6), numeric(32)))
dimnames(toy) <- list(sprintf("L%02d", 1:40), d$sample_id)
fit <- wp1_pairing_fit(toy, d, x, adjust_genotype = TRUE, weighted = FALSE)
co <- fit$fit$coefficients
stopifnot(fit$n_mice == 32L, max(abs(co[, "female_slope"] - 0.7)) < 1e-4, max(abs(co[, "male_slope"] + 0.4)) < 1e-4,
          max(abs(co[, "pooled_slope"] - 0.15)) < 1e-4, max(abs(co[, "interaction_M_minus_F_slope"] + 1.1)) < 1e-4)
X <- wp1_pairing_design(d, x, adjust_genotype = TRUE)
stopifnot(max(abs(tapply(X[, "F_slope"] + X[, "M_slope"], d$group, sum))) < 1e-10)
fit <- wp1_pairing_fit(toy, d, d$log2_CYP2C38, weighted = FALSE)
stopifnot(fit$n_mice == 29L)

# 6. Group levels and the cross-sex comparisons behind the saturation reading.
# Undetected mice are left out, so male hetKO counts fall to six.
lv <- wp1_pairing_levels(d)
stopifnot(identical(lv$summary$group, wp1_group_levels()),
          identical(as.integer(lv$summary$n_mice), c(8L, 8L, 7L, 9L)),
          identical(as.integer(lv$summary$n_detected), c(8L, 8L, 7L, 6L)),
          identical(as.integer(lv$summary$n_undetected), c(0L, 0L, 0L, 3L)),
          nrow(lv$contrasts) == 4L,
          max(abs(lv$contrasts$difference_log2 - (lv$contrasts$mean_a - lv$contrasts$mean_b))) < 1e-12,
          max(abs(lv$contrasts$fold_change - 2^lv$contrasts$difference_log2)) < 1e-12)
same_sex <- substr(lv$contrasts$group_a, 1L, 1L) == substr(lv$contrasts$group_b, 1L, 1L)
stopifnot(all(lv$contrasts$half_dose_reference_log2[same_sex] == -1),
          all(is.na(lv$contrasts$half_dose_reference_log2[!same_sex])))
mean_from_summary <- setNames(lv$summary$mean_log2, lv$summary$group)
cross <- lv$contrasts[lv$contrasts$comparison == "F_KO_minus_M_WT", ]
stopifnot(abs(cross$difference_log2 - (mean_from_summary[["F_KO"]] - mean_from_summary[["M_WT"]])) < 1e-12,
          cross$n_a_at_or_above_mean_b == 8L, cross$n_a == 8L,
          # The counts must agree with the raw values they summarise.
          cross$n_a_above_max_b == sum(d$log2_CYP2C38[d$group == "F_KO"] >
                                       max(d$log2_CYP2C38[d$group == "M_WT"])))

# 7. Arachidonate panel: the hetKO effect lands on Cyp2c38 and nowhere else,
# and a protein seen in only one sex is not given an imputed contrast.
comp <- wp1_pairing_compensation(protein)
genes <- unique(comp$gene)
stopifnot(all(c("Cyp2c38", "Cyp2c29", "Cyp2j5", "Ephx1", "Ephx2", "Por") %in% genes),
          identical(sort(unique(comp$contrast)), c("female_KO_vs_WT", "male_KO_vs_WT", "WT_female_vs_male")),
          nrow(comp) == 3L * length(genes))
fko <- comp[comp$contrast == "female_KO_vs_WT", ]
stopifnot(fko$gene[which.min(fko$P.Value)] == "Cyp2c38",
          fko$logFC[fko$gene == "Cyp2c38"] < -0.5,
          fko$adj.P.Val[fko$gene == "Cyp2c38"] < 0.01,
          sum(fko$adj.P.Val <= 0.05, na.rm = TRUE) == 1L)
stopifnot(identical(fko$n_detected_F_WT[fko$gene == "Cyp2c38"], 8),
          identical(fko$n_detected_M_KO[fko$gene == "Cyp2c38"], 6))
one_sex <- fko$gene[fko$n_detected_F_WT == 0 | fko$n_detected_F_KO == 0]
stopifnot(length(one_sex) > 0L, all(is.na(fko$logFC[fko$gene %in% one_sex])))
# The moderated contrast must equal the plain difference of group means.
cyp <- protein$y["Cyp2c38", ]
grp <- protein$key$group[match(names(cyp), protein$key$sample_id)]
means <- tapply(cyp, grp, mean, na.rm = TRUE)
stopifnot(abs(fko$logFC[fko$gene == "Cyp2c38"] - (means[["F_KO"]] - means[["F_WT"]])) < 1e-10)
cat("P4562 inputs, sample sheet, facility normalisation, lipid join, dose-response algebra,",
    "CYP2C38 group levels and the arachidonate panel passed.\n")
