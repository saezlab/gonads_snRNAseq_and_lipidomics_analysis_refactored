# Search for the second lipid Figure 4F and 4J draw, over every lipid measured both in sorted hepatocytes and by
# MALDI-MSI. Run from the repository root:
#
#   Rscript scripts/reports/figure_4_lipid_search.R [--output=DIR]
#
# Writes <output>/Figure4E_lipid_search.csv (every pair of sum composition and ion) and
# <output>/Figure4E_ion_candidates.csv (every assignment of every ion); the default output is the sorted-fraction
# source_data folder of the current release. Reads the isotope shares that
# scripts/core/maldi_msi/maldi_isotope_overlap.py writes, so run that first.
#
# The criteria were fixed in this header before any image was looked at:
# (a) sex difference (F - M, log2) in the pericentral or the periportal level: same direction and BH q < 0.05 in both methods. Families: MALDI-MSI all unflagged ions; sorted all matched lipids.
# (b) zonation (log2 PC / PP) of the same sign in both methods and both sexes (means), and in >= 5 of 6 MALDI-MSI mice and >= 8 of 10 sorted mice.
# (c) ion unflagged, within 5 ppm, M+2 share <= 25%, M+1 share <= 25%; no other lipid of the sorted cells on the ion with a larger signal, PC and SM as [M-CH3]- and chloride adducts included.
# (d) no significant sex difference (p < 0.05) of the opposite direction in whole liver: B6 (6 + 6), F1 standard diet (7 + 7), Four Core Genotypes by gonads (21 + 22).
# PE 38:6 (PE 16:0_22:6, m/z 762.509, 1.6 ppm) is the lipid that passes them and is drawn; PI 38:4 and PS 38:6
# pass too. PE 40:4, the earlier candidate, is out: the sorted cells and the whole liver have it 11 to 16 times
# higher in MALES while MALDI-MSI has it higher in females, and PC 38:4 less a methyl group has the same mass and
# about 22 times its area in negative mode.
arg <- commandArgs(TRUE)
OUTPUT <- sub("^--output=", "", grep("^--output=", arg, value = TRUE))
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R"); source("scripts/config/plotting_themes.R"); suppressPackageStartupMessages(source("scripts/core/data_loading.R")); source("scripts/core/lipid_classes.R"); source("scripts/reports/manuscript_panel_io.R")
for (f in c("common", "lipids", "expression", "networks")) source(sprintf("scripts/reports/saved_panels_%s.R", f))
for (f in list.files("scripts/reports", "^cohort_panels_(assay_reference|sorted).*R$", full.names = TRUE)) source(f)
source("scripts/core/maldi_msi/maldi_msi_analysis.R")
if (!length(OUTPUT)) OUTPUT <- file.path(analysis_current(), "04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data")
MASS <- c(C = 12, H = 1.00782503, N = 14.0030740, O = 15.9949146, P = 30.9737620, S = 31.9720707); mass <- function(f) vapply(regmatches(f, gregexpr("[A-Z][a-z]?[0-9]*", f)), function(z) { e <- sub("[0-9]+", "", z); n <- suppressWarnings(as.numeric(sub("[A-Za-z]+", "", z))); n[is.na(n)] <- 1; sum(MASS[e] * n) }, 0)
sum_name <- function(x) trimws(sub("\\|.*$", "", x)); two <- function(a, b) stats::t.test(a, b, var.equal = TRUE)$p.value
# Sorted cells: a sum composition is the sum of its species within one ion mode
L <- utils::read.csv(file.path("data/metabolomics", SORTED_LIPID_EXPERIMENT, paste0(SORTED_LIPID_EXPERIMENT, "_feature_ledger.csv")), colClasses = c(alignment_id = "character")); L$sum <- sum_name(L$metabolite_name); L <- L[grepl("^C[0-9]", L$formula) & !grepl("standard", L$fate) & !grepl("^IS", L$metabolite_name), ]; L$m <- mass(L$formula)
S <- list(); mice <- c(6:10, 1:5)
for (mode in c("neg", "pos")) { p <- sorted_fraction_profiles(SORTED_DELIVERIES[["lipids"]], mode, "Normalized_TIC/Normalized-TIC_curated_TIC.txt", experiment = SORTED_LIPID_EXPERIMENT)
  k <- match(p$features$alignment_id, L$alignment_id[L$ion_mode == mode]); l <- L[L$ion_mode == mode, ][k, ]; ok <- !is.na(k); at <- function(z) match(mice, ifelse(p$samples$zone == z, p$samples$mouse, NA))
  z <- rowsum(2^p$values[ok, c(at("PC"), at("PP"))], l$sum[ok]); u <- l[ok, ][match(rownames(z), l$sum[ok]), ]
  S[[mode]] <- data.frame(sum = rownames(z), mode = mode, m = u$m, adduct = u$adduct, species = vapply(split(l$reported_as[ok], l$sum[ok])[rownames(z)], function(v) paste(unique(v), collapse = " + "), ""), qc = c(rowsum(l$avg_qc[ok], l$sum[ok])), v = I(log2(z))) }
S <- do.call(rbind, S); S <- S[order(S$mode), ]; S$class <- sub("[ (].*", "", S$sum)
signal <- function(x) { r <- L[L$sum == x & !grepl("^IS", L$metabolite_name), ]; n <- r[r$ion_mode == "neg", ]; if (nrow(n)) sum(n$avg_qc[n$adduct == n$adduct[which.max(n$avg_qc)]]) else max(r$avg_qc) }      # negative-mode area of the main adduct where there is one
# MALDI-MSI
means <- maldi_read("expt4/core_zone_means.csv"); sm <- maldi_read("expt4/samples.csv"); d <- expt4_statistics(means, sm, maldi_read("expt4/notebook_results_fish.csv"), "fish_zone"); means <- means[means$zone_method == "fish_zone", ]
cores <- c(sm$core[sm$sex == "Female"], sm$core[sm$sex == "Male"]); M <- lapply(c("pericentral", "periportal"), function(z) log2(maldi_zone_matrix(means, d$id, cores, z) + MALDI_EPS)); keep <- !d$flagged
qm <- lapply(M, function(x) { p <- rep(NA_real_, nrow(x)); p[keep] <- apply(x[keep, ], 1L, function(v) two(v[1:3], v[4:6])); stats::p.adjust(p, "BH") })
ADD <- c("[M-H]-" = -1.007276, "[M-CH3]-" = -15.022926, "[M+Cl]-" = 34.969402)
all <- do.call(rbind, lapply(names(ADD), function(a) { u <- unique(L[c("sum", "m")]); u$class <- sub("[ (].*", "", u$sum); chol <- u$class %in% c("PC", "SM", "LPC"); acid <- !u$class %in% c("PC", "SM", "LPC", "TG", "DG", "CE", "CAR", "Cholesterol")
  u <- u[switch(a, "[M-H]-" = acid, "[M-CH3]-" = chol, "[M+Cl]-" = !u$class %in% c("PI", "PS", "PA", "PG", "FA", "CL", "BMP", "ST")), ]; data.frame(sum = u$sum, adduct = a, mz = u$m + ADD[[a]]) }))
hits <- do.call(rbind, lapply(which(keep), function(i) { h <- all[all$mz > d$mz_low[i] & all$mz < d$mz_high[i], ]; if (nrow(h)) data.frame(i = i, id = d$id[i], ion_mz = d$mz[i], ppm = (d$mz[i] - h$mz) / h$mz * 1e6, h) }))
hits$signal <- vapply(hits$sum, signal, 0); utils::write.csv(hits[-1L], file.path(OUTPUT, "Figure4E_ion_candidates.csv"), row.names = FALSE)
ov <- fig4_isotope_overlap()
x <- hits[abs(hits$ppm) <= 5 & hits$sum %in% S$sum & hits$adduct != "[M+Cl]-", ]; x$rival <- x$rival_ratio <- NA
for (k in seq_len(nrow(x))) { h <- hits[hits$i == x$i[k] & hits$sum != x$sum[k] & abs(hits$ppm) <= 10, ]; if (nrow(h)) { j <- which.max(h$signal); x$rival[k] <- paste(h$sum[j], h$adduct[j]); x$rival_ratio[k] <- h$signal[j] / x$signal[k] } else x$rival_ratio[k] <- 0 }
s <- S[match(x$sum, S$sum), ]; V <- unclass(s$v); x$species <- s$species; x$mode <- s$mode
fm <- function(v, n) rowMeans(v[, 1:n, drop = FALSE]) - rowMeans(v[, n + 1:n, drop = FALSE]); first <- !duplicated(x$sum)
for (z in 1:2) { nm <- c("PC", "PP")[z]; v <- V[, 1:10 + 10 * (z - 1)]; p <- apply(v, 1L, function(w) two(w[1:5], w[6:10])); q <- p; q[first] <- stats::p.adjust(p[first], "BH"); q <- q[match(x$sum, x$sum)]
  x[[paste0("s_FM_", nm)]] <- fm(v, 5L); x[[paste0("s_q_", nm)]] <- q; x[[paste0("m_FM_", nm)]] <- fm(M[[z]][x$i, ], 3L); x[[paste0("m_q_", nm)]] <- qm[[z]][x$i] }
zs <- V[, 1:10] - V[, 11:20]; zm <- M[[1L]][x$i, ] - M[[2L]][x$i, ]; x$s_zone_F <- rowMeans(zs[, 1:5]); x$s_zone_M <- rowMeans(zs[, 6:10]); x$m_zone_F <- rowMeans(zm[, 1:3]); x$m_zone_M <- rowMeans(zm[, 4:6])
sg <- sign(x$m_zone_F); x$s_mice <- rowSums(sign(zs) == sg); x$m_mice <- rowSums(sign(zm) == sg)
o <- match(x$id, ov$id); x$m2 <- ov$m2_share[o]; x$m1 <- ov$m1_max[o]; x$intensity <- 2^rowMeans(M[[1L]][x$i, ])
# Whole liver, F - M
liver <- function(e, f, m) { t <- utils::read.csv(sprintf("data/metabolomics/%s_merged.csv", e), check.names = FALSE); t$sum <- sum_name(t$metabolite_name); samples <- utils::read.csv(sprintf("data/metabolomics/%s/%s_samples.csv", e, e))
  a <- samples$sample_id[samples$class %in% f]; b <- samples$sample_id[samples$class %in% m]; if (!all(c(a, b) %in% names(t))) { a <- samples$column[samples$class %in% f]; b <- samples$column[samples$class %in% m] }; stopifnot(all(c(a, b) %in% names(t)))
  t(vapply(seq_len(nrow(x)), function(k) { r <- t[t$sum == x$sum[k], ]; if (!nrow(r)) return(c(NA, NA)); r <- r[r$ion_mode == r$ion_mode[which.max(r$avg_qc)], ]; v <- log2(colSums(r[c(a, b)])); i <- seq_along(a); c(mean(v[i]) - mean(v[-i]), two(v[i], v[-i])) }, c(0, 0))) }
liv <- list(B6 = liver("b6_38wk_liver_csb343", "F_SD", c("M_SD", "M_SD")), F1 = liver("cf453_liver_diet_20260617", "F_SD", "M_SD"), FCG = liver("fcg_liver_csb126", c("XXF", "XYF"), c("XXM", "XYM"))); for (n in names(liv)) { x[[paste0(n, "_FM")]] <- liv[[n]][, 1L]; x[[paste0(n, "_p")]] <- liv[[n]][, 2L] }
one <- function(z) x[[paste0("s_q_", z)]] < .05 & x[[paste0("m_q_", z)]] < .05 & x[[paste0("s_FM_", z)]] * x[[paste0("m_FM_", z)]] > 0
x$a <- one("PC") | one("PP"); x$dir <- ifelse(one("PC"), sign(x$m_FM_PC), sign(x$m_FM_PP))
x$b <- sign(x$m_zone_M) == sg & sign(x$s_zone_F) == sg & sign(x$s_zone_M) == sg & x$m_mice >= 5 & x$s_mice >= 8
x$c <- (is.na(x$m2) | x$m2 <= .25) & (is.na(x$m1) | x$m1 <= .25) & x$rival_ratio < 1
bad <- function(n) { v <- liv[[n]]; !is.na(v[, 1L]) & v[, 2L] < .05 & sign(v[, 1L]) != x$dir }; x$d <- x$a & !bad("B6") & !bad("F1") & !bad("FCG")
x$zone <- ifelse(sg > 0, "PC", "PP"); x$i <- NULL; x$pass <- x$a + x$b + x$c + x$d
x <- x[order(-(x$a & x$b & x$c & x$d), -x$pass, -pmin(abs(x$s_FM_PC), abs(x$m_FM_PC))), ]; utils::write.csv(x, file.path(OUTPUT, "Figure4E_lipid_search.csv"), row.names = FALSE)
cat("pairs", nrow(x), "lipids", length(unique(x$sum)), "ions", length(unique(x$id)), "| a", sum(x$a), "a+b", sum(x$a & x$b), "a+b+c", sum(x$a & x$b & x$c), "all", sum(x$a & x$b & x$c & x$d), "\n"); options(width = 250)
show <- c("sum", "id", "adduct", "ppm", "s_FM_PC", "s_q_PC", "m_FM_PC", "m_q_PC", "s_FM_PP", "s_q_PP", "m_FM_PP", "m_q_PP", "s_zone_F", "s_zone_M", "m_zone_F", "m_zone_M", "s_mice", "m_mice"); more <- c("sum", "m2", "m1", "rival", "rival_ratio", "B6_FM", "B6_p", "F1_FM", "F1_p", "FCG_FM", "FCG_p", "intensity", "a", "b", "c", "d")
y <- utils::head(x[x$a & x$pass >= 3, ], 30); print(y[show], digits = 2, row.names = FALSE); print(y[more], digits = 2, row.names = FALSE)
