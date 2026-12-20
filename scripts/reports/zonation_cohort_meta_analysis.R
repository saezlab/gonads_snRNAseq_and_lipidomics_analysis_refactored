#!/usr/bin/env Rscript
# Female minus male pericentral proportion of assigned hepatocyte nuclei under the
# score-based ("alternate") and two-marker ("original") assignments, in the three
# standard-diet cohorts, and their inverse-variance pooling.
#
# Reviewer letter, Reviewer 2 point 3: FCG +4.2 points (p = 0.003); gonadectomy
# sham +2.7 points (p = 0.59); CF453 standard diet -2.3 points (p = 1.00); fixed
# effect +3.0 points (p = 0.013), random effects +2.0 points (p = 0.33), I2 = 50%,
# 73% of the fixed-effect weight on FCG; two-marker rule +13.2 (GDX) and +10.9
# (CF453) points.
#
# Written on 12 December 2026 to make those letter numbers recomputable: no script
# for the pooling existed. It reads only the tracked per-mouse proportions
# (zonation_assignment_comparison/<cohort>/A3_per_sample_proportions.csv). The
# per-cohort Wilcoxon p-values are the saved A3_pairwise_tests.csv values; the
# pooling is a Welch-type standard error per cohort, a fixed-effect z test and a
# DerSimonian-Laird random-effects z test.
#
# Usage (from the repository root):
#   Rscript scripts/reports/zonation_cohort_meta_analysis.R [OUTPUT_CSV]

args <- commandArgs(TRUE)
root <- "results/current/05_pericentral_and_periportal_hepatocyte_bias/zonation_assignment_comparison"
out <- if (length(args)) args[1] else file.path(root, "cohort_meta_analysis.csv")

cohorts <- data.frame(
  cohort = c("fcg", "gdx", "cf453"),
  female = c("Ovaries", "f_s_v", "female_sd"),
  male = c("Testes", "m_s_v", "male_sd"),
  description = c("FCG, gonadal females vs males", "Gonadectomy cohort, sham females vs sham males",
                  "CF453, standard-diet females vs males"))

per_cohort <- do.call(rbind, lapply(seq_len(nrow(cohorts)), function(i) {
  ch <- cohorts[i, ]
  x <- read.csv(file.path(root, ch$cohort, "A3_per_sample_proportions.csv"))
  tests <- read.csv(file.path(root, ch$cohort, "A3_pairwise_tests.csv"))
  x <- x[x$zone == "Pericentral", ]
  do.call(rbind, lapply(c("alternate", "original"), function(m) {
    f <- x$frac[x$method == m & x$grp == ch$female]
    k <- x$frac[x$method == m & x$grp == ch$male]
    tt <- tests[tests$method == m & ((tests$group_a == ch$female & tests$group_b == ch$male) |
                                      (tests$group_a == ch$male & tests$group_b == ch$female)), ]
    stopifnot(nrow(tt) == 1L)
    data.frame(cohort = ch$cohort, description = ch$description, method = m,
               n_female = length(f), n_male = length(k),
               difference = mean(f) - mean(k),
               se = sqrt(stats::var(f) / length(f) + stats::var(k) / length(k)),
               p_wilcox_saved = tt$p_wilcox)
  }))
}))

pool <- function(d) {
  w <- 1 / d$se^2
  fixed <- sum(w * d$difference) / sum(w)
  se_fixed <- sqrt(1 / sum(w))
  q <- sum(w * (d$difference - fixed)^2)
  k <- nrow(d)
  tau2 <- max(0, (q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (d$se^2 + tau2)
  random <- sum(wr * d$difference) / sum(wr)
  se_random <- sqrt(1 / sum(wr))
  data.frame(
    cohort = c("pooled_fixed", "pooled_random"),
    description = c("Inverse-variance fixed effect", "DerSimonian-Laird random effects"),
    method = d$method[1], n_female = sum(d$n_female), n_male = sum(d$n_male),
    difference = c(fixed, random), se = c(se_fixed, se_random),
    p_wilcox_saved = NA_real_,
    p_z = 2 * stats::pnorm(-abs(c(fixed / se_fixed, random / se_random))),
    I2 = max(0, (q - (k - 1)) / q), tau2 = tau2,
    fcg_fixed_weight = w[d$cohort == "fcg"] / sum(w))
}

alt <- per_cohort[per_cohort$method == "alternate", ]
res <- rbind(
  transform(per_cohort, p_z = NA_real_, I2 = NA_real_, tau2 = NA_real_, fcg_fixed_weight = NA_real_),
  pool(alt))
res$difference_points <- 100 * res$difference
print(res[, c("cohort", "method", "n_female", "n_male", "difference_points", "p_wilcox_saved", "p_z", "I2", "fcg_fixed_weight")], digits = 3)
write.csv(res, out, row.names = FALSE)
message("Wrote ", out)
