# Workflows 58 and 59: the plasma steroid tables and the GDXHR exclusion rule.
#
# The things a later change could break silently, and therefore the things asserted here:
#   * the shape of the two tracked tables (rows, cohorts, animals, detections per analyte);
#   * hydroxyprogesterone being empty in every workbook, which is a fact about the assay and
#     not a parsing accident;
#   * the GDXHR run still being uncalibrated, so that nothing starts reading it as ng/mL;
#   * the exclusion set being exactly the six recorded pumpless mice, and the two rules'
#     arm sizes matching gdx_hormone_group_sizes and gdx_vehicle_group_sizes;
#   * the exclusion being driven by the RECORDED pump status and not by a hormone value, which
#     is checked by feeding the rule a table whose hormone values have been permuted;
#   * the four numbers the reviewer responses quote from this cohort.
# Seconds to run; no LSF, no large object.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))

long <- utils::read.csv("data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv",
  stringsAsFactors = FALSE)
gdxhr <- utils::read.csv("data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv",
  stringsAsFactors = FALSE)
inventory <- utils::read.csv("data/metabolomics/plasma_steroids_lcms/plasma_steroid_workbooks.csv",
  stringsAsFactors = FALSE)

# ---- shape of the long table -------------------------------------------------------
stopifnot(nrow(long) == 1525L)
stopifnot(identical(as.integer(table(long$cohort)[c("CF453", "CF459", "FCG", "GDXHR")]),
  c(196L, 120L, 945L, 264L)))
animals <- tapply(long$sample, long$cohort, function(x) length(unique(x)))
stopifnot(identical(as.integer(animals[c("CF453", "CF459", "FCG", "GDXHR")]), c(28L, 20L, 63L, 44L)))
detected <- tapply(!long$censored, long$analyte, sum)
stopifnot(identical(as.integer(detected[c("Androstenedione", "Corticosterone", "DHT", "Estradiol",
  "Estriol", "Estrone", "Hydroxyprogesterone", "Progesterone", "Testosterone")]),
  c(98L, 218L, 136L, 136L, 56L, 133L, 0L, 217L, 209L)))
# Hydroxyprogesterone was never measured in practice, in any workbook.
stopifnot(sum(!long$censored[long$analyte == "Hydroxyprogesterone"]) == 0L)
# Every FCG animal carries the workbook's own genotype label, including the wild-type males.
stopifnot(setequal(unique(long$workbook_genotype[long$cohort == "FCG"]),
  c("XXF", "XYF", "XXM", "XYM", "XYM (WT)")))
# The 2023-05-25 re-run agrees with 2023-05-21 wherever both measured the same animal.
fcg <- long[long$cohort == "FCG", ]
pairs <- split(fcg, paste(fcg$sample, fcg$analyte))
shared <- Filter(function(x) nrow(x) == 2L && !any(x$censored), pairs)
stopifnot(length(shared) == 241L,
  max(vapply(shared, function(x) abs(diff(x$value)), numeric(1L))) == 0)

# ---- the GDXHR run is uncalibrated --------------------------------------------------
stopifnot(all(inventory$value_basis[inventory$cohort == "GDXHR"] == "area_ratio"))
stopifnot(nrow(gdxhr) == 264L, length(unique(gdxhr$sample)) == 44L, sum(!gdxhr$censored) == 245L)
stopifnot(identical(as.integer(tapply(!gdxhr$censored, gdxhr$hormone, sum)[
  c("Corticosterone", "DHT", "Estradiol", "Estrone", "Progesterone", "Testosterone")]),
  c(44L, 44L, 33L, 42L, 43L, 39L)))
# The detection limit is the lowest detected peak area, per analyte, and a censored row still
# carries one: an analysis that drops it is throwing the information away on purpose.
limits <- tapply(gdxhr$area, gdxhr$hormone, function(x) min(x, na.rm = TRUE))
stated <- tapply(gdxhr$detection_limit_area, gdxhr$hormone, unique)
stopifnot(all(vapply(names(limits), function(h) isTRUE(all.equal(limits[[h]], stated[[h]])),
  logical(1L))))
stopifnot(!anyNA(gdxhr$detection_limit_area_ratio))

# ---- the exclusion -------------------------------------------------------------------
source("scripts/config/analysis_release.R")
source("scripts/reports/manuscript_panel_io.R")
workflow <- new.env()
sys.source("scripts/workflows/59_gdxhr_steroid_response.R", envir = workflow)

no_pump <- sort(unique(gdxhr$sample[gdxhr$pump_status != "yes"]))
stopifnot(identical(no_pump, c("CSB177_19", "CSB177_26", "CSB177_29", "CSB177_31",
  "CSB177_35", "CSB177_37")))
# All six are male: the female arms lose nobody, which is why the female comparison is the
# better-powered one despite the female null.
stopifnot(all(substr(gdxhr$arm[gdxhr$sample %in% no_pump], 1L, 1L) == "m"))
# Rule A keeps 38 mice in the repository's own arm sizes; rule B keeps all 22 vehicle mice.
rule_a <- workflow$gs_steroids("A")
rule_b <- workflow$gs_steroids("B")
stopifnot(length(unique(rule_a$id)) == 38L, length(unique(rule_b$id)) == 22L)
stopifnot(identical(as.integer(table(unique(rule_a[c("id", "arm")])$arm)),
  unname(workflow$GS_SIZES_A[levels(rule_a$arm)])))
stopifnot(identical(as.integer(table(unique(rule_b[c("id", "arm")])$arm)),
  unname(workflow$GS_SIZES_B[levels(rule_b$arm)])))
# Rule B keeps three of the six: the pumpless sham and vehicle males, whose pumps carried no
# hormone, so losing one is no reason to drop the animal from a vehicle-only comparison.
stopifnot(sum(unique(rule_b[c("id", "pump_status")])$pump_status != "yes") == 3L)

# The rule must read the RECORDED pump status and never a hormone value. Permuting every
# hormone value across animals must leave both rules' membership untouched.
scrambled <- gdxhr
set.seed(59L)
for (h in unique(scrambled$hormone)) {
  i <- which(scrambled$hormone == h)
  scrambled[i, c("area", "ratio", "censored")] <- scrambled[sample(i), c("area", "ratio", "censored")]
}
# Wrapped in a function so that on.exit really fires: a top-level on.exit would not, and the
# scrambled table must never be left behind in the working tree.
with_scrambled <- function(table) {
  path <- tempfile("gdxhr_scrambled_", tmpdir = "tests", fileext = ".csv")
  original <- workflow$GS_STEROIDS
  on.exit({
    assign("GS_STEROIDS", original, envir = workflow)
    unlink(path)
  }, add = TRUE)
  utils::write.csv(table, path, row.names = FALSE, na = "")
  assign("GS_STEROIDS", path, envir = workflow)
  list(a = workflow$gs_steroids("A"), b = workflow$gs_steroids("B"))
}
same <- with_scrambled(scrambled)
same_a <- same$a
same_b <- same$b
stopifnot(length(list.files("tests", "^gdxhr_scrambled_")) == 0L)
stopifnot(identical(sort(unique(same_a$id)), sort(unique(rule_a$id))),
  identical(sort(unique(same_b$id)), sort(unique(rule_b$id))))

# ---- the numbers the documents quote --------------------------------------------------
# Complete-case medians on the 38, which is how the pump validation is stated in plain terms.
median_of <- function(h, arm) {
  k <- rule_a[rule_a$hormone == h & rule_a$arm == arm & !rule_a$censored, ]
  stats::median(k$ratio)
}
stopifnot(abs(median_of("Testosterone", "m_g_t") / median_of("Testosterone", "m_g_v") - 19.5) < 0.1)
stopifnot(abs(median_of("Estradiol", "m_g_e") / median_of("Estradiol", "m_g_v") - 12.0) < 0.1)
# The two excluded testosterone-arm males sat at castrated-vehicle level. This CORROBORATES
# the recorded flag; it is never used to set it.
excluded_t <- gdxhr$ratio[gdxhr$hormone == "Testosterone" & gdxhr$sample %in% c("CSB177_29", "CSB177_37")]
stopifnot(all(abs(excluded_t - c(9.23e-05, 3.56e-05)) < 1e-7))
stopifnot(abs(median_of("Testosterone", "m_g_v") - 4.31e-05) < 1e-7)
# And one of the six did not: a lost pump did not always mean lost exposure.
stopifnot(gdxhr$ratio[gdxhr$hormone == "Estradiol" & gdxhr$sample == "CSB177_31"] > 1e-04)

# The FCG naming gate: the workbook's F/M labels separate completely on testosterone.
t_fcg <- fcg[fcg$analyte == "Testosterone" & !fcg$censored, ]
t_fcg <- t_fcg[!duplicated(t_fcg$sample), ]
ovaries <- t_fcg$value[grepl("F$", t_fcg$workbook_genotype)]
testes <- t_fcg$value[grepl("M", t_fcg$workbook_genotype)]
stopifnot(length(ovaries) == 32L, abs(min(ovaries) - 12.1) < 0.1, abs(max(ovaries) - 46.2) < 0.1,
  abs(min(testes) - 63.2) < 0.1, max(ovaries) < min(testes))

# ---- the cited statistics still reproduce ---------------------------------------------
invisible(utils::capture.output(result <- workflow$run_gdxhr_steroid_response("--validate-only")))
stopifnot(all(result$statistics$matches))

cat("Plasma steroid tables, the GDXHR 38/22 exclusion rules and the cited values all check out.\n")

# ---- Workflow 60: the FCG gradient bound -------------------------------------------
# What a later change could break silently here is the DIRECTION of the circularity
# correction. The raw bound divides by a span estimated from the same animals that chose
# the genes, so it is optimistic; if a refactor ever made `corrected` smaller than `raw`,
# the reviewer response would quote a tighter bound than the data support and nothing else
# would complain. That, the 43-mouse rule and the quoted numbers are asserted.
gb_dir <- "results/current/60_fcg_steroid_gradient"
if (dir.exists(gb_dir)) {
  scores <- utils::read.csv(file.path(gb_dir, "fcg_steroid_scores.csv"), stringsAsFactors = FALSE)
  models <- utils::read.csv(file.path(gb_dir, "fcg_gradient_models.csv"), stringsAsFactors = FALSE)
  bounds <- utils::read.csv(file.path(gb_dir, "fcg_gradient_bounds.csv"), stringsAsFactors = FALSE)
  cross <- utils::read.csv(file.path(gb_dir, "fcg_crossfit_bound.csv"), stringsAsFactors = FALSE)
  head <- utils::read.csv(file.path(gb_dir, "fcg_headline_bound.csv"), stringsAsFactors = FALSE)

  # The 43-mouse rule, in the documented group sizes. The six XYM (WT) males are not here.
  stopifnot("Workflow 60 is not on the 43 FCG mice" = nrow(scores) == 43L)
  stopifnot(identical(as.integer(table(scores$group)[c("XXO", "XXT", "XYO", "XYT")]),
    c(10L, 11L, 11L, 11L)))
  stopifnot(!any(grepl("WT", scores$group)))
  # The score must still separate the gonads, or the span it is scaled by is meaningless.
  stopifnot("The FCG sex score no longer separates the gonads" =
    mean(scores$score_span[scores$gonadal_type == "Testes"]) -
    mean(scores$score_span[scores$gonadal_type == "Ovaries"]) > 0.9)

  # No bound is ever taken from a model that has not adjusted for gonad.
  stopifnot(!any(bounds$model %in% models$model[models$circular]))
  # The conditional testosterone null: a null, and bounded.
  row <- models[models$model == "all 43, ~gonad + hormone" & models$hormone == "Testosterone", ]
  stopifnot(nrow(row) == 1L, row$n == 43L, row$p_value > 0.05)
  stopifnot(abs(row$observed_log2_range - 6.66) < 0.1)

  # The correction must run in the conservative direction and be real but not huge.
  stopifnot("The circularity correction has inverted" = cross$inflation_ratio > 1)
  stopifnot(cross$inflation_ratio < 2, cross$splits >= 100L)
  stopifnot(all(head$corrected > head$raw))
  # The two numbers reviewer point 1.7 quotes, as Workflow 60 produces them.
  want <- c(pct_of_span_per_doubling = 3.05, pct_of_span_over_observed_range = 20.3)
  got <- stats::setNames(head$corrected, head$quantity)[names(want)]
  stopifnot("The bound quoted in reviewer point 1.7 has moved" =
    all(abs(got - want) < 0.15 * want))
  cat("Workflow 60 bound checks passed: corrected bound",
    signif(got[[1L]], 3), "% per doubling,", signif(got[[2L]], 3), "% over range\n")
} else {
  cat("Workflow 60 outputs absent; skipping (run 60_fcg_steroid_gradient_bound.R)\n")
}
