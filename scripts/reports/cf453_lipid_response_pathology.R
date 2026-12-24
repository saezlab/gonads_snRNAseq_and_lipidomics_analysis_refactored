#!/usr/bin/env Rscript
# Does the size of an animal's lipid response to Western diet follow its liver pathology?
#
# CF453: 7 mice per sex and diet, so 14 Western-diet animals. Sex drives both measures, so every test is
# stratified by sex. The scores and tests were fixed before any result was seen (15 December 2026).
#
# axis       (primary) position on the WD-minus-SD axis of the animal's own sex, 0 = SD mean, 1 = average WD
#            response; the axis is computed without the animal itself
# magnitude  root-mean-square distance from the same-sex SD mean
# Lipids are the 966 features of the Figure 6 models (log2, analytical QC CV <= 30%), scaled by their pooled within-group SD.
# Test: sum over sexes of the rank covariance with pathology; p from permuting pathology within sex (two-sided).
# Usage: Rscript scripts/reports/cf453_lipid_response_pathology.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/support_functions.R")
source("scripts/core/wdsd_intake.R")

lrp_scores <- function(x, sex, diet) {
  groups <- paste(sex, diet)
  residual <- x - t(apply(x, 1, function(v) stats::ave(v, groups)))
  z <- x / sqrt(rowSums(residual^2) / (ncol(x) - 4))
  wd <- which(diet == "WD")
  t(vapply(wd, function(i) {
    base <- rowMeans(z[, sex == sex[i] & diet == "SD"])
    others <- setdiff(which(sex == sex[i] & diet == "WD"), i)
    axis <- rowMeans(z[, others]) - base
    c(axis = sum((z[, i] - base) * axis) / sum(axis^2), magnitude = sqrt(mean((z[, i] - base)^2)))
  }, numeric(2)))
}

lrp_test <- function(score, outcome, sex, permutations = 99999L, seed = 20261215L) {
  ranked <- function(v) stats::ave(v, sex, FUN = function(u) {r <- rank(u); r - mean(r)})
  a <- ranked(score); b <- ranked(outcome)
  set.seed(seed)
  null <- replicate(permutations, sum(a * stats::ave(b, sex, FUN = sample)))
  rho <- function(s) stats::cor(score[sex == s], outcome[sex == s], method = "spearman")
  data.frame(n = length(score), rho_female = rho("female"), rho_male = rho("male"),
    rho_within_sex = sum(a * b) / sqrt(sum(a^2) * sum(b^2)),
    p_permutation = (1 + sum(abs(null) >= abs(sum(a * b)) - 1e-9)) / (permutations + 1))
}

lrp_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  input <- wp2_load_inputs()
  x <- input$lipid[rownames(input$lipid) %in% input$lipid_ledger$feature_id[input$lipid_ledger$keep_qc30], ]
  md <- input$metadata[match(colnames(x), input$metadata$mouse_id), ]
  ph <- utils::read.csv("data/cohorts/cf453/Mouse_phenotypes.csv", check.names = FALSE)
  ph <- ph[match(md$mouse_id, ph[["Cf, library index"]]), ]
  stopifnot(nrow(x) == 966L, ncol(x) == 28L, !anyNA(ph[["Composite pathology score"]]),
    all(tolower(ph$Group) == paste(md$sex, tolower(md$diet), sep = "-")), all(table(md$sex, md$diet) == 7L))
  # The composite is the sum of all seventeen scored items, not of the five that Mouse_phenotypes.csv carries.
  hp <- utils::read.csv("data/cohorts/cf453/Histopathology_scores.csv", check.names = FALSE)
  hp <- hp[match(md$mouse_id, hp[["Cf, library index"]]), ]
  hp_items <- hp[, grepl("\\(score\\)$", names(hp)), drop = FALSE]
  stopifnot("The seventeen-item histopathology panel is incomplete" = ncol(hp_items) == 17L,
    "A composite pathology score is not the sum of its seventeen items" =
      all(rowSums(hp_items, na.rm = TRUE) == hp[["Composite pathology score"]]),
    "Mouse_phenotypes.csv and Histopathology_scores.csv disagree on the composite" =
      all(hp[["Composite pathology score"]] == ph[["Composite pathology score"]]),
    "Mouse_phenotypes.csv and Histopathology_scores.csv disagree on a scored item" =
      all(vapply(intersect(names(ph), names(hp_items)),
        function(k) all(ph[[k]] == hp_items[[k]]), logical(1))))
  wd <- md$diet == "WD"; sex <- md$sex[wd]
  class <- sub("\\(.*$", "", input$lipid_ledger$canonical_lipid[match(rownames(x), input$lipid_ledger$feature_id)])
  storage <- class %in% c("TG", "DG", "CE")
  all_lipids <- lrp_scores(x, md$sex, md$diet)
  no_storage <- lrp_scores(x[!storage, ], md$sex, md$diet)
  pathology <- ph[["Composite pathology score"]][wd]
  steatosis <- ph[["Macrovesicular steatosis (score)"]][wd] + ph[["Microvesicular steatosis (score)"]][wd]
  weight <- ph[["Body weight (g)"]][wd]
  adjust <- function(v) stats::residuals(stats::lm(v ~ sex * weight))
  d <- data.frame(mouse_id = md$mouse_id[wd], sex, pathology, steatosis, body_weight = weight,
    axis = all_lipids[, "axis"], magnitude = all_lipids[, "magnitude"],
    axis_without_storage_lipids = no_storage[, "axis"])
  tests <- rbind(
    cbind(test = "primary: axis vs pathology", lrp_test(d$axis, pathology, sex)),
    cbind(test = "magnitude vs pathology", lrp_test(d$magnitude, pathology, sex)),
    cbind(test = "axis without TG, DG, CE vs pathology", lrp_test(d$axis_without_storage_lipids, pathology, sex)),
    cbind(test = "axis without TG, DG, CE vs pathology minus steatosis", lrp_test(d$axis_without_storage_lipids, pathology - steatosis, sex)),
    cbind(test = "axis vs body weight", lrp_test(d$axis, weight, sex)),
    cbind(test = "body weight vs pathology", lrp_test(weight, pathology, sex)),
    cbind(test = "axis vs pathology, both adjusted for body weight within sex", lrp_test(adjust(d$axis), adjust(pathology), sex)))
  loo <- do.call(rbind, lapply(seq_len(nrow(d)), function(i)
    cbind(left_out = d$mouse_id[i], lrp_test(d$axis[-i], pathology[-i], sex[-i], 9999L))))
  cat("storage lipids:", sum(storage), "of", nrow(x), "\n"); print(d, digits = 3); print(tests, digits = 3)
  cat("pooled Spearman ignoring sex (not a test of the question):", stats::cor(d$axis, pathology, method = "spearman"), "\n")
  print(loo, digits = 3)
  if (validate) return(invisible(tests))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(output, recursive = TRUE)
  utils::write.csv(d, file.path(output, "per_animal.csv"), row.names = FALSE)
  utils::write.csv(tests, file.path(output, "tests.csv"), row.names = FALSE)
  utils::write.csv(loo, file.path(output, "leave_one_out.csv"), row.names = FALSE)
}
if (sys.nframe() == 0L) lrp_run()
