#!/usr/bin/env Rscript
# Persistence of the 40 Figure 6 anchor selections on the opposite diet.
#
# The manuscript (Figure 6 Results) reports that 33 of 40 selections - all 20
# chosen on standard diet and 13 of 20 chosen on Western diet - retained both
# the sex bias and the zonal assignment of their sex polarisation on the
# opposite diet, and that 10 of the 35 genes show a direct diet x sex x zone
# interaction at BH q <= 0.05. Rule (docs/workflow_plans/16_cf453_diet_rewiring_figure6.md,
# "Persistence of the 40 anchor selections"): on the opposite diet the
# selected sex's PP-minus-PC effect keeps the sign of the selected zone and
# stays larger in magnitude than the other sex's.
#
# Input: Workflow 16 source data for Figure 6A (tracked). Output: one row per
# selection plus a summary, under results/current/06_*/anchor_persistence/.
# Usage: Rscript scripts/reports/cf453_anchor_persistence.R --output=FRESH_DIR | --validate-only
source("scripts/config/analysis_release.R")
AP_INPUT <- "results/current/07_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv"

ap_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  a <- utils::read.csv(AP_INPUT, stringsAsFactors = FALSE)
  stopifnot(nrow(a) == 40L, all(a$zone %in% c("PP", "PC")), all(a$anchor_diet %in% c("SD", "WD")))
  other <- ifelse(a$anchor_diet == "SD", "WD", "SD")
  pick <- function(f, m) ifelse(other == "SD", f(a$x_SD, a$y_SD), f(a$x_WD, a$y_WD))
  own <- ifelse(a$sex == "female", pick(function(x, y) x), pick(function(x, y) y))
  opp <- ifelse(a$sex == "female", pick(function(x, y) y), pick(function(x, y) x))
  a$opposite_diet <- other
  a$own_effect_opposite_diet <- own
  a$other_sex_effect_opposite_diet <- opp
  a$retained <- sign(own) == ifelse(a$zone == "PP", 1, -1) & abs(own) > abs(opp)
  g <- unique(a[, c("gene", "threeway_q")])
  summary <- data.frame(
    id = c("selections", "retained", "retained_selected_on_SD", "selected_on_SD", "retained_selected_on_WD", "selected_on_WD",
      "retained_sign_only", "unique_genes", "genes_threeway_q_le_0.05"),
    value = c(nrow(a), sum(a$retained), sum(a$retained & a$anchor_diet == "SD"), sum(a$anchor_diet == "SD"),
      sum(a$retained & a$anchor_diet == "WD"), sum(a$anchor_diet == "WD"),
      sum(sign(own) == ifelse(a$zone == "PP", 1, -1)), nrow(g), sum(g$threeway_q <= 0.05)))
  print(summary, row.names = FALSE)
  v <- stats::setNames(summary$value, summary$id)
  stopifnot(v[["retained"]] == 33, v[["retained_selected_on_SD"]] == 20, v[["retained_selected_on_WD"]] == 13,
    v[["unique_genes"]] == 35, v[["genes_threeway_q_le_0.05"]] == 10)
  if (validate) return(invisible(summary))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  utils::write.csv(a, file.path(output, "tables", "anchor_persistence_per_selection.csv"), row.names = FALSE, na = "")
  utils::write.csv(summary, file.path(output, "tables", "anchor_persistence_summary.csv"), row.names = FALSE)
  utils::write.csv(data.frame(path = AP_INPUT, sha256 = digest::digest(AP_INPUT, file = TRUE, algo = "sha256")),
    file.path(output, "input_provenance.csv"), row.names = FALSE)
  message("Wrote anchor persistence to ", output)
}

if (sys.nframe() == 0L) ap_run()
