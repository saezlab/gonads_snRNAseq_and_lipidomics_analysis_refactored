#!/usr/bin/env Rscript
# Every eligible Figure S20C anchor selection, and whether it is retained on the opposite diet.
#
# Figure S20C draws 40 selections: the five strongest eligible genes per diet, sex and zone.
# scripts/reports/cf453_anchor_persistence.R scores those 40. This script lifts the limit of
# five and scores every selection that passes the same eligibility gates, which is where the
# "299 of 357 (84%)" of the Figure S20C text comes from.
#
# Eligibility is not redefined here: cfdr_anchors() in scripts/core/cf453_diet_rewiring.R is
# the one definition, and its $eligibility table is taken unchanged. "Retained" follows
# cf453_anchor_persistence.R: on the opposite diet the selected sex's PP-minus-PC statistic
# keeps the sign of the selected zone and stays larger in magnitude than the other sex's.
# The per-selection statistics come from the model object, which also fixes the direction.
#
# Inputs are the Workflow 14 and Workflow 15 model objects. They are fitted from the tracked
# pseudobulk exports and are not themselves committed, so both are named on the command line
# or taken from the current release:
#   Rscript scripts/workflows/14_cf453_standalone_figure6.R --models-only --output=RUN/models
#   Rscript scripts/workflows/15_cf453_diet_impact_figure6.R --models-only \
#     --parent=RUN/models/models.rds --output=RUN/direct
# cfdr_anchors() needs both: the eligibility gates come from the Workflow 14 contrasts, and
# the Workflow 15 object is required by its anchor table, which this script does not use.
#
# Writes tables/anchors_all_eligible_rebuilt.csv, one row per eligible selection.
# Usage: Rscript scripts/reports/cf453_anchor_eligibility.R --output=FRESH_DIR [--parent=FILE] [--direct=FILE]
#        Rscript scripts/reports/cf453_anchor_eligibility.R --validate-only [--parent=FILE] [--direct=FILE]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/core/cf453_diet_rewiring.R")

ae_eligible <- function(models, direct) {
  all <- cfdr_anchors(models, direct)$eligibility
  all <- all[all$eligible, ]
  rna <- models$rna_results
  key <- paste(rna$gene, rna$contrast)
  t_value <- function(sex, diet) rna$t[match(paste(all$gene, paste0("zone_", sex, "_", diet)), key)]
  other_diet <- ifelse(all$anchor_diet == "SD", "WD", "SD")
  other_sex <- ifelse(all$sex == "female", "male", "female")
  all$own_t_opposite_diet <- t_value(all$sex, other_diet)
  all$other_sex_t_opposite_diet <- t_value(other_sex, other_diet)
  stopifnot(!anyNA(all$own_t_opposite_diet), !anyNA(all$other_sex_t_opposite_diet))
  all$retained <- sign(all$own_t_opposite_diet) == ifelse(all$zone == "PP", 1, -1) &
    abs(all$own_t_opposite_diet) > abs(all$other_sex_t_opposite_diet)
  all
}

ae_run <- function(args = commandArgs(TRUE)) {
  if (!all(grepl("^--((output|parent|direct)=.+|validate-only)$", args))) {
    stop("Usage: --output=FRESH_DIR | --validate-only  [--parent=FILE] [--direct=FILE]", call. = FALSE)
  }
  validate <- "--validate-only" %in% args
  option <- function(name, default) {
    hit <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(hit) > 1L) stop("Duplicate option: ", name, call. = FALSE)
    if (length(hit)) sub("^[^=]+=", "", hit[[1L]]) else default
  }
  output <- option("output", NULL)
  if (validate == !is.null(output)) stop("Give either --output=FRESH_DIR or --validate-only.", call. = FALSE)
  parent <- option("parent", analysis_current("cf453_models/models.rds"))
  direct_path <- option("direct", analysis_current("cf453_direct_diet/diet_analysis.rds"))
  for (path in c(parent, direct_path)) {
    if (!file.exists(path)) {
      stop("Missing model object: ", path, "\nFit it from the tracked pseudobulks with Workflows 14 and 15; ",
           "see the usage lines at the top of this script.", call. = FALSE)
    }
  }

  all <- ae_eligible(readRDS(parent), readRDS(direct_path))
  genes <- length(unique(all$gene))
  cat(sprintf("%d eligible selections, %d genes, %d retained (%.0f%%); %d selected on SD, %d on WD\n",
    nrow(all), genes, sum(all$retained), 100 * mean(all$retained),
    sum(all$anchor_diet == "SD"), sum(all$anchor_diet == "WD")))
  # The counts the Figure S20C text reports. A change in the pseudobulks fails here rather than
  # silently rewriting a number the manuscript quotes.
  stopifnot("Figure S20C text: 357 eligible selections" = nrow(all) == 357L,
            "Figure S20C text: 312 genes" = genes == 312L,
            "Figure S20C text: 299 retained" = sum(all$retained) == 299L,
            "Figure S20C text: 178 selected on SD" = sum(all$anchor_diet == "SD") == 178L,
            "Figure S20C text: 179 selected on WD" = sum(all$anchor_diet == "WD") == 179L)
  if (validate) return(invisible(all))

  output <- analysis_assert_not_approved_output(output)
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  utils::write.csv(all, file.path(output, "tables", "anchors_all_eligible_rebuilt.csv"), row.names = FALSE, na = "")
  inputs <- c(parent = parent, direct = direct_path)
  utils::write.csv(data.frame(role = names(inputs), path = unname(inputs),
      sha256 = vapply(inputs, function(p) digest::digest(p, file = TRUE, algo = "sha256"), character(1L)),
      row.names = NULL),
    file.path(output, "input_provenance.csv"), row.names = FALSE)
  message("Wrote the eligible anchor selections to ", output)
  invisible(all)
}

if (sys.nframe() == 0L) ae_run()
