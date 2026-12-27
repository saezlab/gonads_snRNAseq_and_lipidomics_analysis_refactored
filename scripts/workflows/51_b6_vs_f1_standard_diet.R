#!/usr/bin/env Rscript
# Workflow 51 - does the standard-diet lipid sex difference of Figure 7 survive in pure C57BL/6J?
#
# Figure 7 and Figure S19 rest on CF453, a 38-week-old F1 hybrid cohort on standard or Western
# diet. A reviewer can answer that its standard-diet sex differences are an artefact of the F1
# background or of the age rather than of sex. CSB343 is an independent 38-week-old pure
# C57BL/6J liver lipidome - six females and six males, standard diet only, supplied by Janvier
# and measured in its own batch. This workflow asks whether the same lipids differ by sex in the
# same direction there, and draws the two supplementary panels that report the answer.
#
# It is a numbered workflow and not a loose report because Figures S19F and S19G are canonical
# manuscript panels, and the repository requires every canonical panel to name a numbered
# workflow that produces its data (scripts/maintenance/build_analysis_index.py, "Canonical panel
# requires an indexed workflow producer"). The analysis and the drawing were written first as
# scripts/reports/b6_vs_f1_standard_diet_sex_bias.R and
# scripts/reports/b6_vs_f1_standard_diet_panels.R, and this workflow runs exactly those two, in
# that order, with no second copy of either the method or the geometry:
#
#   1. b6_vs_f1_standard_diet_sex_bias.R writes the ten comparison tables. Agreement is tested by
#      enumerating all choose(12, 6) = 924 relabellings of the B6 sex labels; a binomial test is
#      never used, because the lipids are strongly correlated and its independence assumption
#      fails. The header of that script states the method and the limits in full.
#   2. b6_vs_f1_standard_diet_panels.R draws Figures S19F and S19G from those tables and nothing
#      else. It recomputes no statistic and asserts that what it draws is still the saved result.
#
# WHAT THIS WORKFLOW DOES NOT CLAIM. Direction is comparable between the two cohorts; effect size
# is not, because they are different batches on different genetic backgrounds. CSB343 has no
# Western-diet arm, so nothing here tests whether Western diet widens the sex difference. The
# direction agreement is 222 of 310 (71.6%) at permutation p = 0.131, which is not significant,
# and the panels say the direction is reproduced, not that an F1 artefact is excluded.
#
# Usage:
#   Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --output=FRESH_DIRECTORY
#   Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/reports/b6_vs_f1_standard_diet_sex_bias.R")
source("scripts/reports/b6_vs_f1_standard_diet_panels.R")

# The folder the run promotes into, so a run directory has the shape of results/current.
BVW_SECTION <- "06_western_diet_and_gene_lipid_circuitry"
BVW_FOLDER <- "b6_vs_f1_standard_diet"

run_b6_vs_f1_standard_diet <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --output=FRESH_DIRECTORY | --validate-only"
  if (identical(args, "--validate-only")) return(invisible(bvf_run("--validate-only")))
  if (length(args) != 1L || !grepl("^--output=.+$", args)) stop(usage, call. = FALSE)
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  result <- file.path(output, BVW_SECTION, BVW_FOLDER)

  # Step 1: the comparison itself, into the folder results/current already carries.
  bvf_run(paste0("--output=", result))

  # Step 2: the panels, drawn from the tables just written rather than from the promoted copy, so
  # a run that changed a number cannot draw the old one. bvp_run() publishes into a fresh
  # directory of its own, so its panels/ and source_data/ are moved in beside the tables; its
  # input_sha256.csv would only hash the three tables above and is dropped with the staging
  # folder, and its sessionInfo.txt is the same session as step 1's.
  staging <- paste0(result, ".panels")
  bvp_run(c(paste0("--output=", staging), paste0("--input=", result)))
  for (folder in c("panels", "source_data"))
    if (!file.rename(file.path(staging, folder), file.path(result, folder)))
      stop("Could not move ", folder, " beside the comparison tables", call. = FALSE)
  unlink(staging, recursive = TRUE)

  drawn <- list.files(file.path(result, "panels"), pattern = "[.]pdf$")
  stopifnot("Workflow 51 did not draw both supplementary panels" =
    setequal(drawn, c("FigureS19F.pdf", "FigureS19G.pdf")))
  message("Wrote the B6-versus-F1 standard-diet comparison and Figures S19F and S19G to ", result)
  invisible(result)
}

if (sys.nframe() == 0L) run_b6_vs_f1_standard_diet()
