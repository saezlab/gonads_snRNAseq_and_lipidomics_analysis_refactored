# Canonical lipid names across lipidomics runs (Workflow 50, data/lipidomics/lipid_crosswalk.csv).
# A lipid of any run that is the same chromatographic peak as an FCG liver lipid (same neutral
# formula, retention times within 0.10 min after the run-to-run RT map) carries that FCG lipid's
# name; every other lipid keeps its own name, made distinct ("name@experiment") when that name is
# an FCG name on a different peak. Join runs on these names, never on raw MS-DIAL names.
lipid_crosswalk_table <- function(path = "data/lipidomics/lipid_crosswalk.csv") {
  cw <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(all(c("experiment", "lipid", "canonical_lipid", "canonical_matrix_name", "status") %in% names(cw)))
  cw
}

# lipids: Workflow 49 names ("SM 18:1;O2/14:0") of one experiment. Returns CLASS(chains) names
# as in the FCG matrix ("SM(18:1;O2/14:0)"), or the "canonical_lipid" form with matrix = FALSE.
lipid_crosswalk_names <- function(experiment, lipids, matrix = TRUE, cw = lipid_crosswalk_table()) {
  cw <- cw[cw$experiment == experiment, , drop = FALSE]
  if (!nrow(cw)) stop("No crosswalk rows for experiment ", experiment, call. = FALSE)
  m <- match(lipids, cw$lipid)
  if (anyNA(m)) stop(experiment, ": lipids missing from the crosswalk, e.g. ",
    paste(utils::head(lipids[is.na(m)], 3L), collapse = ", "), call. = FALSE)
  out <- if (matrix) cw$canonical_matrix_name[m] else cw$canonical_lipid[m]
  stopifnot(!anyDuplicated(out))
  out
}
