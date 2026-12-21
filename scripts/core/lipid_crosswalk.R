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

# One experiment's Workflow 49 lipid table in the wide layout of the historical
# data/metabolomics/*.csv inputs: first column "Metabolite name" holding crosswalked FCG-matrix
# names (CLASS(chains), no spaces or "|", so clean_lipid_data() leaves them unchanged), then one
# column per sample_id of the experiment's samples.csv, in that file's order.
lipid_crosswalk_wide <- function(experiment, root = "data/lipidomics", cw = lipid_crosswalk_table()) {
  d <- file.path(root, experiment)
  lip <- utils::read.csv(file.path(d, paste0(experiment, "_lipids.csv")), check.names = FALSE,
    stringsAsFactors = FALSE)
  smp <- utils::read.csv(file.path(d, paste0(experiment, "_samples.csv")), check.names = FALSE,
    stringsAsFactors = FALSE)
  ids <- smp$sample_id
  if (!all(ids %in% names(lip))) stop(experiment, ": samples missing from the lipid table", call. = FALSE)
  out <- data.frame(`Metabolite name` = lipid_crosswalk_names(experiment, lip$lipid, cw = cw),
    lip[, ids, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(!any(grepl("[ |]", out[[1L]])))
  out
}
