# Canonical lipid names across lipidomics runs (Workflow 50, ../misc/data/metabolomics/lipid_crosswalk.csv).
# A lipid of any run that is the same chromatographic peak as an FCG liver lipid (same neutral
# formula, retention times within 0.10 min after the run-to-run RT map) carries that FCG lipid's
# name; every other lipid keeps its own name, made distinct ("name@experiment") when that name is
# an FCG name on a different peak. Join runs on these names, never on raw MS-DIAL names.
lipid_crosswalk_table <- function(path = "../misc/data/metabolomics/lipid_crosswalk.csv") {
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
# lipidomics inputs: first column "Metabolite name" holding crosswalked FCG-matrix
# names (CLASS(chains), so clean_lipid_data() leaves them unchanged), then one
# column per sample (see `columns` below).
#
# `columns` selects and orders the samples. It defaults to the column order of the retired
# ../misc/data/metabolomics/lipidomics_<date>transfections.csv file where one existed, so code written
# against those files keeps its layout (condition levels follow first appearance there). The
# 19 March round also has a neg2 well its analysis never used; the legacy order leaves it out.
LIPID_LEGACY_COLUMNS <- list(
  transfections_hepatocytes_20250319 = c("luc_rep1", "cyp2b9_rep1", "cyp2b13_rep1", "cyp2c38_rep1",
    "cyp2d9_rep1", "luc_rep2", "cyp2b9_rep2", "cyp2b13_rep2", "cyp2c38_rep2", "cyp2d9_rep2"),
  transfections_hepatocytes_20250325 = c("neg2_rep1", "sult3a1_rep1", "abcb1a_rep1", "cyp2a4_rep1",
    "mtmr11_rep1", "mindy3_rep1", "esco2_rep1", "kitl_rep1", "neg2_rep2", "sult3a1_rep2", "abcb1a_rep2",
    "cyp2a4_rep2", "mtmr11_rep2", "mindy3_rep2", "esco2_rep2", "kitl_rep2"),
  transfections_hepatocytes_20250423 = c("neg2_rep1", "cyp2b9_rep1", "cyp2c38_rep1", "cyp2d9_rep1",
    "sult3a1_rep1", "mtmr11_rep1", "neg2_rep2", "cyp2b9_rep2", "cyp2c38_rep2", "cyp2d9_rep2",
    "sult3a1_rep2", "mtmr11_rep2", "neg2_rep3", "cyp2b9_rep3", "cyp2c38_rep3", "cyp2d9_rep3",
    "sult3a1_rep3", "mtmr11_rep3", "neg2_rep4", "cyp2b9_rep4", "cyp2c38_rep4", "cyp2d9_rep4",
    "sult3a1_rep4", "mtmr11_rep4"))

lipid_crosswalk_wide <- function(experiment, root = "data/metabolomics", cw = lipid_crosswalk_table(),
                                 columns = LIPID_LEGACY_COLUMNS[[experiment]]) {
  d <- file.path(dirname(dirname(root)), "../misc/data/metabolomics", experiment)
  lip <- utils::read.csv(file.path(root, paste0(experiment, "_merged.csv")), check.names = FALSE,
    stringsAsFactors = FALSE)
  smp <- utils::read.csv(file.path(d, paste0(experiment, "_samples.csv")), check.names = FALSE,
    stringsAsFactors = FALSE)
  ids <- smp$sample_id
  if (!is.null(columns)) {
    if (!all(columns %in% ids)) stop(experiment, ": unknown sample ids: ",
      paste(setdiff(columns, ids), collapse = ", "), call. = FALSE)
    ids <- columns
  }
  if (!all(ids %in% names(lip))) stop(experiment, ": samples missing from the lipid table", call. = FALSE)
  out <- data.frame(`Metabolite name` = lipid_crosswalk_names(experiment, lip$lipid, cw = cw),
    lip[, ids, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  # Canonical CLASS(chains) names: no "|", class token directly followed by "(" (or no chains),
  # so clean_lipid_data() leaves them unchanged. An inner space can remain from MS-DIAL's
  # "(FA 18:0)" notation, as in the FCG matrix itself.
  stopifnot(!any(grepl("|", out[[1L]], fixed = TRUE)), !any(grepl("^[^ (]+ ", out[[1L]])))
  out
}
