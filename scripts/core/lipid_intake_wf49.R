# One experiment's Workflow 49 lipid table in the layout the older per-cohort intakes were written
# against (22 Dec 2026, task 28/30, option 1: deduplicated lipids + crosswalk names everywhere).
#
# Returns one row per compound (Workflow 49: both ion modes merged, same annotation or same formula
# co-eluting folded together, values from the most intense QC ion; internal standards,
# isotope-labelled features and non-lipids removed) with
#   - the legacy MS-DIAL columns "Alignment ID", "Metabolite name", "Adduct type", "Ontology",
#     "Average Rt(min)", "Average Mz", "Formula", "Fill %" (from the curated export of the chosen ion),
#   - ion_mode, workflow49_lipid, workflow49_class, n_features_merged, qc_cv_percent (Workflow 49),
#   - canonical_lipid: the Workflow 50 crosswalk name (an FCG lipid's name when it is the same peak),
#   - one column per sample (sample_id) and one per QC injection of the chosen ion's export.
# Alignment IDs are only unique within an ion mode; join on ion_mode + "Alignment ID".
lipid_intake_wf49 <- function(experiment, root = ".") {
  tables <- file.path(root, "data/metabolomics")
  d <- file.path(root, "../misc/data/metabolomics", experiment)
  lip <- utils::read.csv(file.path(tables, paste0(experiment, "_merged.csv")), check.names = FALSE,
    stringsAsFactors = FALSE, colClasses = c(alignment_id = "character"))
  smp <- utils::read.csv(file.path(d, paste0(experiment, "_samples.csv")), check.names = FALSE,
    stringsAsFactors = FALSE)
  cw_env <- new.env()
  sys.source(file.path(root, "scripts/core/lipid_crosswalk.R"), envir = cw_env)
  cw <- cw_env$lipid_crosswalk_table(file.path(root, "../misc/data/metabolomics/lipid_crosswalk.csv"))
  qc_names <- NULL
  extra <- do.call(rbind, lapply(c("neg", "pos"), function(m) {
    inj <- utils::read.csv(file.path(d, paste0(experiment, "_", m, "_injections.csv")), stringsAsFactors = FALSE)
    qc <- inj$column[toupper(inj$class) == "QC" | toupper(inj$file_type) == "QC"]
    if (is.null(qc_names)) qc_names <<- qc
    if (!identical(qc, qc_names)) stop(experiment, ": the two ion modes have different QC injections", call. = FALSE)
    e <- utils::read.csv(file.path(tables, paste0(experiment, "_", m, ".csv")), check.names = FALSE,
      stringsAsFactors = FALSE, colClasses = c(`Alignment ID` = "character"))
    data.frame(key = paste(m, e[["Alignment ID"]]), `Fill %` = e[["Fill %"]], e[, qc, drop = FALSE],
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
  k <- match(paste(lip$ion_mode, lip$alignment_id), extra$key)
  if (anyNA(k)) stop(experiment, ": Workflow 49 rows without their export feature", call. = FALSE)
  out <- data.frame(`Alignment ID` = lip$alignment_id, ion_mode = lip$ion_mode,
    `Metabolite name` = lip$metabolite_name, `Adduct type` = lip$adduct, Ontology = lip$ontology,
    `Average Rt(min)` = lip$rt_min, `Average Mz` = lip$mz, Formula = lip$formula,
    `Fill %` = extra[["Fill %"]][k], workflow49_lipid = lip$lipid, workflow49_class = lip$class,
    n_features_merged = lip$n_features_merged, qc_cv_percent = lip$qc_cv_percent,
    canonical_lipid = cw_env$lipid_crosswalk_names(experiment, lip$lipid, cw = cw),
    lip[, smp$sample_id, drop = FALSE], extra[k, qc_names, drop = FALSE],
    check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  attr(out, "samples") <- smp$sample_id
  attr(out, "qc_columns") <- qc_names
  out
}
