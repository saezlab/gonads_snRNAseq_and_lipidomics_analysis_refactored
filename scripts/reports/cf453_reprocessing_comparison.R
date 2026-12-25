#!/usr/bin/env Rscript
# Figure 6 from independently reprocessed CF453 hepatocytes, compared with the published run.
#
# Each input is a directory holding the fresh outputs of Workflows 14, 15 and 16 as
# models/models.rds, direct/diet_analysis.rds and rewiring/ (see
# docs/workflow_plans/00d_wdsd_zonation_preprocessing.md, "Independent reprocessing").
# The published side is the tables from the original labels, kept under cf453_reprocessing/published_labels/.
#
# Writes: figure6_summary.csv (one row per number, one column per run), and for each run
# anchors_all_eligible_<name>.csv, class_shift_<name>.csv, network_pairs_<name>.csv
# and figure6i_published_pairs_<name>.csv.
# "Retained" follows scripts/reports/cf453_anchor_persistence.R: on the opposite diet the
# selected sex's PP-minus-PC t keeps its sign and stays larger than the other sex's.
# Give the published models as published=RUN_DIR to fill every row of the published column; the
# comparison with the tracked tables must then be exact.
# Usage: Rscript scripts/reports/cf453_reprocessing_comparison.R --output=FRESH_DIR NAME=RUN_DIR [NAME=RUN_DIR ...]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/core/cf453_diet_rewiring.R")

args <- commandArgs(TRUE)
usage <- "Usage: --output=FRESH_DIR NAME=RUN_DIR [NAME=RUN_DIR ...]"
if (length(args) < 2L || !all(grepl("^[^=]+=.+$", args)) || sum(startsWith(args, "--output=")) != 1L) stop(usage, call. = FALSE)
output <- analysis_assert_not_approved_output(sub("^--output=", "", args[startsWith(args, "--output=")]))
if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
runs <- args[!startsWith(args, "--output=")]
runs <- stats::setNames(sub("^[^=]*=", "", runs), sub("=.*$", "", runs))
published_root <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/published_labels"
read <- function(...) utils::read.csv(file.path(...), stringsAsFactors = FALSE)

effects <- function(run) {
  models <- readRDS(file.path(run, "models/models.rds"))
  direct <- readRDS(file.path(run, "direct/diet_analysis.rds"))
  all <- cfdr_anchors(models, direct)$eligibility
  all <- all[all$eligible, ]
  rna <- models$rna_results
  t_value <- function(sex, diet) {
    key <- paste(rna$gene, rna$contrast)
    rna$t[match(paste(all$gene, paste0("zone_", sex, "_", diet)), key)]
  }
  other_diet <- ifelse(all$anchor_diet == "SD", "WD", "SD")
  other_sex <- ifelse(all$sex == "female", "male", "female")
  all$own_t_opposite_diet <- t_value(all$sex, other_diet)
  all$other_sex_t_opposite_diet <- t_value(other_sex, other_diet)
  stopifnot(!anyNA(all$own_t_opposite_diet), !anyNA(all$other_sex_t_opposite_diet))
  all$retained <- sign(all$own_t_opposite_diet) == ifelse(all$zone == "PP", 1, -1) &
    abs(all$own_t_opposite_diet) > abs(all$other_sex_t_opposite_diet)
  all
}

retained_40 <- function(a) {
  other <- ifelse(a$anchor_diet == "SD", "WD", "SD")
  female <- ifelse(other == "SD", a$x_SD, a$x_WD)
  male <- ifelse(other == "SD", a$y_SD, a$y_WD)
  own <- ifelse(a$sex == "female", female, male)
  opposite <- ifelse(a$sex == "female", male, female)
  sign(own) == ifelse(a$zone == "PP", 1, -1) & abs(own) > abs(opposite)
}
selected_pairs <- function(d) d[d$row_type == "selected_edge", ]
selection <- function(a) paste(a$anchor_diet, a$context, a$gene)
pair <- function(e) paste(e$context, e$gene, e$lipid)

p_anchor <- read(published_root, "Fig6A_anchor_gene_shifts.csv")
p_class <- read(published_root, "Fig6B_lipid_class_shift.csv")
p_pair <- selected_pairs(read(published_root, "Fig6C_network_gain_loss.csv"))

dir.create(output, recursive = TRUE)
columns <- list()
for (name in names(runs)) {
  run <- runs[[name]]
  anchor <- read(run, "rewiring/source_data/Fig6A_anchor_gene_shifts.csv")
  class <- read(run, "rewiring/source_data/Fig6B_lipid_class_shift.csv")
  network <- selected_pairs(read(run, "rewiring/source_data/Fig6C_network_gain_loss.csv"))
  all <- effects(run)
  utils::write.csv(all, file.path(output, paste0("anchors_all_eligible_", name, ".csv")), row.names = FALSE, na = "")

  id <- function(d) paste(d$context, d$lipid_class)
  stopifnot(!anyDuplicated(id(class)), !anyDuplicated(id(p_class)))
  shared <- intersect(id(class), id(p_class))
  shift <- data.frame(id = shared, new = class$delta_percentage_points[match(shared, id(class))],
    published = p_class$delta_percentage_points[match(shared, id(p_class))])
  utils::write.csv(shift, file.path(output, paste0("class_shift_", name, ".csv")), row.names = FALSE)
  finite <- is.finite(shift$new) & is.finite(shift$published)

  # Correlations in the new run for the published Figure 6K pairs, whether or not they are selected again.
  # Correlations exist only for genes among the new run's 40 selections.
  edge_file <- file.path(run, c("rewiring/tables/edges.csv", "rewiring/source_data/cf453_rewiring_edges.csv"))
  edges <- read(edge_file[file.exists(edge_file)][1L])
  # WDSD_#### is the row number of the lipid table, so an ID names the same lipid only within one lipid intake.
  same_id <- match(p_pair$lipid, edges$lipid)
  if (anyNA(same_id) || !identical(p_pair$lipid_label, edges$lipid_label[same_id])) {
    stop("The published Figure 6K pairs and run '", name, "' number their lipids differently. Rebuild published_labels/ on the current ",
      "lipid table: Workflows 14 to 16 with --input-zonation=data/RNA/pseudobulk_csv/published_labels_wdsd_zonation/manifest.json", call. = FALSE)
  }
  at <- match(pair(p_pair), pair(edges))
  pairs <- data.frame(p_pair[c("context", "gene", "lipid")], published_SD = p_pair$r_SD, published_WD = p_pair$r_WD,
    new_SD = edges$r_SD[at], new_WD = edges$r_WD[at], selected_again = pair(p_pair) %in% pair(network))
  utils::write.csv(pairs, file.path(output, paste0("network_pairs_", name, ".csv")), row.names = FALSE, na = "")

  # The published Figure 6K pairs with the new correlations, in the format cf453_manuscript_panels.R --edges reads.
  panel_input <- read(published_root, "Fig6C_network_gain_loss.csv")
  chosen <- panel_input$row_type == "selected_edge"
  if (!anyNA(at)) {
    for (column in intersect(names(panel_input)[vapply(panel_input, is.numeric, logical(1L))], names(edges))) {
      panel_input[[column]][chosen] <- edges[[column]][at]
    }
    utils::write.csv(panel_input, file.path(output, paste0("figure6i_published_pairs_", name, ".csv")), row.names = FALSE, na = "")
  }

  r40 <- retained_40(anchor)
  genes <- unique(anchor[c("gene", "threeway_q")])
  columns[[name]] <- c(
    selections = nrow(anchor), selections_shared_with_published = sum(selection(anchor) %in% selection(p_anchor)),
    unique_genes = nrow(genes), threeway_genes_q_le_0.05 = sum(genes$threeway_q <= 0.05),
    retained = sum(r40), retained_selected_on_SD = sum(r40 & anchor$anchor_diet == "SD"),
    retained_selected_on_WD = sum(r40 & anchor$anchor_diet == "WD"),
    all_eligible_selections = nrow(all), all_eligible_genes = length(unique(all$gene)),
    all_eligible_on_SD = sum(all$anchor_diet == "SD"), all_eligible_retained = sum(all$retained),
    all_eligible_retained_percent = round(100 * mean(all$retained), 1),
    class_shift_estimates = sum(finite), class_shift_correlation = round(stats::cor(shift$new[finite], shift$published[finite]), 3),
    class_shift_same_direction_percent = round(100 * mean(sign(shift$new[finite]) == sign(shift$published[finite])), 1),
    network_pairs = nrow(network), network_pairs_shared_with_published = sum(pair(network) %in% pair(p_pair)),
    published_pairs_found = sum(!is.na(at)),
    published_pairs_same_direction = sum(sign(pairs$new_WD - pairs$new_SD) == sign(pairs$published_WD - pairs$published_SD), na.rm = TRUE))
}
r40 <- retained_40(p_anchor)
genes <- unique(p_anchor[c("gene", "threeway_q")])
published <- stats::setNames(rep(NA_real_, length(columns[[1L]])), names(columns[[1L]]))
published[c("selections", "unique_genes", "threeway_genes_q_le_0.05", "retained", "retained_selected_on_SD",
  "retained_selected_on_WD", "network_pairs")] <- c(nrow(p_anchor), nrow(genes), sum(genes$threeway_q <= 0.05), sum(r40),
  sum(r40 & p_anchor$anchor_diet == "SD"), sum(r40 & p_anchor$anchor_diet == "WD"), nrow(p_pair))
if (!"published" %in% names(columns)) columns <- c(list(published = published), columns)
summary <- data.frame(measure = names(columns[[1L]]), do.call(cbind, columns), row.names = NULL, check.names = FALSE)
utils::write.csv(summary, file.path(output, "figure6_summary.csv"), row.names = FALSE, na = "")
print(summary, row.names = FALSE)
