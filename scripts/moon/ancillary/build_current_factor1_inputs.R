#!/usr/bin/env Rscript
# Factor 1 inputs for MOON from the current MOFA model (one row per lipid, Workflow 49).
# Same mapping and orientation rules as the frozen bundle (retired map_factor1_inputs.R and
# prepare_expanded_factor1_mapping.py): the audited feature -> node assignments are reused, so no
# lipid is newly identified here. A feature whose name is not in the audited panel stays unmapped.
# Usage: Rscript scripts/moon/ancillary/build_current_factor1_inputs.R --output=NEW_DIRECTORY
options(stringsAsFactors = FALSE, digits = 17)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, grepl("^--output=.+", args), file.exists("AGENTS.md"))
source("scripts/moon/moon_safe_helpers.R"); source("scripts/moon/lib/workflow.R")
out <- moon_new_output(sub("^--output=", "", args))
frozen_dir <- "miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs"
paths <- c(weights = "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/main_model_RNA_lipid_weight.RData",
  frozen = file.path(frozen_dir, "factor1_inputs.rds"), lipid_statistics = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData",
  inventory = "results/causal_modelling/cosmos_mouse_pkn_expanded_species/measured_product_candidate_inventory.csv",
  expanded = "results/causal_modelling/factor1_tf_to_lipid_expanded_species/inputs/input_mapping.csv")
frozen <- readRDS(paths[["frozen"]])
e <- new.env(); load(paths[["weights"]], envir = e)
view <- function(name) { x <- e$weights[[name]][, "Factor1"]; stats::setNames(as.numeric(x), sub(paste0("_", name, "$"), "", names(x))) }
lipid <- view("lipidomic"); rna <- view("Hepatocytes"); tf <- view("Hepatocytes_TFs")
stopifnot(!anyDuplicated(names(lipid)), all(is.finite(lipid)), all(lipid != 0),
  setequal(names(rna), names(frozen$original_hepatocyte_gene_weight)), setequal(names(tf), names(frozen$original_tf_activity)))
# Orientation: testes-positive. The RNA loadings of the frozen, testes-positive bundle fix the sign.
r_rna <- stats::cor(rna[names(frozen$original_hepatocyte_gene_weight)], unname(frozen$original_hepatocyte_gene_weight) * frozen$orientation$multiplier)
multiplier <- sign(r_rna); stopifnot(abs(r_rna) > .99)
s <- new.env(); load(paths[["lipid_statistics"]], envir = s)
fit <- s$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
r_lipid <- stats::cor(lipid[fit$ID] * multiplier, fit$t); stopifnot(all(fit$ID %in% names(lipid)), r_lipid > .5)
mapping <- frozen$mapping; mapping$included <- as.logical(mapping$included)
unknown <- setdiff(names(lipid), mapping$feature)
mapping <- mapping[mapping$feature %in% names(lipid), ]
# frozen rule: two measured lipids on one node are both left out. With one row per lipid some
# of those conflicts no longer exist; the rule is applied again to the lipids that remain.
conflict_reason <- "multiple_measured_features_for_same_node"
candidate <- mapping$included | mapping$exclusion_reason %in% conflict_reason
per_node <- tapply(mapping$feature[candidate], mapping$node_id[candidate], function(x) length(unique(x)))
clash <- candidate & mapping$node_id %in% names(per_node)[per_node > 1L]
released <- mapping$feature[candidate & !clash & !mapping$included]
mapping$included <- candidate & !clash; mapping$exclusion_reason[mapping$included] <- ""; mapping$exclusion_reason[clash] <- conflict_reason
mapping$raw_weight <- unname(lipid[mapping$feature]); mapping$oriented_weight <- mapping$raw_weight * multiplier
used <- mapping[mapping$included, ]
bundle <- frozen
gene <- function(x) stats::setNames(unname(x) * multiplier, paste0("Gene__", names(x)))
bundle$tf_activity <- gene(tf)[names(frozen$tf_activity)]
bundle$hepatocyte_gene_weight <- gene(rna)[names(frozen$hepatocyte_gene_weight)]
bundle$lipid_weight <- stats::setNames(used$oriented_weight, used$node_id)
bundle$mapping <- mapping; bundle$original_tf_activity <- tf; bundle$original_lipid_weight <- lipid; bundle$original_hepatocyte_gene_weight <- rna
bundle$orientation$multiplier <- multiplier; bundle$orientation$saved_coordinate_group_means <- NULL
bundle$orientation$check <- list(r_rna_loadings_with_frozen_bundle = r_rna, r_lipid_weights_with_gonadal_t = r_lipid)
bundle$tf_statistics <- NULL
bundle$source_manifest <- data.frame(path = unname(paths), md5 = unname(tools::md5sum(paths)))
invisible(lapply(bundle[c("tf_activity", "lipid_weight", "hepatocyte_gene_weight")], moon_vector_check))
saveRDS(bundle, file.path(out, "factor1_inputs.rds"))
moon_write_csv(mapping, file.path(out, "factor1_lipid_node_mapping.csv"))
# expanded species: accepted nodes first, then the audited one-to-one measured products
inv <- utils::read.csv(paths[["inventory"]], check.names = FALSE)
inv <- inv[inv$overlay == "chain_compatible" & as.logical(inv$has_product_candidate) & inv$feature_id %in% names(lipid), ]
add <- setdiff(inv$feature_id, used$feature)
x <- rbind(data.frame(node_id = used$node_id, feature_id = used$feature, mapping_method = "preserve_frozen_accepted_node"),
  data.frame(node_id = paste0("Metab__MeasuredLipid:", add, "_unknown"), feature_id = add, mapping_method = "new_one_to_one_measured_lipid_product"))
x$weight <- unname(lipid[x$feature_id]) * multiplier
products <- strsplit(inv$product_nodes[match(add, inv$feature_id)], "|", fixed = TRUE)
stopifnot(!anyDuplicated(x$node_id), !anyDuplicated(x$feature_id), all(mapply(`%in%`, paste0("Metab__MeasuredLipid:", add, "_unknown"), products)))
moon_write_csv(x, file.path(out, "input_mapping.csv"))
before <- utils::read.csv(paths[["expanded"]], check.names = FALSE)
audit <- list(lipids = length(lipid), names_not_in_audited_panel = unknown, mapped_observations = nrow(used), mapped_observations_frozen = sum(as.logical(frozen$mapping$included)),
  released_by_deduplication = released, expanded_observations = nrow(x), expanded_observations_frozen = nrow(before),
  expanded_lost = setdiff(before$feature_id, x$feature_id), expanded_gained = setdiff(x$feature_id, before$feature_id),
  orientation = bundle$orientation$check, tf_activity_r_with_frozen = stats::cor(bundle$tf_activity, frozen$tf_activity),
  tfs_over_2 = c(frozen = sum(abs(frozen$tf_activity) > 2), current = sum(abs(bundle$tf_activity) > 2)))
jsonlite::write_json(audit, file.path(out, "input_audit.json"), pretty = TRUE, auto_unbox = TRUE, digits = 8)
utils::write.csv(bundle$source_manifest, file.path(out, "input_source_manifest.csv"), row.names = FALSE)
cat(readLines(file.path(out, "input_audit.json")), sep = "\n")
