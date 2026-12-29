# Shared FCG liver reference for the published lipidome comparisons.
source("scripts/core/data_loading.R", local = TRUE)

lipid_sum_composition <- function(lipid_class, body) {
  chains <- regmatches(body, gregexpr("[0-9]+:[0-9]+", body))[[1L]]
  if (!length(chains)) return(NA_character_)
  carbons <- sum(as.integer(sub(":.*", "", chains)))
  bonds <- sum(as.integer(sub(".*:", "", chains))) + grepl("^P-", body)
  oxygen <- regmatches(body, regexpr(";O[0-9]", body))
  if (length(oxygen)) {
    oxygen <- as.integer(sub(";O", "", oxygen)) +
      grepl("/[0-9]+:[0-9]+;O($|[^0-9])", body) + grepl("\\(2OH\\)", body)
    return(sprintf("%s %d:%d;O%d", lipid_class, carbons, bonds, oxygen))
  }
  ether <- if (grepl("^[OP]-", body)) "O-" else ""
  oxygen <- if (grepl(";O", body, fixed = TRUE)) ";O" else ""
  sprintf("%s %s%d:%d%s", lipid_class, ether, carbons, bonds, oxygen)
}

fcg_lipidome_inputs <- function() {
  c(lipids = "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv", overview = "data/Suppl_Table_1_OverviewData.xlsx",
    "rna-metadata" = "data/RNA/meta_data_df.csv",
    "fcg-reference" = analysis_current("01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"))
}

fcg_lipid_effect_fit <- function(abundance, roster) {
  stopifnot(identical(colnames(abundance), roster$sample), all(is.finite(abundance)), all(abundance > 0))
  gonad <- factor(roster$gonadal_type, levels = c("Ovaries", "Testes"))
  design <- followup_cell_design(gonad)
  contrast <- limma::makeContrasts(contrasts = "Testes - Ovaries", levels = design)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(log2(abundance), design), contrast))
  data.frame(lipid = rownames(abundance), fcg_log2FC = fit$coefficients[, 1L],
    fcg_t = fit$t[, 1L], fcg_p = fit$p.value[, 1L], row.names = NULL)
}

fcg_lipidome_reference <- function(paths) {
  raw <- load_lipidomic_data(paths[["lipids"]], log_transform = FALSE, verbose = FALSE)
  roster <- load_metadata(paths[["overview"]], verbose = FALSE)
  rna_mice <- gsub("-", "_", utils::read.csv(paths[["rna-metadata"]])$sample_name)
  stopifnot(!anyDuplicated(names(raw)), !anyDuplicated(rownames(raw)), !anyDuplicated(roster$sample),
    !anyNA(roster$sample), length(rna_mice) > 0L, !anyNA(rna_mice))
  roster <- roster[roster$sample %in% names(raw) & roster$sample %in% rna_mice, c("sample", "gonadal_type", "group")]
  raw <- as.matrix(raw[, roster$sample])
  gonad <- factor(roster$gonadal_type, levels = c("Ovaries", "Testes"))
  stopifnot(ncol(raw) == 43L, !anyNA(gonad), identical(as.integer(table(gonad)), c(21L, 22L)))

  saved <- new.env(parent = emptyenv())
  load(paths[["fcg-reference"]], envir = saved)
  released <- saved$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
  feature_fit <- fcg_lipid_effect_fit(raw, roster)
  pos <- match(feature_fit$lipid, released$ID)
  stopifnot(length(released$ID) == nrow(raw), !anyDuplicated(released$ID), !anyNA(pos))
  fit_delta <- max(abs(feature_fit$fcg_log2FC - released$logFC[pos]))
  if (!is.finite(fit_delta) || fit_delta >= 1e-8) {
    stop("FCG feature effects disagree with the released Workflow 03 contrast. Maximum log2 difference: ",
      format(fit_delta, digits = 5), call. = FALSE)
  }
  message("FCG raw lipid ", paste(class(raw), collapse = "/"), " (", nrow(raw), " × ", ncol(raw),
    "): first mice ", paste(utils::head(colnames(raw), 3L), collapse = ", "), "; maximum Workflow 03 log2 difference ",
    format(fit_delta, digits = 5))

  feature <- rownames(raw)
  classes <- sub("\\(.*", "", feature)
  body <- sub("^[^(]*\\((.*)\\)$", "\\1", feature)
  key <- mapply(lipid_sum_composition, classes, body, USE.NAMES = FALSE)
  kept <- !is.na(key)
  summed <- rowsum(raw[kept, , drop = FALSE], factor(key[kept]), reorder = TRUE)
  fit <- fcg_lipid_effect_fit(summed, roster)
  fit$n_fcg_features <- as.integer(table(key[kept])[fit$lipid])
  list(fit = fit, summed = summed, raw = raw, roster = roster,
    classes = ifelse(grepl("^[OP]-", body), paste(classes, "O-"), classes),
    audit = data.frame(fcg_features = nrow(raw), fcg_mice = ncol(raw),
      fcg_sum_compositions = nrow(summed), max_workflow03_log2_difference = fit_delta))
}
