# Eight-group hormone replacement fits (S8C–D and Table S10).
gdx_hormone_group_sizes <- c(f_g_e = 6L, f_g_t = 6L, f_g_v = 5L, f_s_v = 6L,
  m_g_e = 3L, m_g_t = 4L, m_g_v = 4L, m_s_v = 4L)
gdx_hormone_contrasts <- c(m_gdx_vs_sham = "m_g_v - m_s_v", f_gdx_vs_sham = "f_g_v - f_s_v",
  m_testo_vs_veh = "m_g_t - m_g_v", m_e2_vs_veh = "m_g_e - m_g_v",
  f_testo_vs_veh = "f_g_t - f_g_v", f_e2_vs_veh = "f_g_e - f_g_v", sham_sex = "m_s_v - f_s_v")

gdx_hormone_roster <- function(meta) {
  msp_require(meta, c("sequencing_name", "group", "pump_status"))
  meta <- meta[!is.na(meta$sequencing_name), ]
  id <- gsub("-", "_", meta$sequencing_name)
  group <- gsub("-", "_", meta$group)
  pump <- tolower(trimws(meta$pump_status))
  stopifnot(!anyDuplicated(id), all(grepl("^csb177_[1-9][0-9]*$", id)), all(group %in% names(gdx_hormone_group_sizes)),
    all(pump %in% c("yes", "no")), nrow(meta) %in% c(38L, 44L))
  include <- pump != "no"
  if ("used_in_S8CD" %in% names(meta) && !identical(include, meta$used_in_S8CD)) {
    stop("The reported fitted mice disagree with the pump status.", call. = FALSE)
  }
  retained <- table(factor(group[include], levels = names(gdx_hormone_group_sizes)))
  if (!identical(as.integer(retained), unname(gdx_hormone_group_sizes))) {
    stop("The pump-status roster does not reproduce the reported 38 mice across all eight groups.", call. = FALSE)
  }
  data.frame(mouse_id = id, group = group, pump_status = pump, included = include)
}

gdx_hormone_lipids <- function(lipids, roster, vehicle_reference) {
  msp_require(lipids, "Ontology", "Metabolite name")
  msp_require(vehicle_reference, "Ontology", "Metabolite name")
  check_features <- match(vehicle_reference[["Metabolite name"]], lipids[["Metabolite name"]])
  shared_cols <- intersect(grep("^csb177-", names(vehicle_reference), value = TRUE), names(lipids))
  stopifnot(!anyNA(check_features), length(shared_cols) >= 19L,
    identical(lipids$Ontology[check_features], vehicle_reference$Ontology))
  released <- as.matrix(vehicle_reference[, shared_cols])
  supplied <- as.matrix(lipids[check_features, shared_cols])
  delta <- abs(supplied - released)
  # The vehicle-only export rounds intensities to within half of 10^-7.
  stopifnot(all(is.finite(delta)), all(delta <= 5e-8 + sqrt(.Machine$double.eps) * abs(released)))
  max_delta <- max(delta)
  message("GDX lipids: matched ", length(check_features), " vehicle-reference features and ", length(shared_cols),
    " shared columns, maximum absolute difference ", format(max_delta, digits = 4))

  samples <- grep("^csb177-", names(lipids), value = TRUE)
  stopifnot(all(grepl("^csb177-0*[1-9][0-9]*_[fm]_[gs]_[etv]$", samples)))
  ids <- sub("^csb177-0*([1-9][0-9]*)_.*$", "csb177_\\1", samples)
  group <- sub("^csb177-[0-9]+_", "", samples)
  selected <- roster[roster$included, ]
  i <- match(selected$mouse_id, ids)
  all_ids <- match(ids, roster$mouse_id)
  stopifnot(!anyDuplicated(ids), !anyNA(i), all(group[i] == selected$group),
    all(group[!is.na(all_ids)] == roster$group[all_ids[!is.na(all_ids)]]))
  features <- !grepl("^IS", lipids$Ontology)
  matrix <- log2(as.matrix(lipids[features, samples[i], drop = FALSE]))
  rownames(matrix) <- lipids[["Metabolite name"]][features]
  colnames(matrix) <- selected$mouse_id
  stopifnot(all(is.finite(matrix)), nrow(matrix) > 0L)
  list(matrix = matrix, class = stats::setNames(lipids$Ontology[features], rownames(matrix)), audit = data.frame(
    features = length(check_features), shared_vehicle_columns = length(shared_cols), max_absolute_difference = max_delta))
}

# S8D from the Workflow 49 compounds of csb177 (22 Dec 2026, task 30 option 1): both ion modes
# merged, duplicate and co-eluting same-formula ions folded, internal standards and non-lipids
# removed; rows keep their Workflow 49 names (the style of Table S5) and harmonised classes.
GDX_EXPERIMENT <- "gdx_hormone_csb177"
gdx_hormone_lipids_wf49 <- function(roster, path = file.path("data/lipidomics", GDX_EXPERIMENT,
                                                             paste0(GDX_EXPERIMENT, "_lipids.csv"))) {
  lipids <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  msp_require(lipids, c("lipid", "class"), "lipid")
  samples <- grep("^csb177-", names(lipids), value = TRUE)
  stopifnot(all(grepl("^csb177-0*[1-9][0-9]*_[fm]_[gs]_[etv]$", samples)))
  ids <- sub("^csb177-0*([1-9][0-9]*)_.*$", "csb177_\\1", samples)
  group <- sub("^csb177-[0-9]+_", "", samples)
  selected <- roster[roster$included, ]
  i <- match(selected$mouse_id, ids)
  all_ids <- match(ids, roster$mouse_id)
  stopifnot(!anyDuplicated(ids), !anyNA(i), all(group[i] == selected$group),
    all(group[!is.na(all_ids)] == roster$group[all_ids[!is.na(all_ids)]]))
  matrix <- log2(as.matrix(lipids[, samples[i], drop = FALSE]))
  rownames(matrix) <- lipids$lipid
  colnames(matrix) <- selected$mouse_id
  stopifnot(all(is.finite(matrix)), nrow(matrix) > 0L)
  list(matrix = matrix, class = stats::setNames(lipids$class, lipids$lipid), audit = data.frame(
    source = path, lipids = nrow(matrix), mice = ncol(matrix), samples_in_table = length(samples)))
}

gdx_hormone_fit <- function(matrix, group, assay) {
  group <- factor(group, levels = names(gdx_hormone_group_sizes))
  design <- followup_cell_design(group)
  contrast <- limma::makeContrasts(contrasts = gdx_hormone_contrasts, levels = design)
  colnames(contrast) <- names(gdx_hormone_contrasts)
  lm <- if (assay == "gene") followup_voom(matrix, group, design) else limma::lmFit(matrix, design)
  fit <- limma::eBayes(limma::contrasts.fit(lm, contrast))
  tt <- lapply(colnames(contrast), function(key) followup_fit_table(fit, key, assay))
  names(tt) <- colnames(contrast)
  mask <- tt[["sham_sex"]]$adj.P.Val < .05
  axis <- tt[["sham_sex"]]$t[mask]
  stopifnot(length(axis) >= 2L, all(is.finite(axis)), stats::sd(axis) > 0)
  summary <- dplyr::bind_rows(lapply(tt[names(tt) != "sham_sex"], function(x) {
    stopifnot(identical(x[[assay]], tt[["sham_sex"]][[assay]]))
    z <- x$t[mask]
    data.frame(n_sex_biased = length(axis), rho_with_sex = stats::cor(z, axis, method = "spearman"),
      pct_towards_male = 100 * mean(sign(z) == sign(axis)))
  }), .id = "contrast")
  list(table = dplyr::bind_rows(tt, .id = "contrast"), summary = summary)
}

gdx_restoration_panel <- function(d, title) {
  labels <- c("GDX vs sham", "GDX + T vs GDX", "GDX + E2 vs GDX")
  d$label <- factor(labels[match(sub("^[fm]_", "", d$contrast), c("gdx_vs_sham", "testo_vs_veh", "e2_vs_veh"))],
    levels = rev(labels))
  d$sex <- factor(ifelse(startsWith(d$contrast, "m_"), "Males", "Females"), levels = c("Males", "Females"))
  d$direction <- ifelse(d$rho_with_sex > 0, "Testes", "Ovaries")
  plot <- ggplot2::ggplot(d, ggplot2::aes(rho_with_sex, label)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .3, colour = "grey50") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = rho_with_sex, yend = label, colour = direction), linewidth = .6) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1.5) +
    ggplot2::geom_text(ggplot2::aes(x = 1.06, label = sprintf("%.0f%%", pct_towards_male)), hjust = 0,
      family = manuscript_panel_font, size = 6.5 / ggplot2::.pt) +
    ggplot2::facet_grid(rows = ggplot2::vars(sex), switch = "y") +
    ggplot2::scale_colour_manual(values = get_color_palette("gonadal"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-1, 1, .5), limits = c(-1.05, 1.38)) +
    ggplot2::labs(x = "Spearman ρ with sham sex bias", y = NULL,
      title = sprintf("%s (%s sex-biased)", title, scales::comma(d$n_sex_biased[1L])),
      caption = "Labels show the fraction shifting toward male bias.") +
    msp_theme() + ggplot2::theme(strip.placement = "outside", strip.background = ggplot2::element_blank(),
      plot.caption = ggplot2::element_text(size = 6.4, hjust = 0), plot.caption.position = "plot")
  msp_panel(plot, d, 85, 58)
}

gdx_cohort_panels <- function(input, panels, overrides = character()) {
  roster_file <- "gdx_hormone_roster_44mice_pump_status.csv"
  if (!file.exists(file.path(input, roster_file))) roster_file <- "sci_metadata.xlsx"
  needed <- c(metadata = roster_file)
  if ("S8C" %in% panels) needed <- c(needed, rna = "gdx_pseudobulks_8group.rds")
  path <- cohort_paths(input, needed, overrides)
  wf49 <- file.path("data/lipidomics", GDX_EXPERIMENT, paste0(GDX_EXPERIMENT, "_lipids.csv"))
  provenance <- analysis_provenance(c(path, if ("S8D" %in% panels) c(workflow49 = wf49)))
  metadata <- if (endsWith(tolower(path[["metadata"]]), ".xlsx")) {
    as.data.frame(readxl::read_excel(path[["metadata"]], sheet = "metadata"))
  } else cohort_csv(path[["metadata"]])
  roster <- gdx_hormone_roster(metadata)
  included <- roster[roster$included, ]
  out <- list(panels = list(), tables = list(TableS10_mouse_roster = roster), provenance = provenance,
    title = "Hormone replacement after gonadectomy", section = "02_gonadal_sex_and_hepatocyte_gene_expression",
    description = "The 38-mouse hormone replacement series supplies S8C–D and Table S10.")
  if ("S8C" %in% panels) {
    x <- followup_hepatocyte_counts(path[["rna"]])
    id <- gsub("-", "_", x$metadata$sample_name)
    i <- match(included$mouse_id, id)
    stopifnot(!anyDuplicated(id), setequal(id, included$mouse_id),
      identical(gsub("-", "_", x$metadata$group[i]), included$group))
    fit <- gdx_hormone_fit(x$counts[, i, drop = FALSE], included$group, "gene")
    out$panels[["S8C"]] <- gdx_restoration_panel(fit$summary, "Hepatocyte genes")
    out$tables[["TableS10a_hormone_replacement_hepatocyte_genes"]] <- fit$table
  }
  if ("S8D" %in% panels) {
    x <- gdx_hormone_lipids_wf49(roster, wf49)
    fit <- gdx_hormone_fit(x$matrix, included$group, "lipid")
    fit$table$class <- unname(x$class[fit$table$lipid])
    out$panels[["S8D"]] <- gdx_restoration_panel(fit$summary, "Lipids")
    out$tables[["TableS10b_hormone_replacement_lipids"]] <- fit$table
    out$tables[["TableS10b_input"]] <- x$audit
  }
  out
}
