# Eight-group hormone replacement fits (S5C–D and Table S10).
gdx_hormone_group_sizes <- c(f_g_e = 6L, f_g_t = 6L, f_g_v = 5L, f_s_v = 6L,
  m_g_e = 3L, m_g_t = 4L, m_g_v = 4L, m_s_v = 4L)
gdx_hormone_contrasts <- c(m_gdx_vs_sham = "m_g_v - m_s_v", f_gdx_vs_sham = "f_g_v - f_s_v",
  m_testo_vs_veh = "m_g_t - m_g_v", m_e2_vs_veh = "m_g_e - m_g_v",
  f_testo_vs_veh = "f_g_t - f_g_v", f_e2_vs_veh = "f_g_e - f_g_v", sham_sex = "m_s_v - f_s_v")

# Rule B (James, 24 December 2026; docs/handoffs/2026-12-24_csb177_deposit_scope.md).
# A sham-versus-gonadectomy or sham-male-versus-sham-female comparison is between
# VEHICLE animals. No hormone was intended for a vehicle mouse, so a lost pump is
# no reason to drop it and the comparison controls for the surgery: these three
# contrasts are fitted on all 22 vehicle mice. The four hormone contrasts keep
# rule A, the 38 mice that still had a pump. Every row of Table S10a-b therefore
# carries `fit` and `n_mice`, and no contrast is ever compared across the two.
gdx_vehicle_group_sizes <- c(f_g_v = 5L, f_s_v = 6L, m_g_v = 5L, m_s_v = 6L)
gdx_vehicle_contrast_names <- c("m_gdx_vs_sham", "f_gdx_vs_sham", "sham_sex")
# The 22-mouse hepatocyte counts: a different, earlier alignment of the same
# cohort (the one every other vehicle-only GDX number in the paper is fitted on),
# because the three pumpless vehicle males are not in the eight-group object.
gdx_vehicle_rna_role <- "gdx_cell_types"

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

# S5D from the Workflow 49 compounds of csb177 (22 Dec 2026, task 30 option 1): both ion modes
# merged, duplicate and co-eluting same-formula ions folded, internal standards and non-lipids
# removed; rows keep their Workflow 49 names (the style of Table S5) and harmonised classes.
GDX_EXPERIMENT <- "gdx_hormone_csb177"
# `select` picks the mice: rule A by default (the 38 with a pump), or rule B,
# every mouse of the four vehicle groups, for the sham-versus-GDX contrasts.
gdx_hormone_lipids_wf49 <- function(roster, path = file.path("data/metabolomics", GDX_EXPERIMENT,
                                                             paste0(GDX_EXPERIMENT, "_lipids.csv")),
                                    select = function(r) r$included) {
  lipids <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  msp_require(lipids, c("lipid", "class"), "lipid")
  samples <- grep("^csb177-", names(lipids), value = TRUE)
  stopifnot(all(grepl("^csb177-0*[1-9][0-9]*_[fm]_[gs]_[etv]$", samples)))
  ids <- sub("^csb177-0*([1-9][0-9]*)_.*$", "csb177_\\1", samples)
  group <- sub("^csb177-[0-9]+_", "", samples)
  selected <- roster[select(roster), ]
  i <- match(selected$mouse_id, ids)
  all_ids <- match(ids, roster$mouse_id)
  stopifnot(nrow(selected) > 0L, !anyDuplicated(ids), !anyNA(i), all(group[i] == selected$group),
    all(group[!is.na(all_ids)] == roster$group[all_ids[!is.na(all_ids)]]))
  matrix <- log2(as.matrix(lipids[, samples[i], drop = FALSE]))
  rownames(matrix) <- lipids$lipid
  colnames(matrix) <- selected$mouse_id
  stopifnot(all(is.finite(matrix)), nrow(matrix) > 0L)
  list(matrix = matrix, class = stats::setNames(lipids$class, lipids$lipid), audit = data.frame(
    source = path, lipids = nrow(matrix), mice = ncol(matrix), samples_in_table = length(samples)))
}

gdx_hormone_fit <- function(matrix, group, assay, sizes = gdx_hormone_group_sizes,
                            contrasts = gdx_hormone_contrasts, fit_name = NA_character_) {
  group <- factor(group, levels = names(sizes))
  stopifnot(!anyNA(group), identical(as.integer(table(group)), unname(sizes)))
  design <- followup_cell_design(group)
  contrast <- limma::makeContrasts(contrasts = contrasts, levels = design)
  colnames(contrast) <- names(contrasts)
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
    data.frame(fit = fit_name, n_mice = sum(sizes), n_sex_biased = length(axis),
      rho_with_sex = stats::cor(z, axis, method = "spearman"),
      pct_towards_male = 100 * mean(sign(z) == sign(axis)))
  }), .id = "contrast")
  table <- dplyr::bind_rows(tt, .id = "contrast")
  table <- data.frame(contrast = table$contrast, fit = fit_name, n_mice = sum(sizes),
    table[, setdiff(names(table), "contrast"), drop = FALSE], check.names = FALSE)
  list(table = table, summary = summary[, c("contrast", setdiff(names(summary), "contrast"))])
}

# The same restoration test as `gdx_hormone_fit`, broken down by lipid class.
# The manuscript reads one row of it: estradiol in gonadectomised males moves
# the lipidome towards the male state only through triglycerides (rho = 0.681,
# against 0.725 for testosterone), where over all 1,129 lipids the same arm
# reaches only 0.236. Until now that number existed nowhere outside the fit.
# Only the four hormone contrasts appear. The three vehicle-only contrasts are
# rule B (all 22 vehicle mice) and this is the 38-mouse fit, so their rows here
# would be the rule-A answer to a rule-B question - exactly the confusion the
# `fit` column of Table S10b exists to prevent.
gdx_restoration_by_class <- function(tab, class, min_lipids = 10L) {
  sham <- tab[tab$contrast == "sham_sex", , drop = FALSE]
  stopifnot(nrow(sham) > 0L, !anyDuplicated(sham$lipid))
  mask <- sham$adj.P.Val < .05
  cl <- unname(class[sham$lipid])
  stopifnot(!anyNA(cl), sum(mask) >= min_lipids)
  hormone <- setdiff(unique(tab$contrast), c("sham_sex", gdx_vehicle_contrast_names))
  rows <- lapply(hormone, function(key) {
    z <- tab[tab$contrast == key, , drop = FALSE]
    z <- z$t[match(sham$lipid, z$lipid)]
    stopifnot(!anyNA(z))
    kept <- sort(unique(cl[mask]))
    kept <- kept[vapply(kept, function(cc) sum(mask & cl == cc) >= min_lipids, logical(1L))]
    dplyr::bind_rows(lapply(kept, function(cc) {
      i <- mask & cl == cc
      data.frame(contrast = key, class = cc, fit = sham$fit[[1L]], n_mice = sham$n_mice[[1L]],
        n_sex_biased = sum(i), rho_with_sex = stats::cor(z[i], sham$t[i], method = "spearman"),
        pct_towards_male = 100 * mean(sign(z[i]) == sign(sham$t[i])))
    }))
  })
  out <- dplyr::bind_rows(rows)
  stopifnot(nrow(out) > 0L, all(is.finite(out$rho_with_sex)))
  out
}

# Rule B for the hepatocyte genes. The three pumpless vehicle males are absent
# from the eight-group object, so the 22-mouse fit is taken from the tracked
# gdx_cell_types transport (gdx_sci/gdx_pseudobulks.rds, the original alignment)
# with the identical filterByExpr / TMM / voom / eBayes steps as the 38-mouse
# fit. It is the same fit that supplies every other vehicle-only GDX number in
# the paper, so this also brings Table S10a into line with Figures 1C, 2D, 4B
# and pnpla3_hetko_design rather than creating a third convention.
gdx_vehicle_gene_fit <- function(vehicle, role = gdx_vehicle_rna_role) {
  src <- ctc_read(role)
  keep <- src$profiles$cell_type == "Hepatocytes"
  id <- gsub("-", "_", src$profiles$sample_name[keep])
  group <- gsub("-", "_", src$profiles$group[keep])
  i <- match(vehicle$mouse_id, id)
  stopifnot(!anyDuplicated(id), setequal(id, vehicle$mouse_id), !anyNA(i),
    identical(group[i], vehicle$group))
  gdx_hormone_fit(src$counts[, keep, drop = FALSE][, i, drop = FALSE], vehicle$group, "gene",
    sizes = gdx_vehicle_group_sizes, contrasts = gdx_hormone_contrasts[gdx_vehicle_contrast_names],
    fit_name = "vehicle_22")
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
      title = sprintf("%s (%s sex-biased)", title,
        paste(scales::comma(sort(unique(d$n_sex_biased), decreasing = TRUE)), collapse = " / ")),
      caption = "Labels show the fraction shifting toward male bias.") +
    msp_theme() + ggplot2::theme(strip.placement = "outside", strip.background = ggplot2::element_blank(),
      # The title starts after the panel letter, which stands in the top left corner of the page.
      plot.title.position = "plot", plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 4, l = 14)),
      plot.caption = ggplot2::element_text(size = 6.4, hjust = 0), plot.caption.position = "plot")
  msp_panel(plot, d, 85, 58)
}

gdx_cohort_panels <- function(input, panels, overrides = character()) {
  roster_file <- "gdx_hormone_roster_44mice_pump_status.csv"
  if (!file.exists(file.path(input, roster_file))) roster_file <- "sci_metadata.xlsx"
  needed <- c(metadata = roster_file)
  if ("S5C" %in% panels) needed <- c(needed, rna = "gdx_pseudobulks_8group.rds")
  path <- cohort_paths(input, needed, overrides)
  wf49 <- file.path("data/metabolomics", GDX_EXPERIMENT, paste0(GDX_EXPERIMENT, "_lipids.csv"))
  provenance <- analysis_provenance(c(path, if ("S5D" %in% panels) c(workflow49 = wf49)))
  metadata <- if (endsWith(tolower(path[["metadata"]]), ".xlsx")) {
    as.data.frame(readxl::read_excel(path[["metadata"]], sheet = "metadata"))
  } else cohort_csv(path[["metadata"]])
  roster <- gdx_hormone_roster(metadata)
  included <- roster[roster$included, ]
  vehicle <- roster[roster$group %in% names(gdx_vehicle_group_sizes), ]
  stopifnot(identical(as.integer(table(factor(vehicle$group, levels = names(gdx_vehicle_group_sizes)))),
    unname(gdx_vehicle_group_sizes)))
  out <- list(panels = list(), tables = list(TableS10_mouse_roster = roster), provenance = provenance,
    title = "Hormone replacement after gonadectomy", section = "02_gonadal_sex_and_hepatocyte_gene_expression",
    description = paste("The 38-mouse hormone replacement series supplies the hormone contrasts of",
      "S5C-D and Table S10; the sham-versus-gonadectomy and sham sex contrasts are fitted on all",
      "22 vehicle mice (rule B)."))
  # One row per contrast, each from the fit that rule A or rule B puts it in.
  by_rule <- function(rule_b, rule_a) {
    rows <- rbind(rule_b[rule_b$contrast %in% gdx_vehicle_contrast_names, , drop = FALSE],
      rule_a[!rule_a$contrast %in% gdx_vehicle_contrast_names, , drop = FALSE])
    stopifnot(setequal(rows$contrast, names(gdx_hormone_contrasts)) || !"sham_sex" %in% names(rule_a))
    rows
  }
  if ("S5C" %in% panels) {
    x <- followup_hepatocyte_counts(path[["rna"]])
    id <- gsub("-", "_", x$metadata$sample_name)
    i <- match(included$mouse_id, id)
    stopifnot(!anyDuplicated(id), setequal(id, included$mouse_id),
      identical(gsub("-", "_", x$metadata$group[i]), included$group))
    fit <- gdx_hormone_fit(x$counts[, i, drop = FALSE], included$group, "gene", fit_name = "hormone_38")
    vfit <- gdx_vehicle_gene_fit(vehicle)
    out$panels[["S5C"]] <- gdx_restoration_panel(by_rule(vfit$summary, fit$summary), "Hepatocyte genes")
    out$tables[["TableS10a_hormone_replacement_hepatocyte_genes"]] <- by_rule(vfit$table, fit$table)
  }
  if ("S5D" %in% panels) {
    x <- gdx_hormone_lipids_wf49(roster, wf49)
    fit <- gdx_hormone_fit(x$matrix, included$group, "lipid", fit_name = "hormone_38")
    # The lipids of all 22 vehicle mice come from the same acquisition and the
    # same Workflow 49 table, so rule B needs no second data source here.
    xv <- gdx_hormone_lipids_wf49(roster, wf49,
      select = function(r) r$group %in% names(gdx_vehicle_group_sizes))
    vfit <- gdx_hormone_fit(xv$matrix, vehicle$group, "lipid", sizes = gdx_vehicle_group_sizes,
      contrasts = gdx_hormone_contrasts[gdx_vehicle_contrast_names], fit_name = "vehicle_22")
    table <- by_rule(vfit$table, fit$table)
    table$class <- unname(x$class[table$lipid])
    out$panels[["S5D"]] <- gdx_restoration_panel(by_rule(vfit$summary, fit$summary), "Lipids")
    out$tables[["TableS10b_hormone_replacement_lipids"]] <- table
    # Every restoration rho is measured inside ONE fit: a contrast's t against
    # that same fit's sham_sex t. Rule B gives Table S10b its sham_sex rows from
    # the 22-mouse vehicle fit, so the axis the four hormone contrasts are
    # actually measured against - the 38-mouse fit's own sham_sex - was computed
    # and thrown away, and no manuscript rho taken from those four arms could be
    # recomputed from a tracked file (docs/handoffs/2026-12-25_push_revision_20261225.md,
    # open item 3). It is written out here, under its own name so that it can
    # never be mistaken for, or pooled with, Table S10b's rule-B sham_sex rows:
    # the two are different fits of different mice. The 22-mouse axis selects
    # 314 of the 1,129 lipids at BH 5%, the 38-mouse axis 351.
    axis <- fit$table[fit$table$contrast == "sham_sex", , drop = FALSE]
    axis$class <- unname(x$class[axis$lipid])
    stopifnot(nrow(axis) == nrow(x$matrix), identical(names(axis), names(table)),
      all(axis$fit == "hormone_38"))
    out$tables[["TableS10b_restoration_axis"]] <- axis
    by_class <- gdx_restoration_by_class(fit$table, x$class)
    # The manuscript sentence this table exists for. A data change that moves
    # either number must say so here rather than silently contradict the paper.
    tg <- by_class[by_class$class == "TG", ]
    tg <- stats::setNames(tg$rho_with_sex, tg$contrast)
    stopifnot("Figure S5D: the published triglyceride restoration rho has moved" =
      isTRUE(all.equal(unname(tg[c("m_testo_vs_veh", "m_e2_vs_veh")]), c(0.725, 0.681), tolerance = 1e-3)))
    out$tables[["TableS10b_restoration_by_class"]] <- by_class
    out$tables[["TableS10b_input"]] <- rbind(
      data.frame(fit = "hormone_38", x$audit), data.frame(fit = "vehicle_22", xv$audit))
  }
  out
}
