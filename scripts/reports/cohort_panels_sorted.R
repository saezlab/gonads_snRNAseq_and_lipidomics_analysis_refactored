# Source analyses for the October paired hepatocyte sorting and optional S15A replay.
source("scripts/reports/cohort_panels_assay_reference.R", local = TRUE)
source("scripts/reports/cohort_panels_sorting_qc.R", local = TRUE)
source("scripts/reports/cohort_panels_sorted_inferred.R", local = TRUE)
source("scripts/reports/cohort_panels_sorted_maldi.R", local = TRUE)
source("scripts/reports/cohort_panels_sorted_chain.R", local = TRUE)
source("scripts/reports/cohort_panels_three_assay.R", local = TRUE)

# One normalisation of one ion mode of the sorted-fraction export, reduced to the Workflow 49
# feature set and named through the Workflow 50 crosswalk, as cohort_panels_sorted_inferred.R
# already does and as every other lipidome in the paper is handled.
#
# Until 22 December 2026 this deduplicated by metabolite name alone, keeping the highest pooled-QC
# mean, which left co-eluting duplicates of one compound in: 491 negative-mode features where
# Workflow 49 keeps 460 (of 515 after internal standards; 43 same-name and 12 co-eluting
# duplicates). The raw export is still read, because the three normalisations compared here
# (RawData, TIC, BMIS) exist only in the delivery and Workflow 49 covers TIC alone; what is taken
# from Workflow 49 is the decision about which feature is which compound, applied to whichever
# normalisation is being read.
sorted_fraction_profiles <- function(path, mode, export, centre = FALSE, experiment = NULL) {
  lines <- assay_sorted_fraction_lines(path, mode, export)
  data <- utils::read.delim(text = sub("\r$", "", lines[-seq_len(4L)]), check.names = FALSE, quote = "",
    colClasses = c(`Alignment ID` = "character"))
  msp_require(data, c("Metabolite name", "Ontology", "Alignment ID"))
  samples <- grep("^[0-9]+_M[0-9]+_P[CP]$", names(data), value = TRUE)
  qc <- grep("^QC", names(data), value = TRUE)
  mouse <- as.integer(sub("^[0-9]+_M([0-9]+)_.*$", "\\1", samples))
  zone <- sub("^.*_(P[CP])$", "\\1", samples)
  stopifnot(length(samples) == 20L, length(qc) == 8L, setequal(mouse, 1:10),
    setequal(zone, c("PC", "PP")), all(table(mouse, zone) == 1L))
  if (is.null(experiment)) {
    # The metabolomics delivery (S15A) has no Workflow 49 table: metabolites are not lipids and
    # the deduplication rule is defined over lipid annotations. Internal standards are dropped
    # and one row per name is kept, as before.
    features <- data[!startsWith(data[["Metabolite name"]], "IS"), ]
    features <- features[order(rowMeans(features[qc]), decreasing = TRUE), ]
    features <- features[!duplicated(features[["Metabolite name"]]), ]
    names_out <- features[["Metabolite name"]]
  } else {
    ledger <- utils::read.csv(file.path("data/metabolomics", experiment,
      paste0(experiment, "_feature_ledger.csv")), check.names = FALSE, colClasses = "character")
    ledger <- ledger[ledger$ion_mode == mode, , drop = FALSE]
    at <- match(data[["Alignment ID"]], ledger$alignment_id)
    stopifnot(!anyNA(at), !anyDuplicated(at), nrow(ledger) == nrow(data),
      identical(ledger$metabolite_name[at], data[["Metabolite name"]]))
    kept <- ledger$fate[at] == "kept"
    features <- data[kept, , drop = FALSE]
    names_out <- lipid_crosswalk_names(experiment, ledger$reported_as[at][kept])
  }
  msp_require(features, "Ontology", "Metabolite name")
  values <- log2(as.matrix(features[samples]))
  rownames(values) <- names_out
  stopifnot(all(is.finite(values)), !anyDuplicated(rownames(values)))
  medians <- apply(values, 2L, stats::median)
  if (centre) values <- sweep(values, 2L, medians)
  sex <- factor(ifelse(mouse <= 5L, "Male", "Female"), levels = c("Female", "Male"))
  list(values = values, features = data.frame(feature = rownames(values), class = features$Ontology,
      alignment_id = features[["Alignment ID"]],
      qc_cv = apply(features[qc], 1L, function(v) stats::sd(v) / mean(v))),
    samples = data.frame(sample = samples, mouse = mouse, sex = sex, zone = zone, log2_median_raw_area = medians))
}

sorted_pc_minus_pp <- function(profiles) {
  v <- profiles$values
  samples <- profiles$samples
  index <- function(zone) match(paste(1:10, zone), paste(samples$mouse, samples$zone))
  delta <- v[, index("PC"), drop = FALSE] - v[, index("PP"), drop = FALSE]
  colnames(delta) <- paste0("M", 1:10)
  delta
}

sorted_metabolite_sources <- function(path) {
  files <- c(median_centred = "RawData/RawData_curated_raw.txt",
    TIC = "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
    BMIS = "Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt")
  inputs <- lapply(names(files), function(normalisation) {
    sorted_fraction_profiles(path, "neg", files[[normalisation]], centre = normalisation == "median_centred")
  })
  fits <- dplyr::bind_rows(Map(function(profiles, normalisation) {
    dplyr::bind_rows(lapply(c("PC", "PP"), function(zone) {
      columns <- profiles$samples$zone == zone
      sex <- profiles$samples$sex[columns]
      design <- stats::model.matrix(~ sex)
      fit <- limma::eBayes(limma::lmFit(profiles$values[, columns, drop = FALSE], design))
      table <- followup_fit_table(fit, "sexMale", "feature")
      dplyr::left_join(transform(table, normalisation = normalisation, zone = zone), profiles$features, by = "feature")
    }))
  }, inputs, names(files)))
  primary <- inputs[[1L]]
  delta <- sorted_pc_minus_pp(primary)
  markers <- c("Glutamine", "Cholic acid", "Taurocholic acid", "Glutamic acid")
  stopifnot(all(markers %in% rownames(delta)))
  marker_effects <- data.frame(feature = markers, n_PC_higher = rowSums(delta[markers, ] > 0),
    median_log2_PC_vs_PP = apply(delta[markers, ], 1L, stats::median),
    paired_t_p = apply(delta[markers, ], 1L, function(x) stats::t.test(x)$p.value),
    qc_cv = primary$features$qc_cv[match(markers, primary$features$feature)])
  list(metabolite_check = marker_effects,
    metabolite_pairs = data.frame(feature = markers, delta[markers, ]), metabolite_sex_fits = fits)
}

sorted_lipid_sources <- function(path) {
  fits <- lapply(c("neg", "pos"), function(mode) {
    profiles <- sorted_fraction_profiles(path, mode, "RawData/RawData_curated_raw.txt", centre = TRUE,
      experiment = SORTED_LIPID_EXPERIMENT)
    samples <- profiles$samples
    pooled <- vapply(1:10, function(mouse) rowMeans(profiles$values[, samples$mouse == mouse, drop = FALSE]),
      numeric(nrow(profiles$values)))
    rownames(pooled) <- rownames(profiles$values)
    sex <- samples$sex[match(1:10, samples$mouse)]
    design <- stats::model.matrix(~ 0 + sex)
    contrasts <- limma::makeContrasts(sex_female_minus_male = sexFemale - sexMale, levels = design)
    sex_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(pooled, design), contrasts))
    contrasts <- limma::makeContrasts(all_PC_minus_PP = (sexFemale + sexMale) / 2,
      female_PC_minus_PP = sexFemale, male_PC_minus_PP = sexMale,
      sex_by_zone = sexFemale - sexMale, levels = design)
    zone_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(sorted_pc_minus_pp(profiles), design), contrasts))
    stats <- dplyr::bind_rows(lapply(list(sex_fit, zone_fit), function(fit) {
      dplyr::bind_rows(lapply(colnames(fit$coefficients), function(term) {
        transform(followup_fit_table(fit, term, "feature"), contrast = term)
      }))
    }))
    list(effects = dplyr::left_join(transform(stats, ion_mode = mode), profiles$features, by = "feature"),
      samples = transform(samples, ion_mode = mode))
  })
  list(lipid_relative_fits = dplyr::bind_rows(lapply(fits, function(x) x$effects)),
    lipid_samples = dplyr::bind_rows(lapply(fits, function(x) x$samples)))
}

# Figure S15E: PI 36:2 and PI 40:6 in the sorted fractions. Negative-ion
# [M-H]- TIC-normalised areas, as for the FCG and GDX lipidomics; a lipid
# measured twice keeps the ion with the higher pooled-QC mean. For each mouse,
# log2 PC / PP; the sex x zone interaction compares the five female and five
# male paired ratios (pooled-variance t-test, and the exact test over all 252
# relabellings of sex).
# Workflow 50 crosswalk names since 22 December 2026 (gap B); the delivery annotations were
# "PI 36:2|PI 18:0_18:2" and "PI 40:6|PI 18:0_22:6", both kept in negative mode by Workflow 49.
SORTED_ZONATION_LIPIDS <- c("PI 36:2" = "PI(18:0_18:2)", "PI 40:6" = "PI(18:0_22:6)")

sorted_lipid_zonation_panel <- function(path) {
  profiles <- sorted_fraction_profiles(path, "neg", "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
    experiment = SORTED_LIPID_EXPERIMENT)
  stopifnot(all(SORTED_ZONATION_LIPIDS %in% rownames(profiles$values)))
  delta <- sorted_pc_minus_pp(profiles)[SORTED_ZONATION_LIPIDS, , drop = FALSE]
  rownames(delta) <- names(SORTED_ZONATION_LIPIDS)
  sex <- profiles$samples$sex[match(1:10, profiles$samples$mouse)]
  female <- sex == "Female"
  stopifnot(sum(female) == 5L, sum(!female) == 5L)
  relabellings <- utils::combn(10L, 5L)
  stats <- dplyr::bind_rows(lapply(rownames(delta), function(lipid) {
    x <- delta[lipid, ]
    test <- stats::t.test(x[female], x[!female], var.equal = TRUE)
    observed <- abs(mean(x[female]) - mean(x[!female]))
    null <- apply(relabellings, 2L, function(i) abs(mean(x[i]) - mean(x[-i])))
    data.frame(lipid = lipid, feature = SORTED_ZONATION_LIPIDS[[lipid]],
      female_mean_log2_PC_vs_PP = mean(x[female]), male_mean_log2_PC_vs_PP = mean(x[!female]),
      female_paired_t_p = stats::t.test(x[female])$p.value, male_paired_t_p = stats::t.test(x[!female])$p.value,
      interaction_female_minus_male = mean(x[female]) - mean(x[!female]),
      interaction_t = unname(test$statistic), interaction_p = test$p.value,
      interaction_exact_p = mean(null >= observed - 1e-12), n_female = sum(female), n_male = sum(!female))
  }))
  points <- data.frame(lipid = factor(rep(rownames(delta), each = 10L), levels = rownames(delta)),
    mouse = rep(colnames(delta), times = nrow(delta)), sex = rep(sex, times = nrow(delta)),
    log2_PC_vs_PP = as.vector(t(delta)))
  means <- dplyr::summarise(dplyr::group_by(points, lipid, sex), mean = mean(log2_PC_vs_PP), .groups = "drop")
  top <- max(points$log2_PC_vs_PP)
  labels <- transform(stats, lipid = factor(lipid, levels = rownames(delta)), y = top + .14 * diff(range(points$log2_PC_vs_PP)),
    label = sprintf("Sex \u00d7 zone\np = %s", formatC(interaction_p, digits = 2, format = "g")))
  palette <- get_color_palette("gonadal")
  theme <- msp_theme(7.5) + ggplot2::theme(strip.text = ggplot2::element_text(size = 7.5),
    axis.ticks.x = ggplot2::element_blank(), legend.position = "none")
  plot <- ggplot2::ggplot(points, ggplot2::aes(sex, log2_PC_vs_PP, colour = sex)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey62", linewidth = .25) +
    ggplot2::geom_crossbar(data = means, ggplot2::aes(y = mean, ymin = mean, ymax = mean), colour = "black",
      width = .5, linewidth = .27) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .12, height = 0, seed = 1), size = 1.3) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x = 1.5, y = y, label = label), inherit.aes = FALSE,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font, lineheight = .95) +
    ggplot2::facet_wrap(~lipid, nrow = 1) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.05, .18))) +
    ggplot2::scale_colour_manual(values = c(Female = palette[["Ovaries"]], Male = palette[["Testes"]])) +
    ggplot2::labs(x = NULL, y = "Sorted hepatocytes log2 PC / PP") + theme
  message(sprintf("S15E: %s interaction p = %.3g (exact %.3g)", stats$lipid, stats$interaction_p,
    stats$interaction_exact_p))
  inferred <- sorted_inferred_zone_agreement(path)
  combined <- patchwork::wrap_plots(plot, sorted_inferred_zone_plot(inferred), widths = c(1.15, 1)) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin()))  # each plot has its own margin
  msp_panel(combined, list(sorted_lipid_zonation_points = points, sorted_lipid_zonation_stats = stats,
    inferred_zone_summary = inferred$summary, inferred_zone_per_gene = inferred$per_gene,
    inferred_zone_per_edge = inferred$per_edge, inferred_zone_per_lipid = inferred$per_lipid,
    sorted_lipidome_zonation = inferred$sorted_zonation, sorted_lipidome_ledger = inferred$ledger), 95, 56)  # 95 + 68 mm, with S15G: the three share a row of Figure S15 (28 Dec 2026)
}

# Figure 4J, beside the images of 4I: the per-mouse log2 PC / PP of the same two ions in magnetically sorted hepatocytes, by
# sex, with the sex x zone test on it. James, 29 December 2026: "show only lipids with
# corroborating spatial sorting data as the highest confidence hits... SM 40:1;O2 & PI 36:2". PI 40:6 (sex x zone
# p = 0.19) and CerP 40:1;O2 (not in the sorted lipidome) are therefore not drawn here or imaged in 4I. Computed from
# the same source and by the same code as S15E and checked against the committed S15F species table.
FIG5J_FEATURES <- c("SM 40:1;O2" = "SM(18:1;O2/22:0)", "PI 36:2" = "PI(18:0_18:2)")
# The page, in points, and the left end of the plots on it; their heights and the axis are shared with Figure 4K.
FIG5J_PAGE_WIDTH <- 78
FIG5J_PLOT_LEFT <- 31

fig5j_zonation_values <- function(path) {
  profiles <- sorted_fraction_profiles(path, "neg", "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
    experiment = SORTED_LIPID_EXPERIMENT)
  features <- FIG5J_FEATURES
  stopifnot("A Figure 4J lipid is not in the sorted negative-ion feature set" =
    all(features %in% rownames(profiles$values)))
  samples <- profiles$samples
  long <- dplyr::bind_rows(lapply(names(features), function(lipid) {
    data.frame(lipid = lipid, mouse = samples$mouse, sex = as.character(samples$sex), zone = samples$zone,
      log2_area = unname(profiles$values[features[[lipid]], ]), row.names = NULL)
  }))
  stopifnot("The sorted cohort is not five female and five male mice" =
    all(table(unique(long[, c("mouse", "sex")])$sex) == 5L))
  delta <- sorted_pc_minus_pp(profiles)[unname(features), , drop = FALSE]
  rownames(delta) <- names(features)
  list(long = long, delta = delta, sex = samples$sex[match(1:10, samples$mouse)])
}

fig5j_zonation_stats <- function(delta, sex) {
  female <- sex == "Female"
  relabellings <- utils::combn(10L, 5L)
  dplyr::bind_rows(lapply(rownames(delta), function(lipid) {
    x <- delta[lipid, ]
    test <- stats::t.test(x[female], x[!female], var.equal = TRUE)
    observed <- abs(mean(x[female]) - mean(x[!female]))
    null <- apply(relabellings, 2L, function(i) abs(mean(x[i]) - mean(x[-i])))
    data.frame(lipid = lipid, feature = unname(FIG5J_FEATURES[[lipid]]),
      female_mean_log2_PC_vs_PP = mean(x[female]), male_mean_log2_PC_vs_PP = mean(x[!female]),
      interaction_female_minus_male = mean(x[female]) - mean(x[!female]),
      interaction_t = unname(test$statistic), interaction_p = test$p.value,
      interaction_exact_p = mean(null >= observed - 1e-12), n_female = 5L, n_male = 5L)
  }))
}

SORTED_MALDI_PUBLISHED_SPECIES <- file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
  "sorted_fractions/source_data/FigureS15F_sorted_maldi_species.csv")

# The published value of each mean is in the S15F species table, which Workflow 19 writes from the same
# delta. Recomputing here and not checking would let the plot and the published statistics drift apart.
fig5j_zonation_check <- function(stats, published = SORTED_MALDI_PUBLISHED_SPECIES) {
  if (!file.exists(published)) return(invisible(NULL))
  table <- utils::read.csv(published)
  at <- match(stats$feature, table$sorted_feature)
  stopifnot("A Figure 4J lipid is missing from the published S15F species table" = !anyNA(at))
  stopifnot("A Figure 4J sorted mean does not match the published S15F value" =
    max(abs(stats$female_mean_log2_PC_vs_PP - table$sorted_female_log2_PC_PP[at]),
        abs(stats$male_mean_log2_PC_vs_PP - table$sorted_male_log2_PC_PP[at])) < 1e-8)
  invisible(NULL)
}

# A box a sex and a point a mouse: for SM 40:1;O2 its log2 abundance in the pericentral fraction, in SD about the
# mean of the ten mice, for PI 36:2 its
# log2(PC / PP). One plot a lipid, level with the row of 4I that shows it and joined to it by
# the connector page, which draws the bracket that names the lipid. The y axis serves Figure 4K too.
fig5j_zonation_panel <- function(path) {
  found <- fig5j_zonation_values(path)
  lipids <- names(FIG5J_FEATURES)
  stopifnot("The lipids of Figure 4J are not the rows it shares with Figure 4K" = identical(lipids, names(MSP_PC_PP_ROWS)),
    "The sorted cohort is not five samples in each sex and zone" = all(table(found$long$lipid, found$long$sex, found$long$zone) == 5L))
  stats <- fig5j_zonation_stats(found$delta, found$sex)
  fig5j_zonation_check(stats)
  stopifnot("A Figure 4J lipid no longer has a sex x zone effect in the sorted fractions" =
    all(stats$interaction_p < .05))
  sex <- tolower(as.character(found$sex))
  # The sex difference inside the pericentral fraction, on the log2 abundance.
  pericentral <- found$long[found$long$zone == "PC", ]
  level <- function(lipid) with(pericentral[pericentral$lipid == lipid, ], log2_area[match(1:10, mouse)])
  within <- lapply(lipids, function(lipid) stats::t.test(level(lipid)[sex == "male"], level(lipid)[sex == "female"], var.equal = TRUE))
  stats$PC_male_minus_female_log2 <- vapply(within, function(x) unname(x$estimate[1L] - x$estimate[2L]), 0)
  stats$PC_sex_p <- vapply(within, `[[`, 0, "p.value")
  drawn <- list("SM 40:1;O2" = as.numeric(scale(level("SM 40:1;O2"))), "PI 36:2" = unname(found$delta["PI 36:2", ]))
  drawn_p <- c("SM 40:1;O2" = stats$PC_sex_p[1L], "PI 36:2" = stats$interaction_p[2L])
  plots <- unlist(lapply(lipids, function(lipid) c(
    msp_pc_pp_plot(drawn[[lipid]], sex, lipid, FIG5J_PLOT_LEFT,
      p = drawn_p[[lipid]], axis = TRUE),
    list(msp_page_text(MSP_PC_PP_ROWS[[lipid]]$title, FIG5J_PLOT_LEFT - 17,
      MSP_PC_PP_TOP[[match(lipid, lipids)]] + MSP_PC_PP_ZERO[[lipid]], 7, hjust = .5, rot = 90)))), recursive = FALSE)
  middle <- FIG5J_PLOT_LEFT + MSP_PC_PP_PLOT[["width"]] / 2
  plot <- msp_page(FIG5J_PAGE_WIDTH, MSP_PC_PP_PAGE_HEIGHT, c(
    list(msp_page_text("Sorted", middle, 11.92, 7, face = "bold", hjust = .5),
      msp_page_text("hepatocytes", middle, 19.92, 7, face = "bold", hjust = .5)), plots))
  message(sprintf("Figure 4J: %s sex x zone p = %.3g (exact %.3g)", stats$lipid,
    stats$interaction_p, stats$interaction_exact_p))
  points <- found$long
  points$drawn <- ifelse(points$lipid == "SM 40:1;O2" & points$zone == "PP", NA,
    vapply(seq_len(nrow(points)), function(i) drawn[[points$lipid[i]]][points$mouse[i]], 0))
  points$log2_PC_PP <- found$delta[cbind(match(points$lipid, rownames(found$delta)), points$mouse)]
  msp_panel(plot, list(zonation_points = points, zonation_stats = stats),
    msp_page_mm(FIG5J_PAGE_WIDTH), msp_page_mm(MSP_PC_PP_PAGE_HEIGHT), bg = "transparent")
}

sorted_cohort_panels <- function(input, panels, overrides = character()) {
  keys <- c(S15A = "sorted-metabolites", S15E = "sorted-lipids")
  files <- stats::setNames(unname(SORTED_DELIVERIES[c("metabolites", "lipids")]), unname(keys))
  files[c("maldi-expt4", "maldi-expt2")] <- unname(SORTED_MALDI_TABLES[c("expt4", "expt2")])
  extras <- intersect(c("sorted-rna", "facs-cpm", "metabolite-reference"), names(overrides))
  render <- "S15A" %in% panels && "sorted-rna" %in% extras
  if (length(extras) && !render) stop("Input overrides for the S15A checks require S15A and --sorted-rna.", call. = FALSE)
  # Figure 4G reads a committed table only, so it needs no handoff archive; its key is therefore outside
  # `keys` and contributes nothing to `data_keys` or the archive check below. Figure S15G read committed
  # tables too while it was the three-assay correlation matrix; since 29 December 2026 it is the
  # inverted-species scatter and reads the sorted lipid delivery itself, as S15E does.
  files[c("s15f-ions", "sorted-sex-bias")] <- unname(THREE_ASSAY_TABLES[c("sorted_maldi", "sorted_sex")])
  files["zone-markers"] <- "data/RNA/zonation/current/Zonation_Genes.csv"
  files["fcg-chain-axis"] <- SORTED_CHAIN_FCG_AXIS
  panel_keys <- list(S15A = c(keys[["S15A"]], if (render) c(extras, "zone-markers")), S15E = keys[["S15E"]],
    S15F = c(keys[["S15E"]], "maldi-expt4", "maldi-expt2"), `S17H` = c(keys[["S15E"]], "fcg-chain-axis"),
    S15G = keys[["S15E"]], `4G` = "s15f-ions",
    `4J` = keys[["S15E"]])
  required <- unique(unlist(panel_keys[panels], use.names = FALSE))
  # Figure 4J reads the sorted lipid delivery itself, as S15E and S15F do, so it
  # needs S15E's handoff archive even when S15E is not among the panels asked for.
  needs_sorted_lipids <- any(c("S15F", "S15G", "S17H", "4J") %in% panels)
  data_keys <- unique(unname(keys[intersect(c(panels, if (needs_sorted_lipids) "S15E"), names(keys))]))
  paths <- stats::setNames(files[data_keys], data_keys)
  if ("S15F" %in% panels) paths <- c(paths, files[c("maldi-expt4", "maldi-expt2")])
  if ("S17H" %in% panels) paths <- c(paths, files["fcg-chain-axis"])
  if ("4G" %in% panels) paths <- c(paths, files[setdiff("s15f-ions", names(paths))])
  if (render) paths <- c(paths, "zone-markers" = files[["zone-markers"]])
  paths[names(overrides)] <- overrides
  paths <- cohort_paths(".", character(), paths[required])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  archives <- paths[data_keys]
  stopifnot(all(endsWith(archives, ".tar") | dir.exists(archives)), !any(dir.exists(paths[setdiff(names(paths), keys)])))
  provenance <- cohort_file_provenance(unname(paths))
  sources <- list(S15A = sorted_metabolite_sources, S15E = sorted_lipid_sources)
  computed <- intersect(panels, names(sources))
  calculated <- stats::setNames(lapply(computed, function(panel) sources[[panel]](paths[[keys[[panel]]]])), computed)
  rendered <- if (render) list(S15A = sorted_qc_panel(calculated[["S15A"]], as.list(paths))) else list()
  if ("S15E" %in% panels) {
    rendered$S15E <- sorted_lipid_zonation_panel(paths[[keys[["S15E"]]]])
    rendered$S15E$data <- c(rendered$S15E$data, calculated[["S15E"]])
  }
  if ("S15F" %in% panels) {
    rendered$S15F <- sorted_maldi_panel(paths[[keys[["S15E"]]]],
      c(expt4 = paths[["maldi-expt4"]], expt2 = paths[["maldi-expt2"]]))
  }
  if ("S17H" %in% panels) {
    rendered[["S17H"]] <- sorted_chain_axis_panel(paths[[keys[["S15E"]]]], paths[["fcg-chain-axis"]])
  }
  if ("S15G" %in% panels) {
    rendered[["S15G"]] <- sorted_inverted_species_panel(paths[[keys[["S15E"]]]])
  }
  if ("4G" %in% panels) {
    rendered[["4G"]] <- sorted_maldi_zonation_panel(paths[["s15f-ions"]])
  }
  if ("4J" %in% panels) rendered[["4J"]] <- fig5j_zonation_panel(paths[[keys[["S15E"]]]])
  panel_inputs <- dplyr::bind_rows(lapply(panels, function(panel) {
    inputs <- panel_keys[[panel]]
    data.frame(panel = panel, input = inputs, path = unname(paths[inputs]))
  }))
  list(panels = rendered, partial_sources = calculated[setdiff(names(calculated), names(rendered))],
    section = "04_pericentral_and_periportal_hepatocyte_bias", panel_inputs = panel_inputs, provenance = provenance,
    title = "Figure 4G and Figure S15A, E-G sorted-fraction analyses",
    description = c("S15A reproduces the four negative-ion metabolite checks and fits the within-zone sex effects.",
      "S15E plots, for each mouse, the negative-ion TIC-normalised log2 PC / PP of PI 36:2 and PI 40:6 and tests the sex x zone interaction across the five female and five male mice.",
      "S15E (right) asks whether the zone a lipid is associated with through its Figure 5 partner gene matches the zone in which it is measured in the sorted fractions (both ion modes, cleaned as for FCG); genes agree when most matched partners are measured in the gene's zone, against 10,000 within-sex permutations of the measured values.",
      "The S15E source tables also keep the lipidome-wide fits on sample-median-centred log2 raw areas, independently in each ion mode; these describe relative abundance.",
      "The S15A RNA benchmark uses the executed TFN29 paired contrast.",
      "S15F compares, ion by ion, the sex x zone interaction (female minus male log2 PC / PP) in the sorted fractions (TIC-normalised, both ion modes, tested as in S15E) with the Workflow 24 MALDI-MSI ion tables (Experiment 4 interaction test, FISH zones; Experiment 2 sign check), matching sorted species to MALDI ions by m/z ([M-H]- primary; [M+Cl]- or [M-CH3]- tentative).",
      "4J plots the negative-ion TIC-normalised abundance of the two ions imaged in Figure 4I in each sorted fraction, scaled to the lipid's maximum, by sex and zone; the sex x zone p is computed exactly as S15E computes it, on the per-mouse log2 PC / PP.",
      "4G asks whether the two spatial assays agree about zonation itself, over the same 126 sorted-to-MALDI matches as S15F: one point per matched ion, the mean of the two sexes' log2 PC / PP in each assay, with the female and the male correlations printed beside the overall one.",
      "S15G plots, for each of the 774 sorted-fraction lipid species of S15E's table, the female log2 PC / PP against the male one, and colours the 41 species that the two sexes place on opposite sides of zero with a nominal p < 0.05 in at least one sex (14 female-pericentral / male-periportal, 27 male-pericentral / female-periportal); these are nominal p values and none of the 41 survives Benjamini-Hochberg correction across the lipidome.",
      "S17H draws one curve for each zone: the male minus female difference in the mean relative abundance of the chain-resolved sphingolipids of each N-acyl chain length (sample-median-centred log2 raw areas, both ion modes, one mean per mouse and fraction), with the median male-minus-female limma t of every length kept as a source table. It tests the mean of each chain length per mouse for sex inside each zone, zonation inside each sex and their interaction."))
}
