# Source analyses for the October paired hepatocyte sorting and optional S16D replay.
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
    # The metabolomics delivery (S16D) has no Workflow 49 table: metabolites are not lipids and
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

# Figure S16E: the two Figure 5I lipids in the sorted fractions. Negative-ion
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
  message(sprintf("S16E: %s interaction p = %.3g (exact %.3g)", stats$lipid, stats$interaction_p,
    stats$interaction_exact_p))
  inferred <- sorted_inferred_zone_agreement(path)
  combined <- patchwork::wrap_plots(plot, sorted_inferred_zone_plot(inferred), widths = c(1.15, 1)) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin()))  # each plot has its own margin
  msp_panel(combined, list(sorted_lipid_zonation_points = points, sorted_lipid_zonation_stats = stats,
    inferred_zone_summary = inferred$summary, inferred_zone_per_gene = inferred$per_gene,
    inferred_zone_per_edge = inferred$per_edge, inferred_zone_per_lipid = inferred$per_lipid,
    sorted_lipidome_zonation = inferred$sorted_zonation, sorted_lipidome_ledger = inferred$ledger), 95, 56)  # 95 + 68 mm, with S16G: the three share a row of Figure S16 (28 Dec 2026)
}

# Figures 5H and 5I, right-hand plot: the sorted-hepatocyte zonation of the panel's own two ions.
#
# NEW ON 28 DECEMBER 2026 with the landscape rebuild of 5H and 5I ("Option C"). Each image panel now has a plot
# beside it showing, for its two lipids, the per-mouse log2 PC / PP measured in magnetically sorted hepatocytes,
# split by sex - the same quantity that Figure 5G puts on its x axis and that Figure S16E plots for the two PI
# species. It is computed HERE from the same source and by the same code as S16E (negative-ion TIC-normalised
# areas, Workflow 49 features under their Workflow 50 crosswalk names, sorted_pc_minus_pp()), not read back from
# a table, so the three panels cannot drift apart; the assertions below check it against the committed S16F
# species table, which is the published value.
#
# CerP 40:1;O2 IS NOT IN THIS PLOT AND CANNOT BE. The sorted lipidome has no ceramide-phosphate species at all
# (no CerP in either ion mode, among 808 named species), so there is no sorted measurement of m/z 700.56 to
# show. Its facet says so in words. Nothing is estimated, substituted or left blank without saying why.
FIG5HI_ZONATION_FEATURES <- c("SM 40:1;O2" = "SM(18:1;O2/22:0)", "CerP 40:1;O2" = NA,
  "PI 36:2" = "PI(18:0_18:2)", "PI 40:6" = "PI(18:0_22:6)")
FIG5HI_ZONATION_LIPIDS <- list(`5H` = c("SM 40:1;O2", "CerP 40:1;O2"), `5I` = c("PI 36:2", "PI 40:6"))
FIG5HI_ZONATION_MISSING <- "Not detected in\nsorted hepatocytes"
# The page the panel is placed at, in points: 196.67 x 134.0, beside a 169.22 x 134.0 image panel in the
# 379.885 pt that Figure 5 has to the right of its left column. Points, because that is what the artboard is in.
FIG5HI_ZONATION_PAGE_PT <- c(width = 196.67, height = 134.0)

fig5hi_zonation_delta <- function(path) {
  profiles <- sorted_fraction_profiles(path, "neg", "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
    experiment = SORTED_LIPID_EXPERIMENT)
  features <- FIG5HI_ZONATION_FEATURES[!is.na(FIG5HI_ZONATION_FEATURES)]
  stopifnot("A Figure 5H/5I lipid is not in the sorted negative-ion feature set" =
    all(features %in% rownames(profiles$values)))
  delta <- sorted_pc_minus_pp(profiles)[unname(features), , drop = FALSE]
  rownames(delta) <- names(features)
  sex <- profiles$samples$sex[match(1:10, profiles$samples$mouse)]
  stopifnot(sum(sex == "Female") == 5L, sum(sex == "Male") == 5L)
  list(delta = delta, sex = sex)
}

fig5hi_zonation_stats <- function(delta, sex) {
  female <- sex == "Female"
  relabellings <- utils::combn(10L, 5L)
  dplyr::bind_rows(lapply(rownames(delta), function(lipid) {
    x <- delta[lipid, ]
    test <- stats::t.test(x[female], x[!female], var.equal = TRUE)
    observed <- abs(mean(x[female]) - mean(x[!female]))
    null <- apply(relabellings, 2L, function(i) abs(mean(x[i]) - mean(x[-i])))
    data.frame(lipid = lipid, feature = unname(FIG5HI_ZONATION_FEATURES[[lipid]]),
      female_mean_log2_PC_vs_PP = mean(x[female]), male_mean_log2_PC_vs_PP = mean(x[!female]),
      interaction_female_minus_male = mean(x[female]) - mean(x[!female]),
      interaction_t = unname(test$statistic), interaction_p = test$p.value,
      interaction_exact_p = mean(null >= observed - 1e-12), n_female = 5L, n_male = 5L)
  }))
}

# The published value of each mean is in the S16F species table, which Workflow 19 writes from the same
# delta. Recomputing here and not checking would let the plot and the published statistics drift apart.
fig5hi_zonation_check <- function(stats, published = SORTED_MALDI_PUBLISHED_SPECIES) {
  if (!file.exists(published)) return(invisible(NULL))
  table <- utils::read.csv(published)
  at <- match(stats$feature, table$sorted_feature)
  stopifnot("A Figure 5H/5I lipid is missing from the published S16F species table" = !anyNA(at))
  stopifnot("A Figure 5H/5I sorted mean does not match the published S16F value" =
    max(abs(stats$female_mean_log2_PC_vs_PP - table$sorted_female_log2_PC_PP[at]),
        abs(stats$male_mean_log2_PC_vs_PP - table$sorted_male_log2_PC_PP[at])) < 1e-8)
  invisible(NULL)
}
SORTED_MALDI_PUBLISHED_SPECIES <- file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
  "sorted_fractions/source_data/FigureS16F_sorted_maldi_species.csv")

fig5hi_zonation_panel <- function(path, panel) {
  lipids <- FIG5HI_ZONATION_LIPIDS[[panel]]
  found <- fig5hi_zonation_delta(path)
  measured <- intersect(lipids, rownames(found$delta))
  stats <- fig5hi_zonation_stats(found$delta[measured, , drop = FALSE], found$sex)
  fig5hi_zonation_check(stats)
  points <- data.frame(lipid = factor(rep(measured, each = 10L), levels = lipids),
    mouse = rep(colnames(found$delta), times = length(measured)),
    sex = factor(rep(found$sex, times = length(measured)), levels = c("Female", "Male")),
    log2_PC_vs_PP = as.vector(t(found$delta[measured, , drop = FALSE])))
  means <- dplyr::summarise(dplyr::group_by(points, lipid, sex), mean = mean(log2_PC_vs_PP), .groups = "drop")
  span <- range(points$log2_PC_vs_PP)
  labels <- data.frame(lipid = factor(stats$lipid, levels = lipids), x = 1.5,
    y = span[2L] + .17 * diff(span),
    label = sprintf("Sex \u00d7 zone p = %s", formatC(stats$interaction_p, digits = 2, format = "g")))
  absent <- setdiff(lipids, measured)
  missing <- if (length(absent)) data.frame(lipid = factor(absent, levels = lipids), x = 1.5, y = mean(span),
    label = FIG5HI_ZONATION_MISSING) else NULL
  # The data must still fit the page the panel is placed at: the plot is drawn to a fixed artboard rectangle
  # and a point outside the limits below would be clipped away rather than printed.
  limits <- c(span[1L] - .08 * diff(span), span[2L] + .30 * diff(span))
  stopifnot("A point of the Figure 5H/5I zonation plot is off its axis" =
    all(points$log2_PC_vs_PP > limits[1L] & points$log2_PC_vs_PP < limits[2L]),
    "The sex x zone p of the Figure 5H/5I zonation plot is off its axis" = all(labels$y < limits[2L]))
  palette <- get_color_palette("gonadal")
  colours <- c(Female = palette[["Ovaries"]], Male = palette[["Testes"]])
  sex_word <- function(sex) sprintf("<span style='color:%s'>%s</span>", colours[[sex]], sex)
  minus <- function(x) sub("^-", "\u2212", format(x, trim = TRUE))   # U+2212, never a hyphen
  theme <- msp_theme(7) + ggplot2::theme(
    axis.title.y = ggtext::element_markdown(size = 7.5, angle = 90, lineheight = 1.05),
    strip.text = ggplot2::element_text(size = 7, margin = ggplot2::margin(b = 1.2)),
    strip.background = ggplot2::element_blank(),           # no boxed facet strips
    axis.text.x = ggtext::element_markdown(size = 7),      # the colour key is the words, not a legend box
    axis.ticks.x = ggplot2::element_blank(), legend.position = "none",
    panel.spacing = grid::unit(2.2, "mm"), plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
  plot <- ggplot2::ggplot(points, ggplot2::aes(sex, log2_PC_vs_PP, colour = sex)) +
    ggplot2::geom_crossbar(data = means, ggplot2::aes(y = mean, ymin = mean, ymax = mean), colour = "black",
      width = .52, linewidth = msp_linewidth(.4)) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .13, height = 0, seed = 1), size = 1.1) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey55", linetype = "22",
      linewidth = msp_linewidth(.2)) +                     # the reference line goes above the data
    ggplot2::geom_text(data = labels, ggplot2::aes(x = x, y = y, label = label), inherit.aes = FALSE,
      size = 7, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::facet_wrap(~lipid, nrow = 1L, drop = FALSE) +
    ggplot2::scale_x_discrete(labels = vapply(c("Female", "Male"), sex_word, character(1))) +
    ggplot2::scale_y_continuous(limits = limits, expand = ggplot2::expansion(), labels = minus) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::labs(x = NULL, y = "**Zonation** in sorted<br>hepatocytes (log2 PC / PP)") + theme
  if (!is.null(missing)) {
    plot <- plot + ggplot2::geom_text(data = missing, ggplot2::aes(x = x, y = y, label = label),
      inherit.aes = FALSE, size = 7, size.unit = "pt", family = manuscript_panel_font,
      colour = "grey35", lineheight = .95)
  }
  message(sprintf("Figure %s zonation plot: %s sex x zone p = %.3g (exact %.3g)", panel, stats$lipid,
    stats$interaction_p, stats$interaction_exact_p))
  msp_panel(plot, list(zonation_points = points, zonation_stats = stats),
    FIG5HI_ZONATION_PAGE_PT[["width"]] / 72 * 25.4, FIG5HI_ZONATION_PAGE_PT[["height"]] / 72 * 25.4,
    bg = "transparent")
}

sorted_cohort_panels <- function(input, panels, overrides = character()) {
  keys <- c(S16D = "sorted-metabolites", S16E = "sorted-lipids")
  files <- stats::setNames(unname(SORTED_DELIVERIES[c("metabolites", "lipids")]), unname(keys))
  files[c("maldi-expt4", "maldi-expt2")] <- unname(SORTED_MALDI_TABLES[c("expt4", "expt2")])
  extras <- intersect(c("sorted-rna", "facs-cpm", "metabolite-reference"), names(overrides))
  render <- "S16D" %in% panels && "sorted-rna" %in% extras
  if (length(extras) && !render) stop("Input overrides for the S16D checks require S16D and --sorted-rna.", call. = FALSE)
  # Figure 5G and Figure S16G read committed tables only, so they need no handoff archive; their keys
  # are therefore outside `keys` and contribute nothing to `data_keys` or the archive check below.
  files[c("s16f-ions", "sorted-sex-bias")] <- unname(THREE_ASSAY_TABLES[c("sorted_maldi", "sorted_sex")])
  files["zone-markers"] <- "data/RNA/zonation/current/Zonation_Genes.csv"
  files["fcg-chain-axis"] <- SORTED_CHAIN_FCG_AXIS
  panel_keys <- list(S16D = c(keys[["S16D"]], if (render) c(extras, "zone-markers")), S16E = keys[["S16E"]],
    S16F = c(keys[["S16E"]], "maldi-expt4", "maldi-expt2"), `6J` = c(keys[["S16E"]], "fcg-chain-axis"),
    S16G = c("s16f-ions", "sorted-sex-bias", "maldi-expt4"), `5G` = "s16f-ions",
    `5H_zonation` = keys[["S16E"]], `5I_zonation` = keys[["S16E"]])
  required <- unique(unlist(panel_keys[panels], use.names = FALSE))
  # The two Figure 5H/5I zonation plots read the sorted lipid delivery itself, as S16E and S16F do, so they
  # need S16E's handoff archive even when S16E is not among the panels asked for.
  needs_sorted_lipids <- any(c("S16F", "6J", "5H_zonation", "5I_zonation") %in% panels)
  data_keys <- unique(unname(keys[intersect(c(panels, if (needs_sorted_lipids) "S16E"), names(keys))]))
  paths <- stats::setNames(files[data_keys], data_keys)
  if ("S16F" %in% panels) paths <- c(paths, files[c("maldi-expt4", "maldi-expt2")])
  if ("6J" %in% panels) paths <- c(paths, files["fcg-chain-axis"])
  if ("S16G" %in% panels) paths <- c(paths, files[setdiff(c("s16f-ions", "sorted-sex-bias", "maldi-expt4"), names(paths))])
  if ("5G" %in% panels) paths <- c(paths, files[setdiff("s16f-ions", names(paths))])
  if (render) paths <- c(paths, "zone-markers" = files[["zone-markers"]])
  paths[names(overrides)] <- overrides
  paths <- cohort_paths(".", character(), paths[required])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  archives <- paths[data_keys]
  stopifnot(all(endsWith(archives, ".tar") | dir.exists(archives)), !any(dir.exists(paths[setdiff(names(paths), keys)])))
  provenance <- cohort_file_provenance(unname(paths))
  sources <- list(S16D = sorted_metabolite_sources, S16E = sorted_lipid_sources)
  computed <- intersect(panels, names(sources))
  calculated <- stats::setNames(lapply(computed, function(panel) sources[[panel]](paths[[keys[[panel]]]])), computed)
  rendered <- if (render) list(S16D = sorted_qc_panel(calculated[["S16D"]], as.list(paths))) else list()
  if ("S16E" %in% panels) {
    rendered$S16E <- sorted_lipid_zonation_panel(paths[[keys[["S16E"]]]])
    rendered$S16E$data <- c(rendered$S16E$data, calculated[["S16E"]])
  }
  if ("S16F" %in% panels) {
    rendered$S16F <- sorted_maldi_panel(paths[[keys[["S16E"]]]],
      c(expt4 = paths[["maldi-expt4"]], expt2 = paths[["maldi-expt2"]]))
  }
  if ("6J" %in% panels) {
    rendered[["6J"]] <- sorted_chain_axis_panel(paths[[keys[["S16E"]]]], paths[["fcg-chain-axis"]])
  }
  if ("S16G" %in% panels) {
    rendered[["S16G"]] <- three_assay_panel(c(sorted_maldi = paths[["s16f-ions"]],
      sorted_sex = paths[["sorted-sex-bias"]], maldi_expt4 = paths[["maldi-expt4"]]))
  }
  if ("5G" %in% panels) {
    rendered[["5G"]] <- sorted_maldi_zonation_panel(paths[["s16f-ions"]])
  }
  for (panel in intersect(c("5H_zonation", "5I_zonation"), panels)) {
    rendered[[panel]] <- fig5hi_zonation_panel(paths[[keys[["S16E"]]]], sub("_zonation$", "", panel))
  }
  panel_inputs <- dplyr::bind_rows(lapply(panels, function(panel) {
    inputs <- panel_keys[[panel]]
    data.frame(panel = panel, input = inputs, path = unname(paths[inputs]))
  }))
  list(panels = rendered, partial_sources = calculated[setdiff(names(calculated), names(rendered))],
    section = "04_pericentral_and_periportal_hepatocyte_bias", panel_inputs = panel_inputs, provenance = provenance,
    title = "Figure 5G and Figure S16D-G sorted-fraction analyses",
    description = c("S16D reproduces the four negative-ion metabolite checks and fits the within-zone sex effects.",
      "S16E plots, for each mouse, the negative-ion TIC-normalised log2 PC / PP of the two Figure 5I lipids (PI 36:2, PI 40:6) and tests the sex x zone interaction across the five female and five male mice.",
      "S16E (right) asks whether the zone a lipid is associated with through its Figure 5 partner gene matches the zone in which it is measured in the sorted fractions (both ion modes, cleaned as for FCG); genes agree when most matched partners are measured in the gene's zone, against 10,000 within-sex permutations of the measured values.",
      "The S16E source tables also keep the lipidome-wide fits on sample-median-centred log2 raw areas, independently in each ion mode; these describe relative abundance.",
      "The S16D RNA benchmark uses the executed TFN29 paired contrast.",
      "S16F compares, ion by ion, the sex x zone interaction (female minus male log2 PC / PP) in the sorted fractions (TIC-normalised, both ion modes, tested as in S16E) with the Workflow 24 MALDI-MSI ion tables (Experiment 4 interaction test, FISH zones; Experiment 2 sign check), matching sorted species to MALDI ions by m/z ([M-H]- primary; [M+Cl]- or [M-CH3]- tentative).",
      "5H_zonation and 5I_zonation plot, for each mouse, the negative-ion TIC-normalised log2 PC / PP of the two ions imaged in Figure 5H and in Figure 5I, split by sex, computed exactly as S16E computes it; CerP 40:1;O2 has no sorted measurement because the sorted lipidome contains no ceramide-phosphate species, and its facet says so.",
      "5G asks whether the two spatial assays agree about zonation itself, over the same 126 sorted-to-MALDI matches as S16F: one point per matched ion, the mean of the two sexes' log2 PC / PP in each assay, with the female and the male correlations printed beside the overall one.",
      "S16G sets the bulk FCG liver sex bias, the sorted-hepatocyte sex bias and zonation, and the MALDI-MSI Experiment 4 sex bias and zonation against one another, species by species, over the 97 sorted-to-MALDI matches of S16F that also have a bulk FCG measurement; the sorted cohort is the bridge because it shares names with the bulk lipidome and masses with MALDI.",
      "6J draws one curve for each gonadal sex and zone: the mean relative abundance of the chain-resolved sphingolipids of each N-acyl chain length (sample-median-centred log2 raw areas, both ion modes, one mean per mouse and fraction), with the median male-minus-female limma t of every length kept as a source table. It tests the mean of each chain length per mouse for sex inside each zone, zonation inside each sex and their interaction."))
}
