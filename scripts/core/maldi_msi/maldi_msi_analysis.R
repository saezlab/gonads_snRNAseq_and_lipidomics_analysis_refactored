# MALDI-MSI lipid zonation: statistics, panels and tables for Workflow 24.
#
# Experiment 4 (primary): six tissue-microarray cores, one per mouse, three per sex, negative ion mode.
#   One mean raw intensity per ion, mouse and zone. Per-sex zonation by paired t-test across mice, sex
#   differences per zone by Welch t-test, the sex x zone interaction by a pooled t-test on the per-mouse
#   log2 PC / PP. BH across ions. This reproduces the Experiment 4 FISH-zone analysis notebook.
# Experiment 2 (independent experiment): one whole section per sex. Effects are log2 ratios of
#   section x zone means; with one section per sex they describe effect sizes, not tests across mice.
# Both experiments use the text rule for the zonation x sex categories: |combined zonation log2FC| > 0.05
#   and |combined sex log2FC| > 0.2, where the combined zonation effect is the mean of the female and male
#   log2 PC / PP and the combined sex effect the mean of the pericentral and periportal log2 F / M.

MALDI_DATA <- "data/maldi_msi"
MALDI_EPS <- 1e-6
MALDI_ZONE_THRESHOLD <- 0.05
MALDI_SEX_THRESHOLD <- 0.2
MALDI_MATCH_MDA <- 5
MALDI_UNIQUE_MDA <- 10
MALDI_FIG4 <- data.frame(
  lipid = c("CerP 40:1;O2", "SM 40:1;O2", "PI 36:2", "PI 40:6"),
  expt4_id = c("3653", "3735", "3827", "3936"),
  expt2_id = c("9680", "9937", "10046", "10287"),
  expt2_pixel_column = c("rms_700.56", "rms_771.63", "rms_861.54", "rms_909.54"),
  panel = c("S15B", "S15B", "S15C", "S15C"), stringsAsFactors = FALSE)
MALDI_ZONE_SEX_COLOURS <- c(
  "Female pericentral" = "#bf2e2e", "Female periportal" = "#ff6969",
  "Male pericentral" = "#205cbc", "Male periportal" = "#7ba7ff",
  "Female, sex only" = "#f3c1c1", "Male, sex only" = "#c3d3f0", "Not sex-biased" = "grey80")

maldi_read <- function(path) {
  file <- file.path(MALDI_DATA, path)
  header <- names(utils::read.csv(file, nrows = 1L, check.names = FALSE))
  classes <- c(id = "character", core = "character")
  utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE,
    colClasses = classes[intersect(names(classes), header)], na.strings = c("", "NA"))
}

maldi_inputs <- function(pixels = TRUE) {
  files <- c(
    "expt4/samples.csv", "expt4/core_zone_means.csv", "expt4/notebook_results_fish.csv",
    "expt4/notebook_results_leiden.csv", "expt4/scils_annotations_readable.csv", "expt4/msms_identifications.csv",
    "expt2/sections.csv", "expt2/section_zone_means.csv", "expt2/notebook_results.csv",
    if (pixels) c("expt2/pixels.csv.gz", "expt4/pixels.csv.gz", "expt4/figure4ij_cores.npz"))
  paths <- file.path(MALDI_DATA, files)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing MALDI inputs: ", paste(missing, collapse = ", "), call. = FALSE)
  stats::setNames(paths, files)
}

maldi_mid <- function(table) (as.numeric(table$mz_low) + as.numeric(table$mz_high)) / 2

maldi_lfc <- function(a, b) log2((rowMeans(a) + MALDI_EPS) / (rowMeans(b) + MALDI_EPS))

# One p value per ion. A test that cannot be computed (constant values) gets p = 1, the rule of the analysis
# notebook. A warning counts such ions, so that they cannot pass for tested, non-significant ones.
maldi_row_p <- function(a, b, test) {
  p <- vapply(seq_len(nrow(a)), function(i) {
    tryCatch(test(a[i, ], b[i, ])$p.value, error = function(e) NA_real_)
  }, numeric(1))
  failed <- !is.finite(p)
  if (any(failed)) warning(sum(failed), " of ", length(p), " ion tests could not be computed; their p value is set to 1",
    call. = FALSE)
  p[failed] <- 1
  p
}

# Matrix (ions x cores) of mean intensity for one zone.
maldi_zone_matrix <- function(means, ids, cores, zone) {
  part <- means[means$zone == zone, , drop = FALSE]
  key <- paste(part$id, part$core)
  value <- part$mean_intensity[match(paste(rep(ids, times = length(cores)), rep(cores, each = length(ids))), key)]
  stopifnot(!anyNA(value))
  matrix(value, nrow = length(ids), dimnames = list(ids, cores))
}

expt4_statistics <- function(means, samples, notebook, method) {
  means <- means[means$zone_method == method, , drop = FALSE]
  ids <- notebook$id
  female <- samples$core[samples$sex == "Female"]
  male <- samples$core[samples$sex == "Male"]
  stopifnot(length(female) == 3L, length(male) == 3L, setequal(unique(means$id), ids))
  pc_f <- maldi_zone_matrix(means, ids, female, "pericentral")
  pp_f <- maldi_zone_matrix(means, ids, female, "periportal")
  pc_m <- maldi_zone_matrix(means, ids, male, "pericentral")
  pp_m <- maldi_zone_matrix(means, ids, male, "periportal")
  paired <- function(a, b) stats::t.test(a, b, paired = TRUE)
  welch <- function(a, b) stats::t.test(a, b, var.equal = FALSE)
  pooled <- function(a, b) stats::t.test(a, b, var.equal = TRUE)
  out <- data.frame(id = ids, mz = maldi_mid(notebook), mz_low = notebook$mz_low, mz_high = notebook$mz_high,
    blank_ratio = notebook$blank_ratio, vessel_score = notebook$vessel_score, flagged = as.logical(notebook$flagged),
    stringsAsFactors = FALSE)
  out$log2fc_pericentral_vs_periportal_female <- maldi_lfc(pc_f, pp_f)
  out$pval_pericentral_vs_periportal_female <- maldi_row_p(pc_f, pp_f, paired)
  out$log2fc_pericentral_vs_periportal_male <- maldi_lfc(pc_m, pp_m)
  out$pval_pericentral_vs_periportal_male <- maldi_row_p(pc_m, pp_m, paired)
  out$log2fc_female_vs_male_pericentral <- maldi_lfc(pc_f, pc_m)
  out$pval_female_vs_male_pericentral <- maldi_row_p(pc_f, pc_m, welch)
  out$log2fc_female_vs_male_periportal <- maldi_lfc(pp_f, pp_m)
  out$pval_female_vs_male_periportal <- maldi_row_p(pp_f, pp_m, welch)
  for (contrast in c("pericentral_vs_periportal_female", "pericentral_vs_periportal_male",
                     "female_vs_male_pericentral", "female_vs_male_periportal")) {
    out[[paste0("padj_", contrast)]] <- stats::p.adjust(out[[paste0("pval_", contrast)]], "BH")
  }
  d_f <- log2((pc_f + MALDI_EPS) / (pp_f + MALDI_EPS))
  d_m <- log2((pc_m + MALDI_EPS) / (pp_m + MALDI_EPS))
  colnames(d_f) <- paste0("log2_pc_vs_pp_core", female)
  colnames(d_m) <- paste0("log2_pc_vs_pp_core", male)
  out <- cbind(out, as.data.frame(d_f), as.data.frame(d_m))
  out$interaction_female_minus_male <- rowMeans(d_f) - rowMeans(d_m)
  out$pval_interaction <- maldi_row_p(d_f, d_m, pooled)
  out$padj_interaction <- NA_real_
  keep <- !out$flagged
  out$padj_interaction[keep] <- stats::p.adjust(out$pval_interaction[keep], "BH")
  out$complete_separation <- apply(d_f, 1, min) > apply(d_m, 1, max) | apply(d_f, 1, max) < apply(d_m, 1, min)
  maldi_categories(out, "log2fc_pericentral_vs_periportal_female", "log2fc_pericentral_vs_periportal_male",
    "log2fc_female_vs_male_pericentral", "log2fc_female_vs_male_periportal", eligible = keep)
}

# Combined effects and the text-rule categories.
maldi_categories <- function(table, zone_f, zone_m, sex_pc, sex_pp, eligible) {
  table$zonation_log2fc_combined <- (table[[zone_f]] + table[[zone_m]]) / 2
  table$sex_log2fc_combined <- (table[[sex_pc]] + table[[sex_pp]]) / 2
  zone_pass <- abs(table$zonation_log2fc_combined) > MALDI_ZONE_THRESHOLD
  sex_pass <- abs(table$sex_log2fc_combined) > MALDI_SEX_THRESHOLD
  sex <- ifelse(table$sex_log2fc_combined > 0, "Female", "Male")
  zone <- ifelse(table$zonation_log2fc_combined > 0, "pericentral", "periportal")
  table$category <- ifelse(!eligible, "Excluded (QC flag)",
    ifelse(sex_pass & zone_pass, paste(sex, zone), ifelse(sex_pass, paste0(sex, ", sex only"), "Not sex-biased")))
  table
}

expt4_validate <- function(stats, notebook, method) {
  contrasts <- c("pericentral_vs_periportal_female", "pericentral_vs_periportal_male",
                 "female_vs_male_pericentral", "female_vs_male_periportal")
  for (contrast in contrasts) {
    for (prefix in c("log2fc_", "pval_", "padj_")) {
      ours <- stats[[paste0(prefix, contrast)]]
      theirs <- as.numeric(notebook[[paste0(prefix, contrast)]])
      # The notebook averaged float32 intensities; tolerances cover that rounding only.
      delta <- if (prefix == "log2fc_") max(abs(ours - theirs)) else max(abs(log10(ours) - log10(theirs)))
      message(sprintf("  Expt4 %s %s%s max difference %.2g", method, prefix, contrast, delta))
      if (delta > if (prefix == "log2fc_") 1e-4 else .05) stop(sprintf("Expt4 %s %s%s differs from the notebook by %.3g", method, prefix, contrast, delta),
        call. = FALSE)
    }
  }
  invisible(TRUE)
}

expt2_statistics <- function(means, sections, notebook, method = "fish_zone") {
  means <- means[means$zone_method == method, , drop = FALSE]
  ids <- notebook$id
  value <- function(sex, zone) {
    section <- sections$section[sections$sex == sex]
    part <- means[means$section == section & means$zone == zone, , drop = FALSE]
    out <- part$mean_intensity[match(ids, part$id)]
    stopifnot(!anyNA(out))
    out
  }
  lfc <- function(a, b) log2((a + MALDI_EPS) / (b + MALDI_EPS))
  pc_f <- value("Female", "pericentral"); pp_f <- value("Female", "periportal")
  pc_m <- value("Male", "pericentral"); pp_m <- value("Male", "periportal")
  out <- data.frame(id = ids, mz = maldi_mid(notebook), mz_low = notebook$mz_low, mz_high = notebook$mz_high,
    name = notebook$name, spatially_variable = as.logical(notebook$spatially_variable),
    vessel_corr = notebook$vessel_corr, stringsAsFactors = FALSE)
  out$log2fc_pericentral_vs_periportal_female <- lfc(pc_f, pp_f)
  out$log2fc_pericentral_vs_periportal_male <- lfc(pc_m, pp_m)
  out$log2fc_female_vs_male_pericentral <- lfc(pc_f, pc_m)
  out$log2fc_female_vs_male_periportal <- lfc(pp_f, pp_m)
  for (column in c("mean_female_pericentral", "mean_female_periportal", "mean_male_pericentral", "mean_male_periportal")) {
    out[[column]] <- switch(column, mean_female_pericentral = pc_f, mean_female_periportal = pp_f,
      mean_male_pericentral = pc_m, mean_male_periportal = pp_m)
  }
  maldi_categories(out, "log2fc_pericentral_vs_periportal_female", "log2fc_pericentral_vs_periportal_male",
    "log2fc_female_vs_male_pericentral", "log2fc_female_vs_male_periportal", eligible = rep(TRUE, nrow(out)))
}

expt2_validate <- function(stats, notebook) {
  for (column in c("logfc_pericentral_vs_periportal_female", "logfc_pericentral_vs_periportal_male",
                   "logfc_F_vs_M_pericentral", "logfc_F_vs_M_periportal")) {
    ours <- stats[[sub("^logfc_", "log2fc_", sub("F_vs_M", "female_vs_male", column))]]
    stopifnot(length(ours) == nrow(notebook), column %in% names(notebook))
    delta <- max(abs(ours - as.numeric(notebook[[column]])))
    message(sprintf("  Expt2 %s max difference from the bootstrap %.2g", column, delta))
    # The notebook reports the mean of 1,000 bootstrap log2FCs; the exact ratio of means differs by noise only.
    if (delta > .01) stop(sprintf("Expt2 %s differs from the notebook bootstrap by %.3g", column, delta), call. = FALSE)
  }
  counts <- table(factor(stats$category, levels = names(MALDI_ZONE_SEX_COLOURS)[1:4]))
  expected <- c(54L, 50L, 55L, 42L)
  if (!identical(as.integer(counts), expected)) {
    stop("Expt2 category counts ", paste(counts, collapse = "/"), " do not reproduce 54/50/55/42.", call. = FALSE)
  }
  invisible(counts)
}

# One-to-one m/z matches between the experiments: nearest Expt4 ion within 5 mDa and no second Expt4 ion within 10 mDa.
maldi_match <- function(expt2, expt4) {
  rows <- lapply(seq_len(nrow(expt2)), function(i) {
    delta <- abs(expt4$mz - expt2$mz[i]) * 1000
    j <- which.min(delta)
    if (delta[j] < MALDI_MATCH_MDA && sum(delta < MALDI_UNIQUE_MDA) == 1L) {
      data.frame(expt2_id = expt2$id[i], expt4_id = expt4$id[j], delta_mda = (expt4$mz[j] - expt2$mz[i]) * 1000)
    }
  })
  dplyr::bind_rows(rows)
}

maldi_agreement <- function(expt2, expt4, matches) {
  a <- expt2[match(matches$expt2_id, expt2$id), ]
  b <- expt4[match(matches$expt4_id, expt4$id), ]
  keep <- !b$flagged
  a <- a[keep, ]; b <- b[keep, ]; matches <- matches[keep, ]
  measures <- c(
    "Zonation, female (log2 PC / PP)" = "log2fc_pericentral_vs_periportal_female",
    "Zonation, male (log2 PC / PP)" = "log2fc_pericentral_vs_periportal_male",
    "Sex, pericentral (log2 F / M)" = "log2fc_female_vs_male_pericentral",
    "Sex, periportal (log2 F / M)" = "log2fc_female_vs_male_periportal")
  points <- dplyr::bind_rows(lapply(names(measures), function(label) {
    data.frame(measure = label, expt2_id = a$id, expt4_id = b$id, expt2 = a[[measures[[label]]]],
      expt4 = b[[measures[[label]]]])
  }))
  points$measure <- factor(points$measure, levels = names(measures))
  summary <- dplyr::bind_rows(lapply(split(points, points$measure), function(part) {
    data.frame(measure = as.character(part$measure[1]), n_ions = nrow(part),
      pearson_r = stats::cor(part$expt2, part$expt4), spearman_rho = stats::cor(part$expt2, part$expt4, method = "spearman"),
      same_sign_fraction = mean(sign(part$expt2) == sign(part$expt4)))
  }))
  categories <- data.frame(expt2_id = a$id, expt4_id = b$id, expt2_category = a$category, expt4_category = b$category)
  list(points = points, summary = summary, categories = categories)
}

maldi_msms_table <- function(msms, expt4, expt2, matches) {
  ions <- unique(msms[c("lipid", "precursor_mz")])
  link <- dplyr::bind_rows(lapply(seq_len(nrow(ions)), function(i) {
    j <- which.min(abs(expt4$mz - ions$precursor_mz[i]))
    m <- matches[matches$expt4_id == expt4$id[j], , drop = FALSE]
    k <- if (nrow(m)) match(m$expt2_id, expt2$id) else NA_integer_
    data.frame(lipid = ions$lipid[i], expt4_id = expt4$id[j], expt4_mz = expt4$mz[j],
      expt2_id = if (nrow(m)) expt2$id[k] else NA_character_, expt2_mz = if (nrow(m)) expt2$mz[k] else NA_real_,
      expt2_minus_expt4_mda = if (nrow(m)) -m$delta_mda else NA_real_)
  }))
  dplyr::left_join(msms, link, by = "lipid")
}

# ---- panels ----

# Labels for the four ions shown in 3I-J. In the main figure they sit at fixed positions in a margin left
# of the data (PI 36:2 to its lower right) with long straight connectors, so each label is unambiguously
# tied to its point. The supplementary version (maldi_whole_section_ions) places them the same way, in the space below the
# data: CerP and SM 40:1;O2 lie on almost the same point, and repelled labels landed on the cloud.
# Beside the four confirmed ions (bold), Figures 4G and 4H name one ion for each sex-by-zone group that has none of
# them (plain): of the group's ions matched to a sorted lipid, the one whose zonation the two assays agree on most
# strongly - same direction, and the largest smaller of the two |log2 PC / PP|. maldi_rule_ions() applies the rule to
# the ions of Figure 4G, and that panel stops if the outcome is no longer these three. The names are m/z matches.
MALDI_RULE_IONS <- data.frame(lipid = c("PE 40:3", "CL 74:8", "PS 38:6"), expt4_id = c("3765", "4046", "3776"),
  species = c("PE(20:0_20:3)", "CL(18:1_18:2_18:2_20:3)", "PS(16:0_22:6)"),
  category = c("Female pericentral", "Female periportal", "Male periportal"), stringsAsFactors = FALSE)
maldi_rule_ions <- function(ions) {
  groups <- setdiff(names(MALDI_ZONE_SEX_COLOURS)[1:4], ions$maldi_category[nzchar(ions$maldi_figure4_lipid) &
    !is.na(ions$maldi_figure4_lipid)])
  agreed <- ifelse(sign(ions$sorted_zonation) == sign(ions$maldi_zonation),
    pmin(abs(ions$sorted_zonation), abs(ions$maldi_zonation)), 0)
  ions[vapply(groups, function(g) which.max(ifelse(ions$maldi_category == g, agreed, -1)), 1L), , drop = FALSE]
}
# The side of the plotting area on the 62 x 62 mm page, rounded down.
MALDI_SCATTER_AREA_PT <- 134
maldi_scatter_labels <- function(labels, main_figure) {
  labels$label_colour <- ifelse(grepl("only|Not", labels$category), "grey30",
    MALDI_ZONE_SEX_COLOURS[as.character(labels$category)])
  spots <- data.frame(label = c("PI 40:6", "CerP 40:1;O2", "SM 40:1;O2", "PI 36:2"),
    text_x = c(-.56, -.31, -.42, .30), text_y = c(-.30, -.66, -1.42, -1.42), hjust = c(1, 1, 1, 0))
  if (!main_figure) {
    spots$text_x <- c(-.51, .08, -.31, .13)
    spots$text_y <- c(-1.07, -3.40, -2.60, -2.60)
    spots$hjust <- c(1, 0, 1, 0)
  }
  if (main_figure) spots <- rbind(spots, data.frame(label = MALDI_RULE_IONS$lipid,
    text_x = c(-.56, .46, .50), text_y = c(1.32, 1.20, -.90), hjust = c(1, 0, 0)))
  stopifnot(setequal(spots$label, labels$label))
  labels <- merge(labels, spots, by = "label")
  labels$segment_x <- labels$text_x + ifelse(labels$hjust == 1, .01, -.01)
  # Every name of the main-figure panel stands inside the plotting area and clear of both axes (James,
  # 29 December 2026). The limits are +/-1.14 and +/-1.55 with ggplot's 5% of the span beyond them.
  if (main_figure) {
    per_pt <- c(2.508, 3.41) / MALDI_SCATTER_AREA_PT
    wide <- vapply(labels$label, msp_width_pt, numeric(1L), size = 7, face = "bold") * per_pt[1L]
    left <- labels$text_x - labels$hjust * wide
    stopifnot("A Figure 4H ion name is not inside the plotting area" =
      all(left > -1.254 + 2 * per_pt[1L] & left + wide < 1.254 - 2 * per_pt[1L]) &&
      all(abs(labels$text_y) + .5 * 7 * per_pt[2L] < 1.705 - 2 * per_pt[2L]))
  }
  layers <- list(
    ggplot2::geom_segment(data = labels, ggplot2::aes(x = segment_x, y = text_y, xend = zonation_pp_vs_pc,
      yend = sex_log2fc_combined), colour = labels$label_colour, linewidth = .25, inherit.aes = FALSE),
    ggplot2::geom_text(data = labels, ggplot2::aes(x = text_x, y = text_y, label = label, hjust = hjust),
      colour = labels$label_colour, size = 7 / ggplot2::.pt, fontface = if (main_figure) ifelse(labels$label %in% MALDI_FIG4$lipid, "bold", "plain") else "plain", family = manuscript_panel_font,
      inherit.aes = FALSE))
  if (!main_figure) return(layers)
  c(layers, list(ggplot2::coord_cartesian(xlim = c(-1.14, 1.14), ylim = c(-1.55, 1.55), clip = "off")))  # symmetric, as in 3D (21 Dec)
}

# Formatted like Figure 4E: x = zonation as PP vs PC (pericentral on the left), so the quadrant colours sit
# where they do in 3C-D (female PC top left dark red, male PC bottom left dark blue). The saved
# zonation_log2fc_combined column stays log2 PC / PP; only the plotted axis is negated.
maldi_scatter <- function(table, title_n, label_ids, main_figure = FALSE) {
  shown <- table[table$category != "Excluded (QC flag)", , drop = FALSE]
  shown$category <- factor(shown$category, levels = rev(names(MALDI_ZONE_SEX_COLOURS)))
  shown <- shown[order(shown$category), ]
  shown$zonation_pp_vs_pc <- -shown$zonation_log2fc_combined
  labels <- shown[match(label_ids, shown$id), , drop = FALSE]
  labels$label <- MALDI_FIG4$lipid
  if (main_figure) {
    rule <- shown[match(MALDI_RULE_IONS$expt4_id, as.character(shown$id)), , drop = FALSE]
    rule$label <- MALDI_RULE_IONS$lipid
    stopifnot("An ion named in Figure 4H has left its group" = identical(as.character(rule$category), MALDI_RULE_IONS$category))
    labels <- rbind(labels, rule)
  }
  ggplot2::ggplot(shown, ggplot2::aes(zonation_pp_vs_pc, sex_log2fc_combined, colour = category)) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * MALDI_ZONE_THRESHOLD, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_hline(yintercept = c(-1, 1) * MALDI_SEX_THRESHOLD, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(size = 1.05) +
    maldi_scatter_labels(labels, main_figure) +
    ggplot2::scale_colour_manual(values = MALDI_ZONE_SEX_COLOURS, guide = "none") +
    # Axis titles follow Figure 4E and first-submission 3G. The main-figure panel (now 4H) also drops the
    # in-panel title, which its legend states, and uses first-submission 3G's ticks and bold lipid names; maldi_whole_section_ions keeps its title to tell
    # Experiment 2 from Experiment 4 and default ticks to reach its outlying ion.
    (if (main_figure) list(
      ggplot2::scale_x_continuous(breaks = seq(-.5, .5, .25), labels = msp_sparse_labels(c(-.5, 0, .5))),
      ggplot2::scale_y_continuous(breaks = seq(-1.5, 1.5, .75), labels = msp_sparse_labels(c(-1.5, 0, 1.5))))) +
    ggplot2::labs(x = msp_axis_title("Zonation", "bias (logFC)"), y = msp_axis_title("Sex", "bias (logFC)"),
      title = if (!main_figure) title_n) +
    msp_theme() + ggplot2::theme(plot.title = ggplot2::element_text(size = 7, hjust = .5)) +
    # THE MAIN-FIGURE PANEL'S PAGE IS SEE-THROUGH (James, 28 December 2026: "5G: the box is cropped
    # below the plot... sending the plot to the back or using a transparent background should fix
    # it"). The outer L of connectors_4() has its bottom rule at 745.66 pt and Figure 4H's page runs
    # 571.024 to 746.02, so the rule falls inside the page and an opaque page paints it out.
    # theme_classic() fills plot.background white over the WHOLE page and strokes its border white
    # too, so a transparent save device is not enough on its own: the plot background has to go as
    # well. Exactly the cure Figure 1D was given in 27f13731, and for the same reason.
    # panel.background is untouched, so the data region looks as it did.
    (if (main_figure) ggplot2::theme(plot.background = ggplot2::element_blank()))
}

maldi_per_mouse_panel <- function(stats4, samples) {
  rows <- stats4[match(MALDI_FIG4$expt4_id, stats4$id), ]
  columns <- grep("^log2_pc_vs_pp_core", names(rows), value = TRUE)
  points <- dplyr::bind_rows(lapply(seq_len(nrow(rows)), function(i) {
    core <- sub("log2_pc_vs_pp_core", "", columns)
    data.frame(lipid = MALDI_FIG4$lipid[i], core = core, sex = samples$sex[match(core, samples$core)],
      log2_PC_vs_PP = unlist(rows[i, columns]))
  }))
  points$lipid <- factor(points$lipid, levels = MALDI_FIG4$lipid)
  means <- dplyr::summarise(dplyr::group_by(points, lipid, sex), mean = mean(log2_PC_vs_PP), .groups = "drop")
  span <- diff(range(points$log2_PC_vs_PP))
  labels <- data.frame(lipid = factor(MALDI_FIG4$lipid, levels = MALDI_FIG4$lipid), y = max(points$log2_PC_vs_PP) + .16 * span,
    label = sprintf("Sex × zone\np = %s", formatC(rows$pval_interaction, digits = 2, format = "g")))
  palette <- get_color_palette("gonadal")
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
    ggplot2::labs(x = NULL, y = "MALDI-MSI per mouse log2 PC / PP") +
    msp_theme(7.5) + ggplot2::theme(strip.text = ggplot2::element_text(size = 7.5),
      axis.ticks.x = ggplot2::element_blank(), legend.position = "none")
  list(plot = plot, points = points,
    stats = rows[c("id", "mz", "log2fc_pericentral_vs_periportal_female", "pval_pericentral_vs_periportal_female",
      "log2fc_pericentral_vs_periportal_male", "pval_pericentral_vs_periportal_male", "interaction_female_minus_male",
      "pval_interaction", "padj_interaction", "complete_separation")])
}

maldi_agreement_panel <- function(agreement) {
  summary <- agreement$summary
  summary$measure <- factor(summary$measure, levels = levels(agreement$points$measure))
  summary$label <- sprintf("r = %.2f\nsame sign %.0f%%", summary$pearson_r, 100 * summary$same_sign_fraction)
  ggplot2::ggplot(agreement$points, ggplot2::aes(expt2, expt4)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = .25) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = .25) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey45", linewidth = .25) +
    ggplot2::geom_point(size = .6, stroke = 0, alpha = .7) +
    ggplot2::geom_text(data = summary, ggplot2::aes(x = -Inf, y = Inf, label = label), hjust = -.08, vjust = 1.15,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font, lineheight = .95) +
    ggplot2::facet_wrap(~measure, nrow = 1, scales = "free") +
    ggplot2::labs(x = "Experiment 2 (one section per sex), log2FC",
      y = "Experiment 4 (3 mice per sex), log2FC") +
    msp_theme(7) + msp_plain_strips(7)
}

# Expt2 images: rows = registered Cyp2f2 FISH and the ions of one Figure 4 panel, columns = female and male section.
maldi_image_panel <- function(pixels, sections, panel) {
  ions <- MALDI_FIG4[MALDI_FIG4$panel == panel, , drop = FALSE]
  pixel_um <- 15
  bar_um <- 500
  sexes <- c("Female", "Male")
  tiles <- list()
  fish_limits <- lapply(stats::setNames(sexes, sexes), function(sex) {
    v <- pixels$fish_cyp2f2[pixels$section == sections$section[sections$sex == sex]]
    stats::quantile(v, c(.01, .995))
  })
  make <- function(sex, channel) {
    part <- pixels[pixels$section == sections$section[sections$sex == sex], , drop = FALSE]
    if (channel == "Cyp2f2") {
      lim <- fish_limits[[sex]]
      value <- pmin(pmax((part$fish_cyp2f2 - lim[1]) / diff(lim), 0), 1)
    } else {
      # Contrast is set per section (0 to the section's 99.5th percentile) so that the zonal pattern is visible
      # in both sexes; the sex difference in abundance is quantified in Figure 4H and S16D, not read from colour.
      column <- ions$expt2_pixel_column[ions$lipid == channel]
      lim <- stats::quantile(part[[column]], .995)
      value <- pmin(part[[column]] / lim, 1)
    }
    x0 <- min(part$x_pixel); y0 <- min(part$y_pixel)
    data <- data.frame(x = part$x_pixel - x0, y = part$y_pixel - y0, value = value)
    bar <- data.frame(x = max(data$x) - bar_um / pixel_um - 4, xend = max(data$x) - 4, y = -6)
    low <- if (channel == "Cyp2f2") "black" else "#000004"
    high <- if (channel == "Cyp2f2") "#3ddc84" else NULL
    plot <- ggplot2::ggplot(data, ggplot2::aes(x, y, fill = value)) + ggplot2::geom_raster() +
      ggplot2::coord_fixed(expand = FALSE, clip = "off") + ggplot2::theme_void(base_family = manuscript_panel_font) +
      ggplot2::theme(legend.position = "none", plot.background = ggplot2::element_rect(fill = "black", colour = NA),
        plot.title = ggplot2::element_text(colour = "white", size = 7, hjust = .03, margin = ggplot2::margin(.8, 0, .8, 0, "mm")),
        plot.margin = ggplot2::margin(.6, .6, .6, .6, "mm")) +
      ggplot2::labs(title = if (channel == "Cyp2f2") paste(sex, "–", "Cyp2f2 RNA FISH") else
        sprintf("%s (m/z %s)", channel, c("CerP 40:1;O2" = "700.56", "SM 40:1;O2" = "771.64", "PI 36:2" = "861.55",
          "PI 40:6" = "909.55")[[channel]]))
    plot <- if (channel == "Cyp2f2") plot + ggplot2::scale_fill_gradient(low = low, high = high, limits = c(0, 1)) else
      plot + ggplot2::scale_fill_viridis_c(option = "inferno", limits = c(0, 1))
    if (sex == "Male") plot <- plot + ggplot2::geom_segment(data = bar, ggplot2::aes(x = x, xend = xend, y = y, yend = y),
      inherit.aes = FALSE, colour = "white", linewidth = .6)
    plot
  }
  channels <- c("Cyp2f2", ions$lipid)
  plots <- unlist(lapply(channels, function(channel) lapply(sexes, function(sex) make(sex, channel))), recursive = FALSE)
  patchwork::wrap_plots(plots, ncol = 2, byrow = TRUE)
}

# maldi_whole_section_zones: FISH zone assignment and Leiden zones on the two Expt2 sections.
maldi_zone_panel <- function(pixels, sections) {
  data <- dplyr::bind_rows(lapply(seq_len(nrow(sections)), function(i) {
    part <- pixels[pixels$section == sections$section[i], , drop = FALSE]
    rbind(
      data.frame(sex = sections$sex[i], method = "Cyp2f2 RNA FISH zones", x = part$x_pixel - min(part$x_pixel),
        y = part$y_pixel - min(part$y_pixel), zone = ifelse(part$tissue_pixel == 1, part$fish_zone, "Excluded")),
      data.frame(sex = sections$sex[i], method = "MALDI Leiden zones", x = part$x_pixel - min(part$x_pixel),
        y = part$y_pixel - min(part$y_pixel), zone = ifelse(part$tissue_pixel == 1, part$maldi_zone, "Excluded")))
  }))
  data$fill <- ifelse(data$zone %in% c("pericentral", "periportal"), paste(data$sex, data$zone), "Excluded")
  colours <- c(MALDI_ZONE_SEX_COLOURS[1:4], Excluded = "grey88")
  ggplot2::ggplot(data, ggplot2::aes(x, y, fill = fill)) + ggplot2::geom_raster() +
    ggplot2::facet_grid(method ~ sex) + ggplot2::coord_fixed(expand = FALSE) +
    ggplot2::scale_fill_manual(values = colours, name = NULL, breaks = names(colours),
      labels = c(names(colours)[1:4], "Excluded (vessel or edge)")) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 3, byrow = TRUE)) +
    ggplot2::theme_void(base_family = manuscript_panel_font, base_size = 7) +
    ggplot2::theme(legend.position = "bottom", legend.key.size = grid::unit(2.6, "mm"),
      legend.text = ggplot2::element_text(hjust = 0, margin = ggplot2::margin(l = 1, unit = "mm")),
      legend.margin = ggplot2::margin(1, 0, 1, 0, "mm"),
      strip.text = ggplot2::element_text(size = 7, margin = ggplot2::margin(1, 1, 1, 1, "mm")))
}

# ---- Cyp2f2-free zoning check (Experiment 4; Figure S16A-B) ----
#
# The reported Experiment 4 zones come from Cyp2e1/Cyp2f2 RNA FISH. Because Cyp2f2 expression is male-biased, the
# check re-zones every core from the lipid images alone: the Leiden pass-2 clusters of the analysis notebook (computed
# on all ions, Harmony-integrated across cores) are oriented by their distance from bile ducts, located as the
# brightest taurocholate pixels (m/z 514.28) of each core. No FISH signal enters the zones or their orientation.
MALDI_TAUROCHOLATE_COLUMN <- "rms_514.28"
MALDI_TAUROCHOLATE_TOP_PERCENT <- c(0.5, 1, 2)
# Display only: the upper limit of the S16A taurocholate grey ramp, as a quantile of each core's pixels. It is
# not used anywhere in the zoning, whose seed pixels are quantiles of the raw values (MALDI_TAUROCHOLATE_TOP_PERCENT).
MALDI_TAUROCHOLATE_DISPLAY_QUANTILE <- 0.98

maldi_read_expt4_pixels <- function(path = file.path(MALDI_DATA, "expt4/pixels.csv.gz")) {
  pixels <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
    colClasses = c(core = "character", leiden_pass2 = "character"))
  stopifnot(MALDI_TAUROCHOLATE_COLUMN %in% names(pixels), setequal(unique(pixels$core), sprintf("%02d", 1:6)))
  pixels
}

# Per core and seed threshold: distance (pixels) of every tissue pixel to the nearest of the brightest taurocholate
# pixels, and the probability that a cluster-1 pixel lies farther from a bile duct than a cluster-2 pixel (AUC).
expt4_taurocholate_orientation <- function(pixels, samples) {
  auc <- function(a, b) {
    r <- rank(c(a, b))
    (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * as.numeric(length(b)))
  }
  dplyr::bind_rows(lapply(samples$core, function(core) {
    part <- pixels[pixels$core == core, , drop = FALSE]
    tissue <- part$tissue_pixel == 1
    signal <- part[[MALDI_TAUROCHOLATE_COLUMN]]
    xy <- as.matrix(part[c("x_pixel", "y_pixel")])
    cluster <- part$leiden_pass2[tissue]
    dplyr::bind_rows(lapply(MALDI_TAUROCHOLATE_TOP_PERCENT, function(top) {
      seed <- signal >= stats::quantile(signal, 1 - top / 100)
      distance <- FNN::get.knnx(xy[seed, , drop = FALSE], xy[tissue, , drop = FALSE], k = 1)$nn.dist[, 1]
      medians <- vapply(c("1", "2", "3", "4"), function(k) stats::median(distance[cluster %in% k]), numeric(1))
      data.frame(core = core, sex = samples$sex[samples$core == core], top_percent = top, seed_pixels = sum(seed),
        cluster1_pixels = sum(cluster %in% "1"), cluster2_pixels = sum(cluster %in% "2"),
        median_distance_cluster1 = medians[["1"]], median_distance_cluster2 = medians[["2"]],
        median_distance_cluster3 = medians[["3"]], median_distance_cluster4 = medians[["4"]],
        auc_cluster1_farther = auc(distance[cluster %in% "1"], distance[cluster %in% "2"]))
    }))
  }))
}

# Zones from the orientation: in each core the Leiden cluster farther from bile ducts (AUC > 0.5 at every seed
# threshold) is pericentral, the other periportal; clusters 3-5 stay unassigned, as in the notebook. Stops unless
# the result is the notebook's stored Leiden zone for every tissue pixel.
expt4_leiden_zones <- function(pixels, orientation) {
  per_core <- dplyr::summarise(dplyr::group_by(orientation, core), c1_farther = all(auc_cluster1_farther > .5),
    c2_farther = all(auc_cluster1_farther < .5), .groups = "drop")
  if (any(!(per_core$c1_farther | per_core$c2_farther))) stop("Taurocholate orientation is not consistent across seed thresholds.", call. = FALSE)
  pc <- ifelse(per_core$c1_farther, "1", "2")[match(pixels$core, per_core$core)]
  pp <- ifelse(per_core$c1_farther, "2", "1")[match(pixels$core, per_core$core)]
  zone <- ifelse(pixels$tissue_pixel != 1, "unassigned", ifelse(pixels$leiden_pass2 %in% pc, "pericentral",
    ifelse(pixels$leiden_pass2 %in% pp, "periportal", "unassigned")))
  stored <- ifelse(pixels$tissue_pixel == 1, pixels$maldi_zone, "unassigned")
  if (!identical(zone, stored)) stop(sum(zone != stored), " tissue pixels differ from the stored Leiden zone.", call. = FALSE)
  zone
}

expt4_zone_agreement <- function(pixels, samples) {
  dplyr::bind_rows(lapply(samples$core, function(core) {
    part <- pixels[pixels$core == core & pixels$tissue_pixel == 1, , drop = FALSE]
    stopifnot(all(part$fish_zone %in% c("pericentral", "periportal")))
    both <- part$maldi_zone %in% c("pericentral", "periportal")
    f <- part$fish_zone[both] == "periportal"; l <- part$maldi_zone[both] == "periportal"
    observed <- mean(f == l)
    expected <- mean(f) * mean(l) + (1 - mean(f)) * (1 - mean(l))
    data.frame(core = core, sex = samples$sex[samples$core == core], tissue_pixels = nrow(part),
      leiden_unassigned = sum(!both), compared_pixels = sum(both), agreement = observed,
      cohens_kappa = (observed - expected) / (1 - expected),
      periportal_fraction_fish = mean(part$fish_zone == "periportal"), periportal_fraction_leiden = mean(l),
      fish_pericentral_leiden_periportal = sum(!f & l), fish_periportal_leiden_pericentral = sum(f & !l))
  }))
}

# FISH- versus Leiden-zone estimates of the same ions (unflagged ions only).
expt4_zoning_comparison <- function(fish, leiden) {
  stopifnot(identical(fish$id, leiden$id))
  keep <- !fish$flagged
  measures <- c(
    "Zonation, female (log2 PC / PP)" = "log2fc_pericentral_vs_periportal_female",
    "Zonation, male (log2 PC / PP)" = "log2fc_pericentral_vs_periportal_male",
    "Sex, pericentral (log2 F / M)" = "log2fc_female_vs_male_pericentral",
    "Sex, periportal (log2 F / M)" = "log2fc_female_vs_male_periportal")
  points <- dplyr::bind_rows(lapply(names(measures), function(label) {
    data.frame(measure = label, id = fish$id[keep], mz = fish$mz[keep], fish = fish[[measures[[label]]]][keep],
      leiden = leiden[[measures[[label]]]][keep])
  }))
  points$measure <- factor(points$measure, levels = names(measures))
  summary <- dplyr::bind_rows(lapply(split(points, points$measure), function(part) {
    data.frame(measure = as.character(part$measure[1]), n_ions = nrow(part), pearson_r = stats::cor(part$fish, part$leiden),
      same_sign_fraction = mean(sign(part$fish) == sign(part$leiden)))
  }))
  categories <- data.frame(id = fish$id[keep], mz = fish$mz[keep], fish_category = fish$category[keep],
    leiden_category = leiden$category[keep])
  list(points = points, summary = summary, categories = categories)
}

maldi_core_label <- function(core, samples) paste(samples$sex[match(core, samples$core)], "mouse", as.integer(core))

maldi_core_order <- function(samples) c(samples$core[samples$sex == "Female"], samples$core[samples$sex == "Male"])

# S16A: per core, taurocholate image (bile ducts), FISH zones and lipid-only Leiden zones.
maldi_expt4_zone_maps <- function(pixels, samples) {
  order <- maldi_core_order(samples)
  pixels <- pixels[pixels$core %in% order, , drop = FALSE]
  pixels$x <- pixels$x_pixel - stats::ave(pixels$x_pixel, pixels$core, FUN = min)
  pixels$y <- pixels$y_pixel - stats::ave(pixels$y_pixel, pixels$core, FUN = min)
  pixels$panel <- factor(maldi_core_label(pixels$core, samples), levels = maldi_core_label(order, samples))
  pixels$sex <- samples$sex[match(pixels$core, samples$core)]
  # Taurocholate is drawn on the inverted grey scale of Figure 4I (white = 0, black = the display
  # maximum), set there by lipid_tile() in scripts/core/maldi_msi/figure_4ij_expt4.py as
  # 1 - min(value / limit, 1) shown with matplotlib's linear "gray" map. The distribution is steeply
  # right-skewed - the median tissue pixel sits at 6-14% of its core's 99.5th percentile, because the
  # brightest taurocholate lies in the bile ducts and vessels, which the tissue mask excludes - so on
  # the old inferno map almost the whole tile read as near-black and the ducts were a few bright
  # specks. Inverting the ramp puts that same mass of pixels at near-white and leaves the ducts as
  # the only ink on the tile. The upper limit was the 99.5th percentile until 25 December 2026, at
  # which the taurocholate row read as rather weak; it is now the 98th percentile
  # (MALDI_TAUROCHOLATE_DISPLAY_QUANTILE), which saturates the duct cores and makes the portal network
  # legible in all six tiles instead of three. Adding gamma or a square-root ramp was tried again and
  # rejected for the reason recorded before: it darkens the parenchyma and the ducts stop standing out
  # against it. This limit is display only and is recorded as taurocholate_display_max in the S16A
  # source data; the zoning and its seed pixels are unchanged, because the seeds are quantiles of the
  # raw values. The ions that could replace taurocholate were measured on 25 December 2026 and none
  # does better as an anatomical landmark: m/z 514.28 has the highest Moran's I of all 564 Experiment 4
  # ions and of all 373 Experiment 2 ions, and the highest vessel score (0.997).
  limit <- stats::ave(pixels[[MALDI_TAUROCHOLATE_COLUMN]], pixels$core,
    FUN = function(v) stats::quantile(v, MALDI_TAUROCHOLATE_DISPLAY_QUANTILE))
  pixels$taurocholate <- pmin(pixels[[MALDI_TAUROCHOLATE_COLUMN]] / limit, 1)
  base <- list(ggplot2::geom_raster(), ggplot2::coord_fixed(expand = FALSE), ggplot2::scale_y_reverse(),
    ggplot2::theme_void(base_family = manuscript_panel_font, base_size = 7),
    ggplot2::theme(strip.text.x = ggplot2::element_text(size = 7, margin = ggplot2::margin(.5, 0, 1, 0, "mm")),
      strip.text.y = ggplot2::element_text(size = 7, angle = 90, margin = ggplot2::margin(0, .5, 0, 1, "mm")),
      legend.position = "bottom", legend.key.size = grid::unit(2.6, "mm"), legend.text = ggplot2::element_text(size = 7),
      panel.spacing = grid::unit(1.2, "mm")))
  tc <- ggplot2::ggplot(transform(pixels, row = "Taurocholate\n(m/z 514.28)"), ggplot2::aes(x, y, fill = taurocholate)) + base +
    ggplot2::facet_grid(row ~ panel) +
    ggplot2::scale_fill_gradientn(colours = grDevices::grey(seq(1, 0, length.out = 256)), limits = c(0, 1),
      breaks = c(0, 1), labels = c("0", "max"), name = "Taurocholate\n(0 to 98th percentile)") +
    # A hairline frame, because the low end of the ramp is white and would otherwise vanish into the page.
    # The frame has to come from the theme: guide_colourbar's own frame.colour is deprecated in ggplot2 4
    # and draws only the top and bottom edges.
    ggplot2::guides(fill = ggplot2::guide_colourbar(barwidth = grid::unit(16, "mm"), barheight = grid::unit(1.8, "mm"),
      title.position = "top", title.theme = ggplot2::element_text(size = 7, family = manuscript_panel_font),
      theme = ggplot2::theme(legend.ticks = ggplot2::element_blank(),
        legend.frame = ggplot2::element_rect(colour = "black", fill = NA, linewidth = .2 / ggplot2::.pt))))
  zones <- dplyr::bind_rows(
    transform(pixels, row = "Cyp2e1 / Cyp2f2\nFISH zones", zone = pixels$fish_zone),
    transform(pixels, row = "Lipid-only\nLeiden zones", zone = pixels$maldi_zone))
  zones$row <- factor(zones$row, levels = c("Cyp2e1 / Cyp2f2\nFISH zones", "Lipid-only\nLeiden zones"))
  zones$fill <- ifelse(zones$tissue_pixel != 1, "Excluded",
    ifelse(zones$zone %in% c("pericentral", "periportal"), paste(zones$sex, zones$zone), "Unassigned cluster"))
  colours <- c(MALDI_ZONE_SEX_COLOURS[1:4], "Unassigned cluster" = "grey68", Excluded = "grey91")
  zm <- ggplot2::ggplot(zones, ggplot2::aes(x, y, fill = fill)) + base + ggplot2::facet_grid(row ~ panel) +
    ggplot2::scale_fill_manual(values = colours, breaks = names(colours), name = NULL,
      labels = c(names(colours)[1:4], "Leiden cluster 3-5 (unassigned)", "Excluded (vessel, edge)")) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2, byrow = TRUE)) +
    ggplot2::theme(strip.text.x = ggplot2::element_blank())
  patchwork::wrap_plots(tc, zm, ncol = 1, heights = c(1, 2)) + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal")
}

# maldi_zoning_agreement: bile-duct orientation of the Leiden clusters, and agreement of the two zonings per mouse.
maldi_expt4_orientation_panel <- function(orientation, agreement, samples) {
  palette <- get_color_palette("gonadal")
  sex_colours <- c(Female = palette[["Ovaries"]], Male = palette[["Testes"]])
  order <- maldi_core_order(samples)
  orientation$mouse <- factor(orientation$core, levels = order, labels = as.integer(order))
  orientation$seeds <- factor(paste0("Top ", orientation$top_percent, "%"), levels = paste0("Top ", MALDI_TAUROCHOLATE_TOP_PERCENT, "%"))
  a <- ggplot2::ggplot(orientation, ggplot2::aes(mouse, auc_cluster1_farther, colour = sex, shape = seeds)) +
    ggplot2::geom_hline(yintercept = .5, linetype = "dashed", colour = "grey45", linewidth = .25) +
    ggplot2::geom_point(size = 1.4, stroke = .4) +
    ggplot2::scale_colour_manual(values = sex_colours, guide = "none") +
    ggplot2::scale_shape_manual(values = c(1, 16, 17), name = "Taurocholate\nseed pixels") +
    ggplot2::scale_y_continuous(limits = c(.45, .8), breaks = seq(.5, .8, .1)) +
    ggplot2::labs(x = "Mouse", y = "P(cluster 1 farther from\nbile ducts than cluster 2)") +
    msp_theme(7) + ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(2.4, "mm"),
      legend.title = ggplot2::element_text(size = 7), legend.text = ggplot2::element_text(size = 7))
  long <- dplyr::bind_rows(
    data.frame(agreement[c("core", "sex")], measure = "Pixel agreement", value = agreement$agreement),
    data.frame(agreement[c("core", "sex")], measure = "Cohen's kappa", value = agreement$cohens_kappa))
  long$measure <- factor(long$measure, levels = c("Pixel agreement", "Cohen's kappa"))
  means <- dplyr::summarise(dplyr::group_by(long, measure, sex), mean = mean(value), .groups = "drop")
  b <- ggplot2::ggplot(long, ggplot2::aes(sex, value, colour = sex)) +
    ggplot2::geom_crossbar(data = means, ggplot2::aes(y = mean, ymin = mean, ymax = mean), colour = "black", width = .5, linewidth = .27) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .12, height = 0, seed = 1), size = 1.3) +
    ggplot2::facet_wrap(~measure, nrow = 1) +
    ggplot2::scale_colour_manual(values = sex_colours, guide = "none") +
    ggplot2::scale_y_continuous(limits = c(.4, 1)) +
    ggplot2::labs(x = NULL, y = "FISH vs Leiden zones") +
    msp_theme(7) + ggplot2::theme(axis.ticks.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7))
  share <- dplyr::bind_rows(
    data.frame(agreement[c("core", "sex")], method = "FISH", value = agreement$periportal_fraction_fish),
    data.frame(agreement[c("core", "sex")], method = "Leiden", value = agreement$periportal_fraction_leiden))
  share$method <- factor(share$method, levels = c("FISH", "Leiden"))
  c <- ggplot2::ggplot(share, ggplot2::aes(method, value, colour = sex, group = core)) +
    ggplot2::geom_line(linewidth = .35) + ggplot2::geom_point(size = 1.3) +
    ggplot2::scale_colour_manual(values = sex_colours, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(.3, .8), breaks = seq(.3, .8, .1)) +
    ggplot2::labs(x = "Zones", y = "Periportal fraction\nof zoned tissue") +
    msp_theme(7) + ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(2.4, "mm"),
      legend.text = ggplot2::element_text(size = 7))
  patchwork::wrap_plots(a, b, c, nrow = 1, widths = c(1.1, 1.25, .6))
}

# S16B: ion effects with FISH zones (x) and lipid-only Leiden zones (y); the four Figure 4 lipids marked.
maldi_expt4_zoning_comparison_panel <- function(comparison) {
  summary <- comparison$summary
  summary$measure <- factor(summary$measure, levels = levels(comparison$points$measure))
  summary$label <- sprintf("r = %.2f\nsame sign %.0f%%", summary$pearson_r, 100 * summary$same_sign_fraction)
  marked <- comparison$points[comparison$points$id %in% MALDI_FIG4$expt4_id, , drop = FALSE]
  marked$lipid <- MALDI_FIG4$lipid[match(marked$id, MALDI_FIG4$expt4_id)]
  ggplot2::ggplot(comparison$points, ggplot2::aes(fish, leiden)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = .25) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = .25) +
    ggplot2::geom_point(size = .6, stroke = 0, alpha = .6, colour = "grey35") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey20", linewidth = .25) +
    ggplot2::geom_point(data = marked, colour = "#e08a00", size = 1.2) +
    ggrepel::geom_text_repel(data = marked, ggplot2::aes(label = lipid), size = 7 / ggplot2::.pt,
      family = manuscript_panel_font, colour = "black", min.segment.length = 0, segment.size = .2, seed = 1,
      box.padding = .25, max.overlaps = Inf) +
    ggplot2::geom_text(data = summary, ggplot2::aes(x = -Inf, y = Inf, label = label), hjust = -.08, vjust = 1.15,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font, lineheight = .95) +
    ggplot2::facet_wrap(~measure, nrow = 1, scales = "free") +
    ggplot2::labs(x = "Cyp2e1 / Cyp2f2 FISH zones, log2FC", y = "Lipid-only Leiden zones, log2FC") +
    msp_theme(7) + msp_plain_strips(7)
}
