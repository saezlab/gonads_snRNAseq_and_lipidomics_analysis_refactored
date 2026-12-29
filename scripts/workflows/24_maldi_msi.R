#!/usr/bin/env Rscript
# Workflow 24: MALDI-MSI lipid zonation by sex.
#   Figure 5G  Experiment 4 (3 mice per sex) zonation x sex scatter and category counts (Figure 5H until the
#              MALDI block rose into the left of the Xenium band on 28 December 2026, then 5E for part of
#              that day, until the relettering gave Figure 5 the order it is read in)
#   Figure 5H-I Experiment 4, one core per sex on one shared scale: Cyp2e1/Cyp2f2 RNA FISH and the four Figure 4
#               lipids (scripts/core/maldi_msi/figure_4ij_expt4.py; Python with numpy and matplotlib, MALDI_PY,
#               pinned in scripts/core/maldi_msi/environment.yml)
#   S16A-B      Experiment 2 whole-section images (registered Cyp2f2 FISH and the four Figure 4 lipids)
#   maldi_whole_section_zones        Experiment 2 FISH and Leiden zone assignments
#   S16C        On-tissue iPRM-PASEF MS/MS of the four Figure 4 lipids, set from the validation report's own images
#               (scripts/core/maldi_msi/figure_s16c_msms.py; same Python)
#   S15D        Experiment 4 per-mouse zonation of the four Figure 4 lipids, sex x zone interaction
#   maldi_whole_section_ions        Experiment 2 zonation x sex scatter (one section per sex)
#   S15C        Agreement between the experiments on one-to-one matched ions
#   S15A-B      Experiment 4 zoned without Cyp2f2: Leiden clusters of the lipid images oriented by bile-duct
#               (taurocholate) distance; zone maps, orientation and agreement per mouse, FISH vs Leiden ion effects
#   Table S26   Ion statistics for both experiments; MS/MS identification table
# Inputs are the small derived tables under data/maldi_msi (see its README for how they were made).
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/maldi_msi/maldi_msi_analysis.R")

run_maldi_msi <- function(args = commandArgs(TRUE)) {
  usage <- paste("Rscript scripts/workflows/24_maldi_msi.R --output=FRESH_DIRECTORY | --validate-only",
    "(Figure 5H-I need a Python with numpy and matplotlib: MALDI_PY, default python3)")
  if (identical(args, "--help")) { cat(usage, "\n"); return(invisible(NULL)) }
  validate <- "--validate-only" %in% args
  output <- sub("^--output=", "", grep("^--output=", args, value = TRUE))
  if (!validate && length(output) != 1L) stop(usage, call. = FALSE)
  unknown <- setdiff(args, c("--validate-only", grep("^--output=", args, value = TRUE)))
  if (length(unknown)) stop("Unknown arguments: ", paste(unknown, collapse = " "), "\n", usage, call. = FALSE)
  if (!validate) {
    protected <- c("results/current", "results/figure_panels", "data", "scripts")
    target <- normalizePath(output, mustWork = FALSE)
    if (dir.exists(output)) stop("Output directory exists; choose a fresh one: ", output, call. = FALSE)
    if (any(startsWith(target, normalizePath(protected, mustWork = FALSE)))) stop("Refusing to write under ", target, call. = FALSE)
  }

  paths <- maldi_inputs(pixels = !validate)
  samples <- maldi_read("expt4/samples.csv")
  means4 <- maldi_read("expt4/core_zone_means.csv")
  notebook4 <- list(fish_zone = maldi_read("expt4/notebook_results_fish.csv"),
                    maldi_zone = maldi_read("expt4/notebook_results_leiden.csv"))
  sections <- maldi_read("expt2/sections.csv")
  means2 <- maldi_read("expt2/section_zone_means.csv")
  notebook2 <- maldi_read("expt2/notebook_results.csv")
  msms <- maldi_read("expt4/msms_identifications.csv")
  annotations <- maldi_read("expt4/scils_annotations_readable.csv")
  stopifnot(nrow(notebook4$fish_zone) == 564L, nrow(notebook2) == 373L, nrow(samples) == 6L, nrow(sections) == 2L)

  stats4 <- lapply(names(notebook4), function(method) {
    out <- expt4_statistics(means4, samples, notebook4[[method]], method)
    expt4_validate(out, notebook4[[method]], method)
    out
  })
  names(stats4) <- names(notebook4)
  expt4 <- stats4$fish_zone
  expt2 <- expt2_statistics(means2, sections, notebook2, "fish_zone")
  counts2 <- expt2_validate(expt2, notebook2)
  expt2_leiden <- expt2_statistics(means2, sections, notebook2, "maldi_zone")
  stopifnot(all(MALDI_FIG4$expt4_id %in% expt4$id), all(MALDI_FIG4$expt2_id %in% expt2$id),
    !any(expt4$flagged[match(MALDI_FIG4$expt4_id, expt4$id)]))
  matches <- maldi_match(expt2, expt4)
  stopifnot(all(MALDI_FIG4$expt2_id %in% matches$expt2_id),
    identical(matches$expt4_id[match(MALDI_FIG4$expt2_id, matches$expt2_id)], MALDI_FIG4$expt4_id))
  agreement <- maldi_agreement(expt2, expt4, matches)

  levels4 <- names(MALDI_ZONE_SEX_COLOURS)[1:4]
  count <- function(table) as.integer(table(factor(table$category, levels = levels4)))
  summary <- data.frame(experiment = c("Experiment 4 (FISH zones)", "Experiment 4 (Leiden zones)", "Experiment 2 (FISH zones)",
      "Experiment 2 (Leiden zones)"),
    ions_tested = c(sum(!expt4$flagged), sum(!stats4$maldi_zone$flagged), nrow(expt2), nrow(expt2_leiden)),
    rbind(count(expt4), count(stats4$maldi_zone), count(expt2), count(expt2_leiden)))
  names(summary)[3:6] <- gsub(" ", "_", levels4)
  interaction <- maldi_per_mouse_panel(expt4, samples)
  message(sprintf("Figure 5G (Expt4, %d ions): %s", summary$ions_tested[1], paste(summary[1, 3:6], collapse = "/")))
  message(sprintf("maldi_whole_section_ions (Expt2, %d ions): %s", nrow(expt2), paste(counts2, collapse = "/")))
  message(paste(sprintf("S15D %s: interaction p = %.3g", MALDI_FIG4$lipid, interaction$stats$pval_interaction), collapse = "\n"))
  message(paste(sprintf("S15C %s: n = %d, r = %.2f, same sign %.0f%%", agreement$summary$measure, agreement$summary$n_ions,
    agreement$summary$pearson_r, 100 * agreement$summary$same_sign_fraction), collapse = "\n"))
  python <- Sys.getenv("MALDI_PY", "python3")
  if (!identical(suppressWarnings(system2(python, c("-c", shQuote("import numpy, matplotlib")), stdout = FALSE, stderr = FALSE)), 0L))
    stop("Figure 5H-I need a Python with numpy and matplotlib; set MALDI_PY (now '", python, "')", call. = FALSE)
  if (validate) {
    message("Validation passed: Expt4 statistics reproduce the notebook (FISH and Leiden), Expt2 reproduces 54/50/55/42, ",
      nrow(matches), " one-to-one matched ions.")
    return(invisible(NULL))
  }

  pixels <- utils::read.csv(paths[["expt2/pixels.csv.gz"]], stringsAsFactors = FALSE)
  stopifnot(setequal(unique(pixels$section), sections$section), all(MALDI_FIG4$expt2_pixel_column %in% names(pixels)))
  dir.create(file.path(output, "panels"), recursive = TRUE)
  dir.create(file.path(output, "source_data"))
  dir.create(file.path(output, "tables"))

  ms1 <- dplyr::summarise(dplyr::group_by(annotations, mz), ms1_candidate_annotations = paste(unique(name[!is.na(name) & name != ""]), collapse = "; "), .groups = "drop")
  annotate <- function(table) {
    j <- vapply(table$mz, function(m) { d <- abs(ms1$mz - m); if (min(d) < .01) which.min(d) else NA_integer_ }, integer(1))
    table$ms1_candidate_annotations <- ms1$ms1_candidate_annotations[j]
    table$figure4_lipid <- MALDI_FIG4$lipid[match(table$id, MALDI_FIG4$expt4_id)]
    table$msms_confirmed <- !is.na(table$figure4_lipid)
    table
  }
  expt4_table <- annotate(expt4)
  expt4_table$leiden_category <- stats4$maldi_zone$category[match(expt4_table$id, stats4$maldi_zone$id)]
  expt4_table$expt2_matched_id <- matches$expt2_id[match(expt4_table$id, matches$expt4_id)]
  expt2_table <- expt2
  expt2_table$figure4_lipid <- MALDI_FIG4$lipid[match(expt2_table$id, MALDI_FIG4$expt2_id)]
  expt2_table$leiden_category <- expt2_leiden$category
  expt2_table$expt4_matched_id <- matches$expt4_id[match(expt2_table$id, matches$expt2_id)]
  msms_table <- maldi_msms_table(msms, expt4, expt2, matches)

  write <- function(table, path) utils::write.csv(table, file.path(output, path), row.names = FALSE, na = "")
  write(expt4_table, "tables/TableS26_expt4_ion_statistics.csv")
  write(expt2_table, "tables/TableS26_expt2_ion_statistics.csv")
  write(msms_table, "tables/msms_identifications_linked.csv")
  write(summary, "tables/category_counts.csv")
  write(matches, "tables/expt2_expt4_ion_matches.csv")
  write(agreement$summary, "tables/expt2_expt4_agreement.csv")
  write(interaction$stats, "tables/S15D_interaction_statistics.csv")
  write(stats4$maldi_zone[match(MALDI_FIG4$expt4_id, stats4$maldi_zone$id),
    c("id", "mz", "log2fc_pericentral_vs_periportal_female", "log2fc_pericentral_vs_periportal_male", "pval_interaction")],
    "tables/S15D_interaction_statistics_leiden.csv")

  save <- function(plot, name, width, height, data = list(), bg = "white") {
    manuscript_panel_graphics(plot, file.path(output, "panels", name), width, height, bg)
    for (key in names(data)) write(data[[key]], file.path("source_data", paste0(name, "_", key, ".csv")))
  }
  label <- function(n, experiment) sprintf("%s, %d ions", experiment, n)
  # FIGURE 5G IS DRAWN ON A TRANSPARENT PAGE (James, 28 December 2026: "5G: the box is cropped below
  # the plot... sending the plot to the back or using a transparent background should fix it"). The
  # outer L of connectors_4() has its bottom rule at 738.662 + 7 pt of pad = 745.66 pt, and this
  # panel's page runs 571.024 to 746.02 pt, so the rule falls INSIDE the page rectangle and an opaque
  # white page paints over it. Identical to Figure 1D hiding Figure 1's class brackets, fixed in
  # 27f13731 the same way. No geometry moves; only the page's fill goes.
  save(maldi_scatter(expt4, label(sum(!expt4$flagged), "Experiment 4: 3 mice per sex"), MALDI_FIG4$expt4_id, main_figure = TRUE), "Figure5G", 62, 62,
    list(points = expt4[!expt4$flagged, c("id", "mz", "zonation_log2fc_combined", "sex_log2fc_combined", "category")],
      counts = summary[1, ]), bg = "transparent")
  # maldi_whole_section_zones, S16A and S16B are pixel images of the tracked Experiment 2 pixel table
  # (data/maldi_msi/expt2/pixels.csv.gz). Their source data give the plotted
  # pixel counts per zone and the per-section display limits, with the pixel
  # columns each image reads, rather than a second copy of every pixel.
  pixel_input <- "data/maldi_msi/expt2/pixels.csv.gz"
  zone_counts <- do.call(rbind, lapply(seq_len(nrow(sections)), function(i) {
    part <- pixels[pixels$section == sections$section[i], , drop = FALSE]
    do.call(rbind, lapply(c("fish_zone", "maldi_zone"), function(column) {
      zone <- ifelse(part$tissue_pixel == 1, part[[column]], "Excluded")
      tab <- table(zone)
      data.frame(section = sections$section[i], sex = sections$sex[i],
        method = if (column == "fish_zone") "Cyp2f2 RNA FISH zones" else "MALDI Leiden zones",
        pixel_column = column, zone = names(tab), pixels = as.integer(tab), pixel_input = pixel_input)
    }))
  }))
  image_limits <- function(panel) {
    ions <- MALDI_FIG4[MALDI_FIG4$panel == panel, , drop = FALSE]
    do.call(rbind, lapply(seq_len(nrow(sections)), function(i) {
      part <- pixels[pixels$section == sections$section[i], , drop = FALSE]
      q <- stats::quantile(part$fish_cyp2f2, c(.01, .995))
      rbind(data.frame(section = sections$section[i], sex = sections$sex[i], channel = "Cyp2f2",
          pixel_column = "fish_cyp2f2", display_min = unname(q[1]), display_max = unname(q[2]),
          scaling = "1st-99.5th percentile of the section", pixels = nrow(part), pixel_input = pixel_input),
        data.frame(section = sections$section[i], sex = sections$sex[i], channel = ions$lipid,
          pixel_column = ions$expt2_pixel_column, display_min = 0,
          display_max = vapply(ions$expt2_pixel_column, function(cl) unname(stats::quantile(part[[cl]], .995)), numeric(1)),
          scaling = "0 to the section's 99.5th percentile", pixels = nrow(part), pixel_input = pixel_input))
    }))
  }
  save(maldi_image_panel(pixels, sections, "5H"), "FigureS16A", 80, 95, list(display = image_limits("5H")))
  save(maldi_image_panel(pixels, sections, "5I"), "FigureS16B", 80, 95, list(display = image_limits("5I")))
  save(maldi_zone_panel(pixels, sections), "maldi_whole_section_zones", 100, 62, list(zone_pixels = zone_counts))
  save(interaction$plot, "FigureS15D", 100, 58, list(points = interaction$points, stats = interaction$stats))
  save(maldi_scatter(expt2, label(nrow(expt2), "Experiment 2: one section per sex"), MALDI_FIG4$expt2_id), "maldi_whole_section_ions", 62, 62,
    list(points = expt2[c("id", "mz", "zonation_log2fc_combined", "sex_log2fc_combined", "category")], counts = summary[3, ]))
  save(maldi_agreement_panel(agreement), "FigureS15C", 170, 52, list(points = agreement$points, summary = agreement$summary))

  # S15A-B: Cyp2f2-free zoning of Experiment 4 (per-pixel table data/maldi_msi/expt4/pixels.csv.gz).
  pixels4 <- maldi_read_expt4_pixels(paths[["expt4/pixels.csv.gz"]])
  orientation <- expt4_taurocholate_orientation(pixels4, samples)
  invisible(expt4_leiden_zones(pixels4, orientation))
  zone_agreement <- expt4_zone_agreement(pixels4, samples)
  zoning <- expt4_zoning_comparison(expt4, stats4$maldi_zone)
  sex_p <- function(column) stats::t.test(zone_agreement[[column]] ~ zone_agreement$sex)$p.value
  message(sprintf("S15A: Leiden cluster 1 farther from bile ducts in %d of %d core x threshold combinations (AUC %.3f-%.3f); stored Leiden zones reproduced",
    sum(orientation$auc_cluster1_farther > .5), nrow(orientation), min(orientation$auc_cluster1_farther), max(orientation$auc_cluster1_farther)))
  message(paste(sprintf("maldi_zoning_agreement core %s (%s): agreement %.3f, kappa %.3f, periportal FISH %.2f, Leiden %.2f", zone_agreement$core, zone_agreement$sex,
    zone_agreement$agreement, zone_agreement$cohens_kappa, zone_agreement$periportal_fraction_fish, zone_agreement$periportal_fraction_leiden), collapse = "\n"))
  message(sprintf("maldi_zoning_agreement Welch p, female vs male: agreement %.3g, kappa %.3g, periportal fraction FISH %.3g, Leiden %.3g",
    sex_p("agreement"), sex_p("cohens_kappa"), sex_p("periportal_fraction_fish"), sex_p("periportal_fraction_leiden")))
  message(paste(sprintf("S15B %s: r = %.3f, same sign %.1f%%", zoning$summary$measure, zoning$summary$pearson_r,
    100 * zoning$summary$same_sign_fraction), collapse = "\n"))
  category_change <- as.data.frame.matrix(table(fish = zoning$categories$fish_category, leiden = zoning$categories$leiden_category))
  category_change <- data.frame(fish_category = rownames(category_change), category_change, check.names = FALSE)
  pixel_input4 <- "data/maldi_msi/expt4/pixels.csv.gz"
  map_counts <- do.call(rbind, lapply(maldi_core_order(samples), function(core) {
    part <- pixels4[pixels4$core == core, , drop = FALSE]
    do.call(rbind, lapply(c("fish_zone", "maldi_zone"), function(column) {
      tab <- table(ifelse(part$tissue_pixel == 1, part[[column]], "Excluded"))
      data.frame(core = core, sex = samples$sex[samples$core == core], pixel_column = column, zone = names(tab),
        pixels = as.integer(tab), taurocholate_display_max = unname(stats::quantile(part[[MALDI_TAUROCHOLATE_COLUMN]],
          MALDI_TAUROCHOLATE_DISPLAY_QUANTILE)),
        pixel_input = pixel_input4)
    }))
  }))
  write(orientation, "tables/S15A_taurocholate_orientation.csv")
  write(zone_agreement, "tables/maldi_zoning_agreement_by_zone.csv")
  write(zoning$summary, "tables/S15B_fish_vs_leiden_summary.csv")
  write(category_change, "tables/S15B_category_changes.csv")
  save(maldi_expt4_zone_maps(pixels4, samples), "FigureS15A", 170, 100, list(zone_pixels = map_counts))
  save(maldi_expt4_orientation_panel(orientation, zone_agreement, samples), "maldi_zoning_agreement", 170, 50,
    list(orientation = orientation, agreement = zone_agreement))
  save(maldi_expt4_zoning_comparison_panel(zoning), "FigureS15B", 170, 52,
    list(points = zoning$points, summary = zoning$summary, categories = zoning$categories))

  # Figure 5H-I: one Experiment 4 core per sex from data/maldi_msi/expt4/figure4ij_cores.npz (derive_expt4_fig4ij.py),
  # drawn in Python because each FISH tile is a 1600 x 1600 two-colour composite; writes panels/Figure5H.pdf,
  # panels/Figure5I.pdf and source_data/Figure4IJ_display.csv (display limits and the square cut from each core).
  status <- system2(python, c("-I", "scripts/core/maldi_msi/figure_4ij_expt4.py",
    shQuote(paths[["expt4/figure4ij_cores.npz"]]), shQuote(output)))
  if (!identical(status, 0L)) stop("scripts/core/maldi_msi/figure_4ij_expt4.py failed", call. = FALSE)

  # Figure S16C: the MS/MS report's images (data/maldi_msi/expt4/msms_report) with the fragment table's m/z as type.
  report <- list.files(file.path(MALDI_DATA, "expt4/msms_report"), pattern = "\\.png$", full.names = TRUE)
  stopifnot(length(report) == 13L)
  status <- system2(python, c("-I", "scripts/core/maldi_msi/figure_s16c_msms.py",
    shQuote(file.path(MALDI_DATA, "expt4")), shQuote(file.path(output, "panels", "FigureS16C.pdf"))))
  if (!identical(status, 0L)) stop("scripts/core/maldi_msi/figure_s16c_msms.py failed", call. = FALSE)
  paths <- c(paths, report)

  provenance <- data.frame(path = unname(paths), bytes = file.size(paths),
    sha256 = vapply(paths, function(p) digest::digest(file = p, algo = "sha256"), character(1)))
  write(provenance, "input_provenance.csv")
  writeLines(capture.output(utils::sessionInfo()), file.path(output, "session_info.txt"))
  message("Wrote ", normalizePath(output))
}

if (sys.nframe() == 0L) run_maldi_msi()
