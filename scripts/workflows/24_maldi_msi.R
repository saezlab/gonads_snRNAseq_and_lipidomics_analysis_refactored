#!/usr/bin/env Rscript
# Workflow 24: MALDI-MSI lipid zonation by sex.
#   Figure 4H  Experiment 4 (3 mice per sex) zonation x sex scatter and category counts
#   S22H-I      Experiment 2 whole-section images (registered Cyp2f2 FISH and the four Figure 4 lipids);
#               the zoomed Figure 4I-J crops are assembled outside this workflow
#   S22A        Experiment 2 FISH and Leiden zone assignments
#   S22E        Experiment 4 per-mouse zonation of the four Figure 4 lipids, sex x zone interaction
#   S22F        Experiment 2 zonation x sex scatter (one section per sex)
#   S22G        Agreement between the experiments on one-to-one matched ions
#   Table S26   Ion statistics for both experiments; MS/MS identification table
# Inputs are the small derived tables under data/maldi_msi (see its README for how they were made).
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/maldi_msi/maldi_msi_analysis.R")

run_maldi_msi <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/24_maldi_msi.R --output=FRESH_DIRECTORY | --validate-only"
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
  message(sprintf("Figure 4H (Expt4, %d ions): %s", summary$ions_tested[1], paste(summary[1, 3:6], collapse = "/")))
  message(sprintf("S22F (Expt2, %d ions): %s", nrow(expt2), paste(counts2, collapse = "/")))
  message(paste(sprintf("S22E %s: interaction p = %.3g", MALDI_FIG4$lipid, interaction$stats$pval_interaction), collapse = "\n"))
  message(paste(sprintf("S22G %s: n = %d, r = %.2f, same sign %.0f%%", agreement$summary$measure, agreement$summary$n_ions,
    agreement$summary$pearson_r, 100 * agreement$summary$same_sign_fraction), collapse = "\n"))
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
  write(interaction$stats, "tables/S22E_interaction_statistics.csv")
  write(stats4$maldi_zone[match(MALDI_FIG4$expt4_id, stats4$maldi_zone$id),
    c("id", "mz", "log2fc_pericentral_vs_periportal_female", "log2fc_pericentral_vs_periportal_male", "pval_interaction")],
    "tables/S22E_interaction_statistics_leiden.csv")

  save <- function(plot, name, width, height, data = list()) {
    manuscript_panel_graphics(plot, file.path(output, "panels", name), width, height)
    for (key in names(data)) write(data[[key]], file.path("source_data", paste0(name, "_", key, ".csv")))
  }
  label <- function(n, experiment) sprintf("%s, %d ions", experiment, n)
  save(maldi_scatter(expt4, label(sum(!expt4$flagged), "Experiment 4: 3 mice per sex"), MALDI_FIG4$expt4_id, main_figure = TRUE), "Figure4H", 62, 62,
    list(points = expt4[!expt4$flagged, c("id", "mz", "zonation_log2fc_combined", "sex_log2fc_combined", "category")],
      counts = summary[1, ]))
  # S22A, S22H and S22I are pixel images of the tracked Experiment 2 pixel table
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
  save(maldi_image_panel(pixels, sections, "4I"), "FigureS22H", 80, 95, list(display = image_limits("4I")))
  save(maldi_image_panel(pixels, sections, "4J"), "FigureS22I", 80, 95, list(display = image_limits("4J")))
  save(maldi_zone_panel(pixels, sections), "FigureS22A", 100, 62, list(zone_pixels = zone_counts))
  save(interaction$plot, "FigureS22E", 100, 58, list(points = interaction$points, stats = interaction$stats))
  save(maldi_scatter(expt2, label(nrow(expt2), "Experiment 2: one section per sex"), MALDI_FIG4$expt2_id), "FigureS22F", 62, 62,
    list(points = expt2[c("id", "mz", "zonation_log2fc_combined", "sex_log2fc_combined", "category")], counts = summary[3, ]))
  save(maldi_agreement_panel(agreement), "FigureS22G", 170, 52, list(points = agreement$points, summary = agreement$summary))

  provenance <- data.frame(path = unname(paths), bytes = file.size(paths),
    sha256 = vapply(paths, function(p) digest::digest(file = p, algo = "sha256"), character(1)))
  write(provenance, "input_provenance.csv")
  writeLines(capture.output(utils::sessionInfo()), file.path(output, "session_info.txt"))
  message("Wrote ", normalizePath(output))
}

if (sys.nframe() == 0L) run_maldi_msi()
