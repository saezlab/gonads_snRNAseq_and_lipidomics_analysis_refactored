#!/usr/bin/env Rscript
# Figure S22G: Cers6 by gonadal sex inside each hepatocyte zone of the FCG cohort.
#
# Points: the scaled expression the Workflow 05 zonation model was fitted to (data/RNA/zonation/current/fcg/), one
#   pericentral and one periportal profile for each of 43 mice. The unit is one SD of the gene across the 86 profiles.
# Statistics: the saved Workflow 05 contrasts of Table S24 (TableS10_zonation_differential_results.csv, a file that
#   keeps its earlier number); nothing is refitted. That model has one mean for each zone x gonad cell, so the
#   difference between two group means of the points is the saved estimate, and this is checked on every run. centraltestes_vs_centralova and portaltestes_vs_portalova are the sex contrast inside a
#   zone, testes minus ovaries; testes_effect_zonation is the periportal minus the pericentral sex contrast.
# The same rows are saved for the other enzymes of the knockdown experiment (Table S15).
#
# Usage: Rscript scripts/reports/enzyme_zone_by_sex.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

EZS_ENZYMES <- c("Cers6", "Sgms1", "Scd1", "Elovl6", "Elovl1")
EZS_CONTRASTS <- c(sex_pericentral = "centraltestes_vs_centralova", sex_periportal = "portaltestes_vs_portalova",
  zone_ovaries = "portalova_vs_centralova", zone_testes = "portaltestes_vs_centraltestes",
  sex_by_zone = "testes_effect_zonation")

ezs_paths <- function() c(
  expression = "data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv",
  metadata = "data/RNA/zonation/current/fcg/meta_data_df_zonation.csv",
  contrasts = "results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_differential_results.csv")

ezs_analysis <- function(paths) {
  profiles <- utils::read.csv(paths[["metadata"]])
  scaled <- utils::read.csv(paths[["expression"]], row.names = 1, check.names = FALSE)
  stopifnot(identical(colnames(scaled), profiles$sample), all(EZS_ENZYMES %in% rownames(scaled)),
    setequal(profiles$zonation_type, c("Pericentral", "Periportal")), setequal(profiles$gonadal_type, c("Ovaries", "Testes")))
  mice <- unique(profiles[c("sample_name", "gonadal_type")])
  stopifnot("Figure S22G expects 21 ovary-bearing and 22 testis-bearing mice with two profiles each" =
    nrow(mice) == 43L && !anyDuplicated(mice$sample_name) && sum(mice$gonadal_type == "Ovaries") == 21L &&
    sum(mice$gonadal_type == "Testes") == 22L && all(table(profiles$sample_name, profiles$zonation_type) == 1L))
  value <- function(gene, zone) {
    p <- profiles[profiles$zonation_type == zone, ]
    unname(unlist(scaled[gene, p$sample[match(mice$sample_name, p$sample_name)]]))
  }
  expression <- do.call(rbind, lapply(EZS_ENZYMES, function(gene) data.frame(gene = gene, mouse = mice$sample_name,
    gonadal_sex = ifelse(mice$gonadal_type == "Testes", "male", "female"),
    pericentral = value(gene, "Pericentral"), periportal = value(gene, "Periportal"))))
  saved <- utils::read.csv(paths[["contrasts"]])
  saved <- saved[saved$gene %in% EZS_ENZYMES & saved$contrast %in% EZS_CONTRASTS, ]
  stopifnot(nrow(saved) == length(EZS_ENZYMES) * length(EZS_CONTRASTS))
  saved$effect <- names(EZS_CONTRASTS)[match(saved$contrast, EZS_CONTRASTS)]
  saved <- saved[order(match(saved$gene, EZS_ENZYMES), match(saved$effect, names(EZS_CONTRASTS))),
    c("gene", "effect", "contrast", "logFC", "t", "P.Value", "adj.P.Val")]
  names(saved)[names(saved) == "logFC"] <- "difference_sd"
  rownames(saved) <- NULL
  # The points have to give the saved estimates.
  from_points <- function(gene) {
    d <- expression[expression$gene == gene, ]
    male <- d$gonadal_sex == "male"
    c(sex_pericentral = mean(d$pericentral[male]) - mean(d$pericentral[!male]),
      sex_periportal = mean(d$periportal[male]) - mean(d$periportal[!male]),
      zone_ovaries = mean(d$periportal[!male]) - mean(d$pericentral[!male]),
      zone_testes = mean(d$periportal[male]) - mean(d$pericentral[male]),
      sex_by_zone = mean(d$periportal[male] - d$pericentral[male]) - mean(d$periportal[!male] - d$pericentral[!male]))
  }
  for (gene in EZS_ENZYMES) stopifnot("Group means of the scaled expression do not reproduce Table S24" =
    max(abs(from_points(gene)[saved$effect[saved$gene == gene]] - saved$difference_sd[saved$gene == gene])) < 1e-8)
  # What Figure S22G and the text say about Cers6.
  get <- function(effect) saved[saved$gene == "Cers6" & saved$effect == effect, ]
  stopifnot("Cers6 is no longer female-biased in both zones" =
      get("sex_pericentral")$difference_sd < 0 && get("sex_periportal")$difference_sd < 0 &&
      max(get("sex_pericentral")$adj.P.Val, get("sex_periportal")$adj.P.Val) <= .05,
    "The Cers6 sex difference now differs between the zones at FDR 5%" = get("sex_by_zone")$adj.P.Val > .05)
  list(enzyme_zone_by_sex_contrasts = saved, enzyme_zone_by_sex_expression = expression)
}

# One facet for each zone, gonadal female against gonadal male, one point per mouse, in the four colours of the
# zonation panels. The value above each pair is the BH-adjusted p of the saved sex contrast inside that zone.
ezs_panel <- function(result, gene = "Cers6") {
  d <- result$enzyme_zone_by_sex_expression
  d <- d[d$gene == gene, ]
  zones <- c(pericentral = "Pericentral", periportal = "Periportal")
  points <- do.call(rbind, lapply(names(zones), function(zone) data.frame(mouse = d$mouse, sex = d$gonadal_sex,
    facet = zones[[zone]], value = d[[zone]])))
  points$facet <- factor(points$facet, levels = unname(zones))
  points$sex <- factor(points$sex, levels = c("female", "male"))
  palette <- get_color_palette("zonation_gonad")
  points$fill <- unname(palette[paste0(ifelse(points$sex == "male", "T", "O"), ifelse(points$facet == "Pericentral", "PC", "PP"))])
  tests <- result$enzyme_zone_by_sex_contrasts
  tests <- tests[tests$gene == gene, ]
  tests <- tests[match(c("sex_pericentral", "sex_periportal"), tests$effect), ]
  tests$facet <- factor(unname(zones), levels = unname(zones))
  tests$label <- sprintf('"FDR %s"', formatC(tests$adj.P.Val, digits = 2, format = "g"))
  top <- max(points$value); bottom <- min(points$value); span <- top - bottom
  strips <- stats::setNames(sprintf("**%s**", zones), zones)
  ggplot2::ggplot(points, ggplot2::aes(sex, value)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = fill), width = .55, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .1, height = 0, seed = 1L), shape = 16, size = .9) +
    msp_box_bracket(tests$facet, tests$label, y = top + .1 * span, drop = .04 * span) +
    ggplot2::facet_wrap(ggplot2::vars(facet), nrow = 1, strip.position = "bottom", labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    ggplot2::coord_cartesian(ylim = c(bottom - .05 * span, top + .24 * span), clip = "off") +
    ggplot2::labs(x = NULL, y = sprintf("***%s*** expression<br>(scaled, SD)", gene)) +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.placement = "outside",
      strip.text = ggtext::element_markdown(size = 8, margin = ggplot2::margin(.5, 0, 0, 0, "mm")),
      panel.spacing.x = grid::unit(1.5, "mm"))
}

ezs_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- ezs_paths()
  stopifnot(all(file.exists(paths)))
  result <- ezs_analysis(paths)
  print(result$enzyme_zone_by_sex_contrasts, row.names = FALSE, digits = 3)
  if (validate) return(invisible(result))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  dir.create(file.path(output, "panels"))
  for (name in names(result)) utils::write.csv(result[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  manuscript_panel_graphics(ezs_panel(result), file.path(output, "panels/FigureS22G"), 50, 54)
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figure S22G and its tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) ezs_run()
