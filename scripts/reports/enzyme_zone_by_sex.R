#!/usr/bin/env Rscript
# Figure 6H: Cers6 by gonadal sex inside each hepatocyte zone of the FCG cohort.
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
  stopifnot("Figure 6H expects 21 ovary-bearing and 22 testis-bearing mice with two profiles each" =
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
  # What Figure 6H and the text say about Cers6.
  get <- function(effect) saved[saved$gene == "Cers6" & saved$effect == effect, ]
  stopifnot("Cers6 is no longer female-biased in both zones" =
      get("sex_pericentral")$difference_sd < 0 && get("sex_periportal")$difference_sd < 0 &&
      max(get("sex_pericentral")$adj.P.Val, get("sex_periportal")$adj.P.Val) <= .05,
    "The Cers6 sex difference now differs between the zones at FDR 5%" = get("sex_by_zone")$adj.P.Val > .05)
  list(enzyme_zone_by_sex_contrasts = saved, enzyme_zone_by_sex_expression = expression)
}

# The box format of Figure 7I: a block of two columns for each gonadal sex, one point per mouse, the zone under
# each column and the sex under each block in its own colour, and an x axis that breaks between the blocks. Each
# box keeps its own sex-and-zone colour, the four colours Figure 6G draws, so the row speaks one language: red is
# female and blue is male, dark is pericentral and light is periportal. The fills make this panel the row's key,
# which is why 6G and 6I write none.
# The value over each bracket is the BH-adjusted p of the saved sex contrast inside one zone, so it is labelled
# FDR where Figure 7I prints a p. Those comparisons run across the blocks (PC with PC, PP with PP), so the
# brackets cross the break and are drawn at two heights. That is why the blocks are laid out on one pair of axes
# and not as facets, which a bracket cannot cross.
EZS_SOURCE_6G <- "scripts/reports/enzyme_panel_zonation.R"
# The page, in points. Narrowed from 141 to 129 pt on 27 December 2026, when a cartoon of the sorting
# approach was added to this row as its own panel, and WIDENED to 170 pt on 28 December 2026, when that
# cartoon left Figure 6 for Figure 5F and the row came down from four panels to three. The row's three
# pages, its gutter and its margins are recorded in the Fig6H row of
# results/figure_panels/main_figure_layout.csv. It is REDRAWN at 170 pt, never scaled: the type, the
# ticks and the points keep their own sizes and the four columns are simply laid across more paper.
EZS_PAGE_PT <- c(width = 157, height = 199)
# From the axis down to the middle of the sex symbols, in points, and their size, as in Figure 5J.
EZS_SYMBOL_DROP_PT <- 16
EZS_SYMBOL_SIZE <- .72
# The x axis is drawn as two geom segments, one per sex. Theme axes are printed at 0.2 pt whatever their linewidth, a
# geom at its own, so this is 0.2 pt in ggplot's units and the two axes are one weight.
EZS_AXIS_LINEWIDTH <- .2 / (ggplot2::.pt * 72 / 96)
EZS_COLUMNS <- data.frame(
  key = c("F PC", "F PP", "M PC", "M PP"), sex = c("female", "female", "male", "male"),
  zone = c("pericentral", "periportal", "pericentral", "periportal"),
  class = c("OPC", "OPP", "TPC", "TPP"),
  # Column centres one unit apart and .6 from the ends of their block, as in a facet of Figure 7I; the blocks are
  # .2 apart, which at this page width is the 1.5 mm between the facets there.
  x = c(1, 2, 3.4, 4.4), stringsAsFactors = FALSE)
EZS_BLOCKS <- data.frame(sex = c("female", "male"), from = c(.4, 2.8), to = c(2.6, 5))

ezs_panel <- function(result, gene = "Cers6") {
  d <- result$enzyme_zone_by_sex_expression
  d <- d[d$gene == gene, ]
  columns <- EZS_COLUMNS
  columns$colour <- unname(get_color_palette("zonation_gonad")[columns$class])
  # This panel keys 6G's four classes, so a colour that no longer appears there fails here.
  src <- paste(readLines(EZS_SOURCE_6G, warn = FALSE), collapse = "\n")
  stopifnot("A column colour of Figure 6H is not one Figure 6G draws" =
    all(vapply(columns$colour, grepl, logical(1L), x = src, fixed = TRUE)),
    # The column name is the label as drawn, so it is asserted to name its own sex first and its own
    # zone second, the order Figure 7's zonation cartoon writes them in.
    "A column name of Figure 6H does not put its sex before its zone" =
      identical(columns$key, paste(toupper(substr(columns$sex, 1L, 1L)),
        c(pericentral = "PC", periportal = "PP")[columns$zone])))
  points <- do.call(rbind, lapply(seq_len(nrow(columns)), function(i) {
    rows <- d[d$gonadal_sex == columns$sex[i], ]
    data.frame(key = columns$key[i], mouse = rows$mouse, value = rows[[columns$zone[i]]])
  }))
  points$key <- factor(points$key, levels = columns$key)
  points$x <- columns$x[as.integer(points$key)]
  stopifnot("A column of Figure 6H does not hold every mouse of its gonadal sex" =
    all(table(points$key)[columns$key] == table(d$gonadal_sex)[columns$sex]))
  tests <- result$enzyme_zone_by_sex_contrasts
  tests <- tests[tests$gene == gene, ]
  tests <- tests[match(c("sex_pericentral", "sex_periportal"), tests$effect), ]
  # The pericentral contrast joins the two pericentral columns, the periportal the two periportal
  # ones; the positions are read from the column table so a change of order moves the brackets too.
  tests$from <- columns$x[match(paste("F", c("PC", "PP")), columns$key)]
  tests$to <- columns$x[match(paste("M", c("PC", "PP")), columns$key)]
  tests$label <- sprintf("FDR = %s", formatC(tests$adj.P.Val, digits = 2, format = "g"))
  top <- max(points$value); bottom <- min(points$value); span <- top - bottom
  tests$y <- top + c(.10, .28) * span
  drop <- .04 * span
  path <- do.call(rbind, lapply(seq_len(nrow(tests)), function(i) data.frame(bracket = i,
    x = c(tests$from[i], tests$from[i], tests$to[i], tests$to[i]),
    y = tests$y[i] + c(-drop, 0, 0, -drop))))
  fills <- stats::setNames(columns$colour, columns$key)
  limits <- c(bottom - .05 * span, top + .40 * span)
  sexes <- unname(get_color_palette("gonadal")[c("Ovaries", "Testes")])
  # The sex of each block, as the paper's drawn symbol. The offsets centre the whole symbol, not its ring.
  names_below <- lapply(seq_len(nrow(EZS_BLOCKS)), function(i) {
    female <- EZS_BLOCKS$sex[i] == "female"
    middle <- (mean(c(EZS_BLOCKS$from[i], EZS_BLOCKS$to[i])) - EZS_BLOCKS$from[1L]) / (EZS_BLOCKS$to[2L] - EZS_BLOCKS$from[1L])
    msp_sex_symbol(EZS_BLOCKS$sex[i],
      grid::unit(middle, "npc") - grid::unit(if (female) 0 else .5 * EZS_SYMBOL_SIZE, "mm"),
      grid::unit(-EZS_SYMBOL_DROP_PT, "bigpts") + grid::unit((if (female) .95 else -.5) * EZS_SYMBOL_SIZE, "mm"),
      sexes[i], size = EZS_SYMBOL_SIZE)
  })
  ggplot2::ggplot(points, ggplot2::aes(x, value)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = key, group = key), width = .55, outlier.shape = NA,
      linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .08, height = 0, seed = 1L), shape = 16, size = 1) +
    ggplot2::geom_path(data = path, ggplot2::aes(x, y, group = bracket), inherit.aes = FALSE, linewidth = .2) +
    ggplot2::geom_text(data = data.frame(x = (tests$from + tests$to) / 2, y = tests$y, label = tests$label),
      ggplot2::aes(x, y, label = label), inherit.aes = FALSE, family = manuscript_panel_font,
      size = 7, size.unit = "pt", vjust = -.35) +
    ggplot2::geom_segment(data = EZS_BLOCKS, ggplot2::aes(x = from, xend = to), y = limits[1], yend = limits[1],
      inherit.aes = FALSE, linewidth = EZS_AXIS_LINEWIDTH, lineend = "butt") +
    names_below +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_x_continuous(breaks = columns$x, labels = c(pericentral = "PC", periportal = "PP")[columns$zone],
      limits = c(EZS_BLOCKS$from[1], EZS_BLOCKS$to[2]), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(labels = scales::label_number(style_negative = "minus"), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = limits, clip = "off") +
    ggplot2::labs(x = NULL, y = sprintf("***%s*** expression<br>(scaled, SD)", gene)) +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(axis.line.x = ggplot2::element_blank(),
      # Room under the zone labels for the two sex symbols.
      plot.margin = ggplot2::margin(t = 2, r = 2, b = 5.5, l = 2, unit = "mm"))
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
  manuscript_panel_graphics(ezs_panel(result), file.path(output, "panels/Figure6H"),
    msp_page_mm(EZS_PAGE_PT[["width"]]), msp_page_mm(EZS_PAGE_PT[["height"]]))
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figure 6H and its tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) ezs_run()
