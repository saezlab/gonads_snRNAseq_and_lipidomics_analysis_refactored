#!/usr/bin/env Rscript
# Figures S19A and S19B: the standard-diet sex difference in a second genetic background.
#
# Figure 6 and Figure S19 rest on CF453, a 38-week-old F1 hybrid cohort. A reviewer can answer
# that its standard-diet sex differences are an artefact of the F1 background rather than of sex.
# CSB343 is an independent 38-week-old pure C57BL/6J liver lipidome, six females and six males,
# standard diet only, measured in its own batch. These two panels put that control in the
# supplement.
#
# Nothing is recomputed here. Every number is read from the saved comparison,
#   results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/,
# written by scripts/reports/b6_vs_f1_standard_diet_sex_bias.R, whose header and whose README
# hold the method, the test and the limits in full. This script only draws it, and asserts that
# what it draws is still the saved result.
#
#   S19A  The 310 lipids sex-biased on CF453 standard diet (BH q <= 0.05), one point each:
#         the CF453 male-minus-female effect against the pure C57BL/6J effect. The two quadrants
#         in which the cohorts agree are shaded. 222 of 310 (71.6%) fall in them,
#         permutation p = 0.131 over all 924 relabellings of the twelve B6 mice.
#   S19B  The same question by lipid class: the 18 classes with at least five species in the
#         shared set, mean male-minus-female effect in each cohort. 13 of 18 agree in direction.
#
# Three things this script deliberately does NOT do, because the README forbids them:
#   - It does not draw the half-gap of gap_sex.csv. B6 standard diet (0.770) happens to sit beside
#     CF453 Western diet (0.751), but the cohorts are different batches on different backgrounds:
#     effect sizes are not comparable, direction is, and three bars side by side would read as
#     evidence about diet, which this comparison cannot give.
#   - It does not call the agreement significant. p = 0.131 is not significant, and the panel and
#     its legend say the direction is reproduced, not that an F1 artefact is excluded.
#   - It never quotes a binomial test. The lipids are strongly correlated, so its independence
#     assumption fails and it returns a p value far too small. The enumerated permutation is the
#     test, and it is the only p value drawn.
#
# Usage: Rscript scripts/reports/b6_vs_f1_standard_diet_panels.R --output=FRESH_DIR [--input=SAVED_DIR]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

BVP_INPUT <- "results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet"
# The sex colours of every other panel in the manuscript.
BVP_MALE <- unname(GONADAL_COLORS[["Testes"]])     # #4173d8
BVP_FEMALE <- unname(GONADAL_COLORS[["Ovaries"]])  # #e54141
# Panel sizes, in millimetres, chosen from the page the assembler will build rather than from
# taste. It packs a row left to right at 100% until the row is wider than the text block, which is
# 612 pt - 2 x 6 mm = 577.98 pt, with a 6 mm (17.01 pt) column gap; the page then grows downwards.
# Figure S19 ends with E (255 x 170 pt) alone on its third row, so:
#   F, 84 mm (238 pt), joins E there: 255 + 17.01 + 238 = 510 pt, inside the text block. It is
#     60 mm tall so that its page is E's 170 pt exactly, and the row is one band deep rather than
#     two panels of different heights with their letters level over a ragged foot.
#   G, 112 mm (317 pt), is wider than the 306 pt left beside F, so it takes a fourth row of its
#     own; 64 mm gives the eighteen class labels room without crowding.
# The page grows from 563.3 pt to 757.0 pt, still inside the 792 pt of one US Letter page.
BVP_WIDTH <- c(S19A = 84, S19B = 112)
BVP_HEIGHT <- c(S19A = 60, S19B = 64)
# Axis half-ranges. Asserted against the data below, so a future rerun fails loudly instead of
# drawing a point outside its axis.
BVP_LIPID_LIMIT <- 6
# The class means are far from symmetric, so these are given as ranges, with the headroom the
# class labels need beyond the outermost point.
BVP_CLASS_X <- c(-1.75, 1)
BVP_CLASS_Y <- c(-1.5, 2)

bvp_paths <- function(input) {
  c(effects = file.path(input, "tables", "effects.csv"),
    agreement = file.path(input, "tables", "agreement.csv"),
    classes = file.path(input, "tables", "classes.csv"))
}

# The two quadrants in which the cohorts point the same way, drawn under the data. No 1:1 line is
# drawn with them: the cohorts are different batches on different backgrounds, so an identity line
# would invite a reading of the effect sizes that this comparison cannot support. Only the sign is.
bvp_agreeing_quadrants <- function(x_range, y_range) {
  corners <- data.frame(xmin = c(0, x_range[1]), xmax = c(x_range[2], 0),
    ymin = c(0, y_range[1]), ymax = c(y_range[2], 0))
  ggplot2::geom_rect(data = corners, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = "grey95")
}

# In-panel lines, 7 pt, set from the top left corner downwards. step is the line pitch as a share
# of the drawn height, so 7 pt text in a 64 mm panel is never set tighter than its own body.
bvp_corner_text <- function(lines, colours, x_range, y_range, step = .062) {
  span <- function(r) r[2] - r[1]
  data <- data.frame(label = lines, colour = colours,
    x = x_range[1] + .012 * span(x_range),
    y = y_range[2] - (.025 + step * (seq_along(lines) - 1L)) * span(y_range))
  ggplot2::geom_text(data = data, ggplot2::aes(x, y, label = label, colour = I(colour)),
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 7 / ggplot2::.pt,
    family = manuscript_panel_font, show.legend = FALSE)
}

# No legend box, and the ink set level in its page, so each panel sits centred in its band with
# equal white space above and below. With equal 2 mm margins the ink of either panel leaves
# 3.99 pt above and 4.82 pt below; moving 0.45 mm of the margin from the foot to the head brings
# both to 4.41 pt, and the two panels then match each other as well. Measured on the ink with
# `gs -sDEVICE=bbox`, never by eye.
BVP_MARGIN <- c(top = 2.45, right = 2, bottom = 1.55, left = 2)

bvp_centred_ink <- function() {
  ggplot2::theme(legend.position = "none",
    plot.margin = ggplot2::margin(BVP_MARGIN[["top"]], BVP_MARGIN[["right"]],
      BVP_MARGIN[["bottom"]], BVP_MARGIN[["left"]], "mm"))
}

bvp_panel_f <- function(effects, agreement) {
  data <- effects[effects$f1_sd_q <= .05, c("lipid", "lipid_class", "f1_sd_effect", "b6_effect")]
  data$cf453_direction <- ifelse(data$f1_sd_effect > 0, "Higher in males", "Higher in females")
  data$same_direction <- sign(data$f1_sd_effect) == sign(data$b6_effect)
  overall <- agreement[agreement$set == "CF453 standard-diet sex-biased (q <= 0.05)", ]
  males <- agreement[agreement$set == "... of those, higher in males", ]
  females <- agreement[agreement$set == "... of those, higher in females", ]
  # The drawn panel is the saved result, or it is not drawn.
  stopifnot(
    "Figure S19A no longer has the saved 310 CF453 standard-diet sex-biased lipids" =
      nrow(data) == overall$lipids && nrow(data) == 310L,
    "Figure S19A's agreement count is not the saved one" =
      sum(data$same_direction) == overall$agree && overall$agree == 222L,
    "Figure S19A's male-biased split is not the saved one" =
      sum(data$cf453_direction == "Higher in males") == males$lipids &&
      sum(data$cf453_direction == "Higher in males" & data$same_direction) == males$agree,
    "Figure S19A's female-biased split is not the saved one" =
      sum(data$cf453_direction == "Higher in females") == females$lipids &&
      sum(data$cf453_direction == "Higher in females" & data$same_direction) == females$agree,
    "No lipid sits exactly on an axis, so every point is in a quadrant" =
      all(data$f1_sd_effect != 0) && all(data$b6_effect != 0),
    "A lipid of Figure S19A is outside its axes" =
      max(abs(c(data$f1_sd_effect, data$b6_effect))) < BVP_LIPID_LIMIT)
  breaks <- seq(-BVP_LIPID_LIMIT, BVP_LIPID_LIMIT, 2)
  limit <- c(-BVP_LIPID_LIMIT, BVP_LIPID_LIMIT)
  # The agreement lines are black; the two split lines are the colour key, written as coloured
  # words rather than a legend box.
  lines <- c(sprintf("%d of %d agree (%.1f%%)", overall$agree, overall$lipids, overall$pct_agree),
    sprintf("permutation p = %.3f", overall$perm_p),
    sprintf("higher in males %d of %d (%.1f%%)", males$agree, males$lipids, males$pct_agree),
    sprintf("higher in females %d of %d (%.1f%%)", females$agree, females$lipids, females$pct_agree))
  plot <- ggplot2::ggplot(data, ggplot2::aes(f1_sd_effect, b6_effect)) +
    bvp_agreeing_quadrants(limit, limit) +
    ggplot2::geom_point(ggplot2::aes(colour = cf453_direction), size = .5, stroke = 0, alpha = .75) +
    ggplot2::geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(.2), linetype = "dashed", colour = "grey35") +
    ggplot2::geom_vline(xintercept = 0, linewidth = msp_pt_to_linewidth(.2), linetype = "dashed", colour = "grey35") +
    bvp_corner_text(lines, c("black", "black", BVP_MALE, BVP_FEMALE), limit, limit) +
    ggplot2::scale_colour_manual(values = c("Higher in males" = BVP_MALE, "Higher in females" = BVP_FEMALE)) +
    ggplot2::scale_x_continuous(breaks = breaks, labels = msp_sparse_labels(c(-BVP_LIPID_LIMIT, 0, BVP_LIPID_LIMIT))) +
    ggplot2::scale_y_continuous(breaks = breaks, labels = msp_sparse_labels(c(-BVP_LIPID_LIMIT, 0, BVP_LIPID_LIMIT))) +
    ggplot2::coord_cartesian(xlim = limit, ylim = limit, expand = FALSE, clip = "off") +
    ggplot2::labs(x = msp_axis_title("CF453 standard diet", "(log2 ratio)", TRUE),
      y = msp_axis_title("Pure C57BL/6J", "(log2 ratio)", TRUE)) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) + msp_x_end_symbols("female", "male", below = 15.5) + msp_y_end_symbols("male", "female", left = 20) +
    bvp_centred_ink()
  list(plot = plot, data = list(lipids = data))
}

bvp_panel_g <- function(classes) {
  data <- classes[order(-classes$lipids), ]
  data$same_direction <- sign(data$b6) == sign(data$f1_sd)
  stopifnot(
    "Figure S19B no longer has the saved 18 lipid classes" = nrow(data) == 18L,
    "Every class of Figure S19B has at least five species in the shared set" = all(data$lipids >= 5L),
    "Figure S19B's direction agreement is not the saved one" =
      all(data$same_direction == data$b6_vs_f1_sd_same_direction) && sum(data$same_direction) == 13L,
    "A class of Figure S19B is outside its axes" =
      min(data$f1_sd) > BVP_CLASS_X[1] && max(data$f1_sd) < BVP_CLASS_X[2] &&
      min(data$b6) > BVP_CLASS_Y[1] && max(data$b6) < BVP_CLASS_Y[2])
  plot <- ggplot2::ggplot(data, ggplot2::aes(f1_sd, b6)) +
    bvp_agreeing_quadrants(BVP_CLASS_X, BVP_CLASS_Y) +
    ggplot2::geom_point(size = .9, stroke = 0, colour = "black") +
    ggplot2::geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(.2), linetype = "dashed", colour = "grey35") +
    ggplot2::geom_vline(xintercept = 0, linewidth = msp_pt_to_linewidth(.2), linetype = "dashed", colour = "grey35") +
    msp_labels(data, ggplot2::aes(f1_sd, b6, label = lipid_class), size = 7, colour = "black") +
    bvp_corner_text(sprintf("%d of %d lipid classes agree in direction", sum(data$same_direction), nrow(data)),
      "black", BVP_CLASS_X, BVP_CLASS_Y) +
    ggplot2::scale_x_continuous(breaks = seq(-1.5, 1, .5), labels = msp_sparse_labels(c(-1.5, 0, 1))) +
    ggplot2::scale_y_continuous(breaks = seq(-1.5, 2, .5), labels = msp_sparse_labels(c(-1.5, 0, 2))) +
    ggplot2::coord_cartesian(xlim = BVP_CLASS_X, ylim = BVP_CLASS_Y, expand = FALSE, clip = "off") +
    ggplot2::labs(x = msp_axis_title("CF453 standard diet", "mean per class (log2 ratio)", TRUE),
      y = msp_axis_title("Pure C57BL/6J", "mean per class (log2 ratio)", TRUE)) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) + msp_x_end_symbols("female", "male", below = 15.5) + msp_y_end_symbols("male", "female", left = 25) +
    bvp_centred_ink()
  list(plot = plot, data = list(classes = data))
}

bvp_run <- function(args = commandArgs(TRUE)) {
  keys <- sub("=.*$", "", sub("^--", "", args))
  if (any(!grepl("^--(output|input)=.+$", args)) || anyDuplicated(keys) || !"output" %in% keys)
    stop("Usage: --output=FRESH_DIR [--input=SAVED_DIR]", call. = FALSE)
  options <- as.list(stats::setNames(sub("^[^=]*=", "", args), keys))
  input <- if (is.null(options$input)) BVP_INPUT else path.expand(options$input)
  paths <- bvp_paths(input)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing saved comparison tables:\n  ", paste(missing, collapse = "\n  "), call. = FALSE)
  saved <- lapply(paths, utils::read.csv, check.names = FALSE)

  panels <- list(S19A = bvp_panel_f(saved$effects, saved$agreement), S19B = bvp_panel_g(saved$classes))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args[startsWith(args, "--output=")]))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  staging <- paste0(output, ".staging")
  unlink(staging, recursive = TRUE)
  dir.create(file.path(staging, "panels"), recursive = TRUE)
  dir.create(file.path(staging, "source_data"), recursive = TRUE)
  for (panel in names(panels)) {
    stem <- manuscript_panel_stem(panel)
    manuscript_panel_graphics(panels[[panel]]$plot, file.path(staging, "panels", stem),
      BVP_WIDTH[[panel]], BVP_HEIGHT[[panel]])
    for (role in names(panels[[panel]]$data))
      utils::write.csv(panels[[panel]]$data[[role]],
        file.path(staging, "source_data", paste0(stem, "_", role, ".csv")), row.names = FALSE)
    message("Rendered ", stem, " at ", BVP_WIDTH[[panel]], " x ", BVP_HEIGHT[[panel]], " mm")
  }
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(staging, "input_sha256.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "sessionInfo.txt"))
  if (!file.rename(staging, output)) stop("Could not publish to fresh destination ", output, call. = FALSE)
  invisible(panels)
}

if (sys.nframe() == 0L) bvp_run()
