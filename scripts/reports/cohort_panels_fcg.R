# FCG hepatocyte nucleus assignments and composition (5A, S13B, S13A, S14A; Table S22).
fcg_zone_labels <- c("Pericentral", "Periportal")
fcg_gonad_labels <- c(Ovaries = "Gonadal female", Testes = "Gonadal male")

fcg_scored_nuclei <- function(path, reference) {
  d <- cohort_csv(path)
  barcode <- intersect(c("cell", "nucleus_id", "", "V1", "row.names"), names(d))
  if (length(barcode) != 1L) stop("The score CSV needs a unique nucleus ID column.")
  names(d)[match(barcode, names(d))] <- "cell"
  msp_require(d, c("sample_name", "group", "gonadal_type", "PC_UCell", "PP_UCell",
    "scorable", "zonation_score", "zonation_type_score", "n_pc_detected", "n_pp_detected",
    "nCount_RNA", "nFeature_RNA"), "cell")
  stopifnot(!anyNA(d$group))
  d <- d[d$group != "XYT-WT", , drop = FALSE]
  d$sample_name <- gsub("_", "-", d$sample_name, fixed = TRUE)
  map <- unique(d[c("sample_name", "gonadal_type")])
  ref <- unique(reference[c("sample_name", "gonadal_type")])
  ref$sample_name <- gsub("_", "-", ref$sample_name, fixed = TRUE)
  match_id <- match(map$sample_name, ref$sample_name)
  stopifnot(!anyNA(map), !anyDuplicated(map$sample_name), !anyDuplicated(ref$sample_name),
    setequal(map$sample_name, ref$sample_name), identical(map$gonadal_type, ref$gonadal_type[match_id]),
    all(d$zonation_type_score[!is.na(d$zonation_type_score)] %in% fcg_zone_labels),
    !anyNA(d[c("scorable", "n_pc_detected", "n_pp_detected", "nCount_RNA", "nFeature_RNA")]),
    is.logical(d$scorable), all(d$scorable == (d$n_pc_detected > 0 & d$n_pp_detected > 0)),
    identical(d$scorable, is.finite(d$zonation_score)),
    identical(d$scorable, !is.na(d$zonation_type_score)),
    all(is.finite(d$PC_UCell)), all(is.finite(d$PP_UCell)))
  expected <- as.numeric(scale(d$PC_UCell) - scale(d$PP_UCell))
  stopifnot(isTRUE(all.equal(d$zonation_score[d$scorable], expected[d$scorable], tolerance = 1e-9)),
    all((d$zonation_score[d$scorable] > 0) == (d$zonation_type_score[d$scorable] == "Pericentral")))
  message(nrow(d), " scored-table records and ", nrow(map), " FCG mice (",
    paste(utils::head(map$sample_name, 4L), collapse = ", "), ", …)")
  d
}

fcg_executed_markers <- function(detected) {
  msp_require(detected, c("zone", "detection", "kept"), "gene")
  stopifnot(is.logical(detected$kept), !anyNA(detected$kept),
    all(detected$zone %in% fcg_zone_labels), all(detected$detection >= 0 & detected$detection <= 1),
    all(detected$kept == (detected$detection >= .05 & detected$detection <= .95)))
  retained <- split(detected$gene[detected$kept], detected$zone[detected$kept])[fcg_zone_labels]
  top <- vapply(retained, function(genes) genes[which.max(detected$detection[match(genes, detected$gene)])],
    character(1L))
  stopifnot(all(lengths(retained) >= 3L))
  list(retained = retained, top = top, detection = stats::setNames(detected$detection, detected$gene))
}

fcg_zone_counts <- function(d, call) {
  dplyr::summarise(dplyr::group_by(dplyr::mutate(d, call = call), sample_name, gonadal_type),
    n_nuclei = dplyr::n(), n_pc = sum(call %in% "Pericentral"), n_pp = sum(call %in% "Periportal"),
    .groups = "drop")
}

# EFFECT SIZE AND INTERVAL, 28 December 2026. James, of Figure 5A-B: "it feels like alot of negative
# data and subtle phenotypes. is there a better way to show the good stuff?", answered 19: keep both
# panels and all their groups, but "replace the p-value brackets with effect size and interval", and
# print only the significant p. So the test returns the shift as well as the p: the Hodges-Lehmann
# estimate of the male-minus-female difference and its 95 % interval, which are the estimate and the
# interval that BELONG to the Wilcoxon p already printed - a Welch mean difference beside a rank p
# would be two different analyses on one bracket. They are in percentage points, because every
# quantity here is a share of nuclei. An interval that crosses zero in a 21-versus-22 mouse comparison
# says how big the difference could be; "p = 0.62" says only that it was not significant.
fcg_fraction_test <- function(x, gonad) {
  f <- x[gonad == "Ovaries"]
  m <- x[gonad == "Testes"]
  stopifnot(length(f) >= 2L, length(m) >= 2L, all(is.finite(x)))
  # The Hodges-Lehmann shift and its interval are found by root-finding, which has nothing to work on
  # when a handful of tied values are all there is - as in the four-mouse fixture of
  # tests/test_manuscript_cohort_panels.R. The three columns go NA there rather than stopping the panel;
  # on the real cohort of 21 and 22 mice they are always found, and the assertions below say so.
  test <- tryCatch(suppressWarnings(stats::wilcox.test(m, f, conf.int = TRUE)),
    error = function(e) list(estimate = NA_real_, conf.int = c(NA_real_, NA_real_)))
  data.frame(n_female = length(f), n_male = length(m), median_female = stats::median(f),
    median_male = stats::median(m), diff_female_minus_male = stats::median(f) - stats::median(m),
    shift_male_minus_female_pp = 100 * unname(test$estimate),
    shift_low_pp = 100 * test$conf.int[1L], shift_high_pp = 100 * test$conf.int[2L],
    p_wilcox = stats::wilcox.test(f, m)$p.value)
}

# The same text in every bracket of Figure 5A: the shift, its interval, and the p only where it is
# significant. Percentage points, one decimal, U+2212 for every minus sign.
fcg_effect_label <- function(row, alpha = .05) {
  pp <- function(v) sub("-", "\u2212", sprintf("%+.1f", v), fixed = TRUE)
  effect <- if (is.na(row$shift_male_minus_female_pp)) "" else
    sprintf("%s pp (%s to %s)", pp(row$shift_male_minus_female_pp), pp(row$shift_low_pp),
      pp(row$shift_high_pp))
  # A bracket is never left blank: where there is no interval to print, the p stands in its place.
  if (!nzchar(effect)) return(paste0("p = ", formatC(row$p_wilcox, digits = 2, format = "g")))
  if (row$p_wilcox >= alpha) return(effect)
  paste0(effect, "\np = ", formatC(row$p_wilcox, digits = 2, format = "g"))
}

# First-submission 4A layout: horizontal boxes in the order of the zone wedges on the left (female PP, female PC,
# male PC, male PP from the top), proportions on a top axis, and each zone's male-minus-female effect rotated
# beside a bracket on the right (inner bracket PC, outer bracket PP).
#
# THE BRACKETS CARRY AN EFFECT AND AN INTERVAL SINCE 28 DECEMBER 2026, not a bare p. James: "it feels like
# alot of negative data and subtle phenotypes. is there a better way to show the good stuff?" (answer 19,
# Option 3). Nothing is demoted and nothing moves to the supplement: both brackets stay, both groups stay,
# and each now prints the Hodges-Lehmann shift in percentage points with its 95 % interval. Only the
# significant p is printed, and the pericentral bracket also carries the same shift on the assigned-nuclei
# denominator, because the unassigned fraction absorbs most of the all-nuclei one (see below).
fcg_composition_panel <- function(d) {
  counts <- fcg_zone_counts(d, d$zonation_type_score)
  counts$n_unassigned <- with(counts, n_nuclei - n_pc - n_pp)
  points <- tidyr::pivot_longer(counts, c(n_pc, n_pp), names_to = "zone", values_to = "n_zone")
  points$proportion <- points$n_zone / points$n_nuclei
  points$zone <- factor(points$zone, levels = c("n_pc", "n_pp"), labels = fcg_zone_labels)
  points$gonad_zone <- paste(points$gonadal_type, points$zone, sep = "_")
  points$gonad <- unname(fcg_gonad_labels[points$gonadal_type])
  tests <- dplyr::group_modify(dplyr::group_by(points, zone),
    function(g, key) fcg_fraction_test(g$proportion, g$gonadal_type))
  rows <- c("Testes_Periportal", "Testes_Pericentral", "Ovaries_Pericentral", "Ovaries_Periportal")
  # The row labels ("\u2642 PP", "\u2642 PC", "\u2640 PC", "\u2640 PP") were dropped.
  # The rows keep their order and their gonad-by-zone fill; the lobule wedges at the end of
  # this function name them.
  colours <- get_color_palette("zonation_gonad", alternative = TRUE)[rows]
  points$row <- factor(points$gonad_zone, levels = rows)
  stopifnot(!anyNA(points$row), identical(as.character(tests$zone), fcg_zone_labels))
  # THE OTHER TWO FRACTIONS, measured 28 December 2026 and NOT drawn. PC, PP and unassigned share a
  # denominator and sum to one, so a strong pericentral shift with a flat periportal one means the
  # unassigned nuclei are absorbing it - and they are: unassigned is 6.6 pp HIGHER in males at
  # p = 7.95e-07, as strong as the pericentral result. The panel's four boxes are the four zone-by-sex
  # groups the lobule key beside them names, so a fifth and sixth box would have nothing to point at;
  # the two confound tests are therefore computed here, carried in the source data and asserted, and
  # the legend states them. The pericentral effect on the FISH-comparable denominator - PC as a share
  # of ASSIGNED nuclei - is the one that survives the confound and is printed in the panel.
  counts$assigned <- counts$n_pc + counts$n_pp
  confounds <- dplyr::bind_rows(lapply(list(
    unassigned_of_all = counts$n_unassigned / counts$n_nuclei,
    pericentral_of_assigned = counts$n_pc / counts$assigned,
    periportal_of_assigned = counts$n_pp / counts$assigned),
    fcg_fraction_test, gonad = counts$gonadal_type), .id = "fraction")
  # The two result assertions are about the FCG cohort, 21 females and 22 males, and are skipped only
  # for a fixture too small to have any power - the unit test's four mice. They are never skipped on
  # real data, where every group is far over the bar.
  cohort <- min(confounds$n_female, confounds$n_male) >= 10L
  stopifnot(
    "Figure 5A's three fractions no longer sum to one" =
      max(abs(counts$n_pc + counts$n_pp + counts$n_unassigned - counts$n_nuclei)) == 0L,
    "The unassigned fraction of Figure 5A no longer differs between the gonadal types" = !cohort ||
      confounds$p_wilcox[confounds$fraction == "unassigned_of_all"] < .001,
    "The pericentral shift of Figure 5A no longer survives the assigned-nuclei denominator" = !cohort ||
      (confounds$p_wilcox[confounds$fraction == "pericentral_of_assigned"] < .01 &&
      confounds$shift_male_minus_female_pp[confounds$fraction == "pericentral_of_assigned"] < 0))
  assigned_row <- confounds[confounds$fraction == "pericentral_of_assigned", ]
  edge <- max(points$proportion)
  # The gutter was opened from .078 to .105 of the axis and the panel's right limit from .105 to .145
  # on 28 December 2026, because an effect and an interval need three lines of 7 pt type where a bare
  # p needed one. Nothing else in the panel moved; the boxes simply read over a slightly wider axis.
  brackets <- data.frame(zone = fcg_zone_labels, y = c(2, 1), yend = c(3, 4), x = edge + c(.022, .121))
  brackets$p <- tests$p_wilcox[match(brackets$zone, tests$zone)]
  at <- match(brackets$zone, tests$zone)
  brackets$label <- vapply(seq_len(nrow(brackets)), function(i) fcg_effect_label(tests[at[i], ]), "")
  # The pericentral bracket also carries the assigned-nuclei figure, because the all-nuclei one is
  # partly the unassigned shift and the reader has to be able to see both.
  brackets$label[brackets$zone == "Pericentral"] <- paste0(
    brackets$label[brackets$zone == "Pericentral"], "\n",
    sub("-", "\u2212", sprintf("%+.1f", assigned_row$shift_male_minus_female_pp), fixed = TRUE),
    " pp of assigned, p = ", formatC(assigned_row$p_wilcox, digits = 2, format = "g"))
  tick <- .006
  # ONE geom_text ROW PER LINE, not a multi-line string. With angle = -90 ggplot stacks the lines of a
  # string away from the anchor, so a three-line label grew leftwards over the boxes. Each line is
  # therefore placed on its own, 0.027 of the axis further right than the one before, and the first
  # one clear of the bracket by its own descender: at 0.023 the lines touched each other and the
  # brackets of the numbers ran over the rule (29 December 2026).
  label_gap <- .027
  label_clear <- .013
  label_rows <- dplyr::bind_rows(lapply(seq_len(nrow(brackets)), function(i) {
    lines <- strsplit(brackets$label[i], "\n", fixed = TRUE)[[1L]]
    data.frame(zone = brackets$zone[i], x = brackets$x[i] + label_clear + (seq_along(lines) - 1L) * label_gap,
      y = (brackets$y[i] + brackets$yend[i]) / 2, label = lines)
  }))
  stopifnot("A Figure 5A effect label runs past the panel's right edge" =
    max(label_rows$x) < edge + .160 - label_gap / 2,
    "A Figure 5A effect label runs into the periportal bracket" =
      max(label_rows$x[label_rows$zone == "Pericentral"]) <
        brackets$x[brackets$zone == "Periportal"] - label_gap / 2)
  plot <- ggplot2::ggplot(points, ggplot2::aes(proportion, row)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = gonad_zone), outlier.shape = NA, linewidth = .27, width = .62,
      orientation = "y") +
    ggplot2::geom_point(size = .77, colour = "black",
      position = ggplot2::position_jitter(width = 0, height = .13, seed = 1)) +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = x, xend = x, y = y, yend = yend),
      inherit.aes = FALSE, linewidth = .27) +
    ggplot2::geom_segment(data = rbind(transform(brackets, yy = y), transform(brackets, yy = yend)),
      ggplot2::aes(x = x - tick, xend = x, y = yy, yend = yy), inherit.aes = FALSE, linewidth = .27) +
    ggplot2::geom_text(data = label_rows, ggplot2::aes(x = x, y = y, label = label),
      inherit.aes = FALSE, angle = -90, vjust = 0, hjust = .5,
      family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_y_discrete(labels = NULL) +
    ggplot2::scale_x_continuous(position = "top", breaks = seq(.3, .5, .05), labels = msp_sparse_labels(c(.3, .4, .5)),
      expand = ggplot2::expansion(mult = c(.04, .02))) +
    ggplot2::coord_cartesian(xlim = c(min(points$proportion), edge + .160), clip = "off") +
    # The axis title is set as a plot title centred on the whole plot: centred on the plot area, as an axis
    # title is, its first line would run past the right edge.
    ggplot2::labs(x = NULL, y = NULL, title = "Proportion of all hepatocyte\nnuclei per mouse") + msp_theme(8.8) +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 7.7),
      axis.ticks.y = ggplot2::element_blank(),
      axis.ticks.length = grid::unit(.88, "mm"),
      plot.margin = ggplot2::margin(2.2, 2.2, 2.2, 2.2, "mm"),
      plot.title = ggplot2::element_text(size = 7.7, hjust = .5, lineheight = .95, margin = ggplot2::margin(b = 1.65, unit = "mm")),
      plot.title.position = "plot",
      # Axes at 0.2 pt: ggplot line widths are in units of 72.27 / 25.4 * 0.75 pt.
      axis.line = ggplot2::element_line(linewidth = .2 / (ggplot2::.pt * .75)),
      axis.ticks.x = ggplot2::element_line(linewidth = .2 / (ggplot2::.pt * .75)))
  # The plot fills 123.9 x 193 pt, the size at which the 40 x 62.4 mm panel had been placed in Figure 4 (109.6%). To its
  # left, the female slice of the lobule above the male one, meeting at the central vein, with a tick from each zone to
  # its row; row holds the heights of the four rows of boxes on the page.
  row <- c(59.32, 94.71, 130.11, 165.5)
  zone_names <- data.frame(label = c("Periportal", "Pericentral", "Pericentral", "Periportal"),
    colour = unname(rev(colours)), y = c(59.8, 97.48, 134.87, 170.11))
  # The dashed central-vein arc was 7.61 x 11.2 pt in the artwork, which holds the "C" over "V" only at 5 pt,
  # under the 7 pt floor of MSP_TEXT_PT and unreadable at print size. Both arc and letters are scaled by 7/5, so
  # the marker is the same drawing 1.4 times over and the letters keep exactly the clearance they had inside it.
  # The two pericentral sex symbols stand 4 pt further from the vein than in the artwork, because the larger arc
  # ran into them; the slice, the rows, the brackets and the 188 x 193 pt page are untouched.
  vein <- 1.4 * c(7.61, 11.2)
  furniture <- list(
    msp_lobule_wedge(63.64, 110, 73.8, 20, msp_wedge_colours("Ovaries"), labels = NA_character_,
      vein = vein, vein_label = c("C", "V")),
    msp_lobule_wedge(63.64, 114.53, 73.8, 20, msp_wedge_colours("Testes"), towards = "down", boundary = c(.53, .349),
      labels = NA_character_, vein = vein, vein_label = c("C", "V")),
    msp_page_sex("female", 53.64, 54.66, "white", .72), msp_page_sex("female", 53.64, 89.35, "white", .72),
    msp_page_sex("male", 53.12, 137.13, "white", .72), msp_page_sex("male", 53.12, 169.37, "white", .72))
  furniture <- c(furniture, lapply(seq_along(row), function(i) grid::grobTree(
    msp_page_text(zone_names$label[i], 40.55, zone_names$y[i], colour = zone_names$colour[i], hjust = 1),
    msp_page_line(c(63.5, 70.3), rep(row[i], 2L), 1, zone_names$colour[i]))))
  msp_panel(msp_page(188, 193, furniture, plot, c(64, 0, 123.88, 192.95)),
    list(points = points, per_mouse = counts, wilcoxon = tests, confound_tests = confounds),
    msp_page_mm(188), msp_page_mm(193), "transparent")
}

fcg_score_panel <- function(d) {
  assigned <- d[d$scorable, ]
  assigned$bin_right <- ceiling(assigned$zonation_score / .2) * .2
  bins <- dplyr::count(assigned, gonadal_type, zonation_type_score, bin_right, name = "n_nuclei")
  bins$gonad <- fcg_gonad_labels[bins$gonadal_type]
  bins$gonad_zone <- paste(bins$gonadal_type, bins$zonation_type_score, sep = "_")
  counts <- dplyr::summarise(dplyr::group_by(d, gonadal_type),
    mice = dplyr::n_distinct(sample_name), n_pc = sum(zonation_type_score %in% "Pericentral"),
    n_pp = sum(zonation_type_score %in% "Periportal"), n_unassigned = sum(!scorable), .groups = "drop")
  stopifnot(sum(bins$n_nuclei) == sum(d$scorable))
  strip <- sprintf("%s (%s mice)", fcg_gonad_labels[counts$gonadal_type], counts$mice)
  plot <- ggplot2::ggplot(bins, ggplot2::aes(bin_right - .1, n_nuclei, fill = gonad_zone)) +
    ggplot2::geom_col(width = .2, position = "stack") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = .3) +
    ggplot2::facet_wrap(~gonad, ncol = 1,
      labeller = ggplot2::as_labeller(stats::setNames(strip, fcg_gonad_labels[counts$gonadal_type]))) +
    ggplot2::scale_fill_manual(values = get_color_palette("zonation_gonad", alternative = TRUE), guide = "none") +
    ggplot2::labs(x = "Zonation score (standardised PC − PP UCell)", y = "Hepatocyte nuclei",
      caption = sprintf("%s PC · %s PP · %s unassigned", scales::comma(sum(counts$n_pc)),
        scales::comma(sum(counts$n_pp)), scales::comma(sum(counts$n_unassigned)))) +
    msp_theme() + ggplot2::theme(plot.caption = ggplot2::element_text(size = 7))
  msp_panel(plot, list(bins = bins, counts = counts), 85, 82)
}

fcg_reduced_marker_scores <- function(d, markers, counts, batch_size = 4000L) {
  columns <- match(d$cell, colnames(counts))
  candidate_genes <- names(markers$detection)
  stopifnot(!anyNA(columns), all(candidate_genes %in% rownames(counts)))
  reduced <- Map(setdiff, markers$retained, as.list(markers$top))
  signatures <- stats::setNames(reduced, c("PC", "PP"))
  batches <- split(seq_along(columns), (seq_along(columns) - 1L) %/% batch_size)
  layer_features <- numeric(nrow(d))
  for (rows in batches) {
    layer_features[rows] <- Matrix::colSums(counts[, columns[rows], drop = FALSE] > 0)
  }
  layer_median <- stats::median(layer_features)
  max_rank <- max(1000L, round(layer_median))
  message("FCG UCell maxRank from the provided count layer: ", max_rank, ".")
  detection_totals <- numeric(length(candidate_genes))
  scores <- matrix(NA_real_, nrow(d), 2L, dimnames = list(NULL, c("PC_UCell", "PP_UCell")))
  scorable <- logical(nrow(d))
  for (rows in batches) {
    batch <- counts[, columns[rows], drop = FALSE]
    detected <- batch[candidate_genes, , drop = FALSE] > 0
    detection_totals <- detection_totals + as.numeric(Matrix::rowSums(detected))
    stopifnot(all(d$n_pc_detected[rows] == Matrix::colSums(detected[markers$retained$Pericentral, , drop = FALSE])),
      all(d$n_pp_detected[rows] == Matrix::colSums(detected[markers$retained$Periportal, , drop = FALSE])))
    score <- UCell::ScoreSignatures_UCell(batch, features = signatures, maxRank = max_rank,
      name = "_UCell", BPPARAM = BiocParallel::SerialParam())
    stopifnot(setequal(rownames(score), d$cell[rows]))
    scores[rows, ] <- as.matrix(score[d$cell[rows], colnames(scores), drop = FALSE])
    scorable[rows] <- Matrix::colSums(detected[reduced$Pericentral, , drop = FALSE]) > 0 &
      Matrix::colSums(detected[reduced$Periportal, , drop = FALSE]) > 0
  }
  stopifnot(isTRUE(all.equal(detection_totals / nrow(d), unname(markers$detection), tolerance = 1e-10)))
  # Rank each nucleus independently, then standardise over the complete cohort.
  result <- as.numeric(scale(scores[, "PC_UCell"]) - scale(scores[, "PP_UCell"]))
  result[!scorable] <- NA_real_
  list(score = result, audit = data.frame(n_nuclei = nrow(d), genes_in_count_layer = nrow(counts),
    median_detected_genes_count_layer = layer_median, median_nFeature_RNA_metadata = stats::median(d$nFeature_RNA),
    ucell_max_rank = max_rank))
}

fcg_variant_counts <- function(d, markers, counts) {
  reduced <- fcg_reduced_marker_scores(d, markers, counts)
  cut <- function(score, value = 0) ifelse(score > value, "Pericentral", "Periportal")
  band <- function(score, value) cut(ifelse(abs(score) > value, score, NA))
  deep_mouse <- as.logical(stats::ave(d$nCount_RNA, d$sample_name, FUN = function(x) x >= stats::quantile(x, .75)))
  sc <- d$zonation_score
  variants <- list("Reported\n(score > 0)" = cut(sc), "Cut at \u22120.5" = cut(sc, -.5), "Cut at +0.5" = cut(sc, .5),
    "|Score| ≤ 0.5\nunassigned" = band(sc, .5), "|Score| ≤ 1\nunassigned" = band(sc, 1),
    "Top markers\nremoved" = cut(reduced$score),
    "≥2 markers\nat each pole" = cut(ifelse(d$n_pc_detected >= 2 & d$n_pp_detected >= 2, sc, NA)),
    "Top UMI quartile\n(all mice)" = cut(ifelse(d$nCount_RNA >= stats::quantile(d$nCount_RNA, .75), sc, NA)),
    "Top UMI quartile\n(within mouse)" = cut(ifelse(deep_mouse, sc, NA)))
  stopifnot(identical(variants[[1]], d$zonation_type_score))
  out <- dplyr::bind_rows(lapply(variants, function(calls) fcg_zone_counts(d, calls)), .id = "variant")
  out$variant <- factor(out$variant, levels = names(variants))
  out$n_assigned <- out$n_pc + out$n_pp
  stopifnot(all(out$n_assigned > 0))
  out$prop_pc <- out$n_pc / out$n_assigned
  out$prop_pp <- out$n_pp / out$n_assigned
  list(per_mouse = out, audit = reduced$audit)
}

fcg_variants_panel <- function(per_mouse) {
  summary <- dplyr::group_modify(dplyr::group_by(per_mouse, variant), function(d, key) {
    data.frame(pct_assigned = 100 * sum(d$n_assigned) / sum(d$n_nuclei), fcg_fraction_test(d$prop_pc, d$gonadal_type))
  })
  author_note <- data.frame(summary, annotation = sprintf("%.1f%%\nΔ %.3f\np %.2g",
    summary$pct_assigned, summary$diff_female_minus_male, summary$p_wilcox))
  plot <- ggplot2::ggplot(per_mouse, ggplot2::aes(variant, prop_pc, fill = gonadal_type)) +
    ggplot2::geom_hline(yintercept = .5, colour = "grey60", linewidth = .3, linetype = "dashed") +
    ggplot2::geom_boxplot(outlier.shape = NA, linewidth = .3, width = .65) +
    ggplot2::geom_point(ggplot2::aes(group = gonadal_type), size = .7,
      position = ggplot2::position_jitterdodge(jitter.width = .15, dodge.width = .75, seed = 1)) +
    ggplot2::geom_text(data = author_note, ggplot2::aes(variant, Inf, label = annotation), inherit.aes = FALSE,
      vjust = 1.12, family = manuscript_panel_font, size = 6.2 / ggplot2::.pt, lineheight = .88) +
    ggplot2::scale_fill_manual(values = get_color_palette("gonadal"), labels = fcg_gonad_labels, name = NULL) +
    # Axis wrap only, so the exported variant names stay as they are. "Top UMI quartile" is 51.7 pt
    # wide in a 48.5 pt slot, so the last two x labels overlapped by 3.2 pt (24 December 2026);
    # breaking after "UMI" keeps the 6 pt tick size and the page size.
    ggplot2::scale_x_discrete(labels = function(x) sub("Top UMI quartile", "Top UMI\nquartile", x, fixed = TRUE)) +
    ggplot2::scale_y_continuous(sec.axis = ggplot2::sec_axis(~1 - ., name = "Periportal proportion"),
      expand = ggplot2::expansion(mult = c(.05, .32))) +
    ggplot2::labs(x = NULL, y = "Pericentral proportion of assigned nuclei",
      caption = "Labels give % assigned, female minus male median, and two-sided Wilcoxon p.") +
    msp_theme() + ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(size = 6))
  list(panel = msp_panel(plot, list(per_mouse = per_mouse, summary = summary), 178, 87), summary = summary)
}

fcg_marker_panel <- function(d, candidates, expression) {
  stopifnot(all(c("Gene name", "Zonation status") %in% names(candidates)))
  by_zone <- split(candidates[["Gene name"]], candidates[["Zonation status"]])[fcg_zone_labels]
  genes <- intersect(unique(unlist(by_zone)), rownames(expression))
  stopifnot(all(d$cell[d$scorable] %in% colnames(expression)))
  average <- detected <- matrix(0, length(genes), length(fcg_zone_labels), dimnames = list(genes, fcg_zone_labels))
  for (zone in fcg_zone_labels) {
    cells <- d$cell[d$zonation_type_score %in% zone]
    stopifnot(length(cells) > 0L)
    values <- expression[genes, cells, drop = FALSE]
    average[, zone] <- Matrix::rowMeans(expm1(values))
    detected[, zone] <- 100 * Matrix::rowMeans(values > 0)
  }
  specificity <- log2((average[, "Pericentral"] + 1e-6) / (average[, "Periportal"] + 1e-6))
  chosen <- lapply(fcg_zone_labels, function(zone) {
    rank <- specificity[intersect(by_zone[[zone]], genes)]
    stopifnot(length(rank) > 0L)
    names(utils::head(sort(rank, decreasing = zone == "Pericentral"), 10L))
  })
  id <- unlist(chosen, use.names = FALSE)
  stopifnot(!anyDuplicated(id))
  log_average <- log1p(average[id, , drop = FALSE])
  scaled <- t(scale(t(log_average)))
  scaled[is.na(scaled)] <- 0
  points <- data.frame(gene = rep(id, length(fcg_zone_labels)), assigned_zone = rep(fcg_zone_labels, each = length(id)),
    marker_zone = rep(rep(fcg_zone_labels, lengths(chosen)), length(fcg_zone_labels)),
    mean_linear_expression = c(average[id, , drop = FALSE]), percent_detected = c(detected[id, , drop = FALSE]),
    scaled_average = c(scaled))
  points$gene <- factor(points$gene, levels = rev(id))
  plot <- ggplot2::ggplot(points, ggplot2::aes(assigned_zone, gene,
    size = percent_detected, colour = scaled_average)) +
    ggplot2::geom_point() + ggplot2::facet_grid(rows = ggplot2::vars(marker_zone), scales = "free_y", space = "free_y") +
    ggplot2::scale_size_area(max_size = 3.2, limits = c(0, 100), name = "% detected") +
    ggplot2::scale_colour_gradient(low = "grey82", high = "grey15", name = "Scaled mean") +
    ggplot2::labs(x = "Assigned zone", y = NULL) + msp_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"))
  msp_panel(plot, points, 92, 103)
}

fcg_cohort_panels <- function(input, panels, overrides = character()) {
  needed <- c(scores = "zonation_score_per_nucleus.csv.gz", markers = "zonation_score_marker_detection.csv")
  if (any(panels %in% c("S13A", "S14A"))) needed <- c(needed, object = "pcppheps_score.rds")
  path <- cohort_paths(input, needed, overrides)
  reference <- file.path(dirname(analysis_path("current_fcg_zonation_transport", mustWork = TRUE)), "metadata_part001.csv")
  candidates <- "data/RNA/zonation/current/Zonation_Genes.csv"
  provenance <- analysis_provenance(c(path, reference, if ("S13A" %in% panels) candidates))
  nuclei <- fcg_scored_nuclei(path[["scores"]], cohort_csv(reference))
  marker_table <- cohort_csv(path[["markers"]])
  markers <- fcg_executed_markers(marker_table)
  coverage <- data.frame(method = "UCell score", nuclei = nrow(nuclei), assigned = sum(nuclei$scorable))
  if ("zonation_type_binary" %in% names(nuclei)) {
    coverage <- rbind(coverage, data.frame(method = "Two-marker rule", nuclei = nrow(nuclei),
      assigned = sum(nuclei$zonation_type_binary %in% fcg_zone_labels)))
  }
  coverage$percent_assigned <- 100 * coverage$assigned / coverage$nuclei
  out <- list(panels = list(), tables = list(fcg_executed_marker_detection = marker_table,
    fcg_zonation_assignment_coverage = coverage),
    title = "FCG nucleus zonation and composition", section = "04_pericentral_and_periportal_hepatocyte_bias",
    description = c("4A uses all hepatocyte nuclei per mouse. S14A uses the nuclei assigned under each rule.",
      "Workflow 05 analyses the adjacent frozen paired zonal pseudobulks."), provenance = provenance)
  if ("5A" %in% panels) out$panels[["5A"]] <- fcg_composition_panel(nuclei)
  if ("S13B" %in% panels) out$panels[["S13B"]] <- fcg_score_panel(nuclei)
  if ("object" %in% names(path)) {
    message("Loading the scored FCG hepatocyte object.")
    object <- readRDS(path[["object"]])
    md <- object[[]][nuclei$cell, , drop = FALSE]
    stopifnot(all(nuclei$cell %in% colnames(object)),
      identical(as.character(md$zonation_type_score), nuclei$zonation_type_score),
      all(md$nCount_RNA == nuclei$nCount_RNA), all(md$nFeature_RNA == nuclei$nFeature_RNA))
    if ("S13A" %in% panels) {
      genes <- cohort_csv(candidates)
      layers <- object[["RNA"]]
      expression <- SeuratObject::LayerData(layers, layer = "data",
        features = intersect(genes[["Gene name"]], rownames(layers)))
      out$panels[["S13A"]] <- fcg_marker_panel(nuclei, genes, expression)
      rm(layers, expression)
    }
    if ("S14A" %in% panels) {
      raw <- SeuratObject::LayerData(object[["RNA"]], layer = "counts")
      rm(object)
      invisible(gc())
      message("Re-scoring FCG nuclei without the top marker from each pole.")
      variants <- fcg_variant_counts(nuclei, markers, raw)
      panel <- fcg_variants_panel(variants$per_mouse)
      out$panels[["S14A"]] <- panel$panel
      out$tables[["TableS22_zonation_assignment_robustness_per_mouse"]] <- variants$per_mouse
      out$tables[["TableS22_zonation_assignment_robustness_summary"]] <- panel$summary
      out$tables[["TableS22_removed_markers"]] <- data.frame(zone = names(markers$top), gene = unname(markers$top))
      out$tables[["TableS22_count_layer_audit"]] <- variants$audit
    }
  }
  out
}
