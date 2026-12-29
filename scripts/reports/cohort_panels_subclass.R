# Figures S2B, S2C and S2F: the gonadal sex difference below the lipid class.
#
# Figure 1D and Figure 1J read the lipidome one class at a time. Beyene et al. (PLoS Biol 2020)
# read human plasma below the class, by ether linkage and by chain structure, and these two panels
# ask the same of mouse liver. Everything drawn here is computed by
# scripts/core/lipid_subclass_structure.R, whose header carries the methods and the limits; this
# file is the drawing, the geometry and the assertions that the drawing still fits the data.
#
#   S2B  Ether against diacyl. Left, the decomposition of four of Figure 1J's rows: each headgroup
#        measured in both forms becomes a diacyl row and an ether row, in Figure 1J's three columns
#        and colours. The MOUSE column draws every measured FCG feature of those headgroups
#        (244 diacyl, 97 ether), not the matched subset, because the mouse claim rests on the whole
#        lipidome. The two HUMAN columns draw the AusDiab species matched to mouse at lipid species
#        level (96 diacyl, 52 ether). The two n therefore differ and both are printed.
#        Every column prints its own share of points above zero, per row (27 December 2026): the
#        menopause column alone carried the share until then, and the human BETWEEN-SEX column runs
#        the OPPOSITE way (ether 39/52 higher in men against diacyl 35/96) - drawn, but unreadable
#        until the number was printed beside it. Each share is over the points that column draws,
#        so the mouse shares (diacyl 169/244, ether 37/97) are all-features numbers and are not the
#        matched-subset shares that TableS3b supports.
#        Right, the same contrast as one number per mouse in six cohorts: the ether-minus-diacyl
#        score, male minus female, with its 95% interval. The sign replicates in every cohort but
#        the CSB177 sham mice, which is drawn rather than left out.
#
#   S2C  Chain length and double bonds, class by class. For each class, the male-minus-female
#        per-mouse slope of log2 abundance on total chain length and on total double bonds, fitted
#        jointly, in four mouse cohorts, with the AusDiab slope beside it on its own axis because
#        the human estimates are adjusted effects on a different scale and an order of magnitude
#        smaller. Ceramides take two rows, N-acyl and sphingoid base: the sex effect is in the
#        N-acyl chain, and the summed model of the other classes would hide it.
#
#   S2F  The exceptions of Figures 1E and 1H - SM with 39-41 carbons and TG with 48-54 - as one number
#        per mouse in six cohorts. A slope (S2C) cannot show a bounded pocket of species.
#
# Figure S2B replaces the panel that workflow 19 built as `plasma_ether_lipids` and that no figure
# ever carried a letter for; plasma_ether_panel() moved here from cohort_panels_plasma.R on
# 27 December 2026 and gained the mouse feature set and the cohort column at the same time.

source("scripts/core/lipid_subclass_structure.R", local = TRUE)
source("scripts/core/beyene_plasma_lipidomics.R", local = TRUE)

# Figure 1D counts ether species inside PC, PE, LPC and LPE, and Figure 1J keeps that vocabulary.
# The lumping may stay only because this panel shows the split; the mapping is the same one.
SUBCLASS_ETHER_PAIRS <- c("PC O-" = "PC", "PE O-" = "PE", "LPC O-" = "LPC", "LPE O-" = "LPE")

# The classes of Figure S2C, in the order they are drawn, top to bottom. LPE, PE and the ceramides
# are the rows the sub-class screen turned up; SM, BMP, PG and TG are here so that nothing the
# four species-level regressions of the old S2B-S2E supported is lost.
SUBCLASS_SLOPE_CLASSES <- c("LPE", "PE", "Cer", "SM", "BMP", "PG", "TG")
SUBCLASS_SLOPE_ROWS <- c("LPE", "PE", "Cer, N-acyl", "Cer, sphingoid base", "SM", "BMP", "PG", "TG")
# The four cohorts of Figure S2C. CF453 WD and the CSB177 sham mice are in Figure S2B's cohort
# column, where the exception matters; S2C asks whether the chain signature replicates on standard
# husbandry, so it keeps the four standard-diet or control arms.
SUBCLASS_SLOPE_COHORTS <- c("FCG", "B6 38 wk", "CF453 SD", "Cyp2c38 controls")
# A grey ramp rather than four hues, so the sex colours stay the manuscript's own and are not spent
# on cohort identity. The key is written as coloured words above the panel, never as a legend box.
SUBCLASS_COHORT_GREY <- c(FCG = "black", `B6 38 wk` = "grey25", `CF453 SD` = "grey42",
  `Cyp2c38 controls` = "grey58", AusDiab = "black")

# Panel geometry, in millimetres, chosen against the page the assembler builds. Figure S2's text
# block is 612 - 2 x 6 mm = 577.98 pt wide. The two panels stood a row each at 139 mm until
# 28 December 2026; they now share one row, which leaves 197.9 mm of panel once the 17.01 pt
# column gap is taken off, so the two widths sum to 196 mm and Figure S2 fits one page of the
# manuscript Doc. S2B keeps the larger share: its three columns carry the wider strip headings.
# S2F has a row to itself, 36 mm tall: Figure S2D gave up 23 mm so the page stays under its budget.
SUBCLASS_WIDTH <- c(S2B = 108, S2C = 88, S2F = 150)
SUBCLASS_HEIGHT <- c(S2B = 58, S2C = 54, S2F = 36)

# Axis room, asserted against the data so a rerun that moves a point off its axis fails loudly
# rather than drawing over the frame.
SUBCLASS_SCORE_LIMIT <- 1.6      # ether minus diacyl, male minus female, and its interval
SUBCLASS_MOUSE_SLOPE_LIMIT <- 3.4
SUBCLASS_HUMAN_SLOPE_LIMIT <- .18

# The cohort key, written as coloured words in the axis title rather than as a legend box: the
# panel is faceted on a free x scale, so there is no one place inside it where five words can be
# set at a known position in every column.
subclass_word_key <- function(labels, colours) {
  paste(sprintf("<span style='color:%s'>%s</span>", unname(colours[labels]), labels), collapse = " \u00b7 ")
}

### Figure S2B ###############################################################################

# The mouse side of S2B: every measured FCG feature of the four headgroups, with its own
# Testes-minus-Ovaries effect, not the species matched to AusDiab.
subclass_mouse_features <- function(fcg) {
  effects <- fcg_lipid_effect_fit(fcg$raw, fcg$roster)
  annotation <- lss_annotate(effects$lipid)
  keep <- annotation$headgroup %in% LSS_ETHER_HEADGROUPS
  data.frame(lipid = effects$lipid[keep], headgroup = annotation$headgroup[keep],
    form = ifelse(annotation$ether[keep], "ether", "diacyl"), value = effects$fcg_log2FC[keep])
}

subclass_ether_decomposition <- function(mouse, human_species, palette) {
  # Rows: each headgroup's diacyl row with its ether row directly beneath, headgroups ordered by
  # the diacyl mean mouse effect so the column keeps Figure 1J's male-to-female reading. A discrete
  # y axis fills from the bottom, so the levels are built in reverse of the printed order.
  diacyl <- mouse[mouse$form == "diacyl", ]
  order_h <- names(sort(tapply(diacyl$value, diacyl$headgroup, mean)))
  row_of <- function(headgroup, form) ifelse(form == "ether", paste0(headgroup, " O-"), headgroup)
  levels_row <- as.vector(rbind(paste0(order_h, " O-"), order_h))
  mouse$row <- factor(row_of(mouse$headgroup, mouse$form), levels = levels_row)
  human_species$row <- factor(row_of(human_species$headgroup, human_species$form), levels = levels_row)
  stopifnot(!anyNA(mouse$row), !anyNA(human_species$row))

  # Each strip line is kept under the width of one facet column: the panel shares a row of the
  # assembled supplementary page with Figure S2C (28 December 2026), so it is drawn at 108 mm
  # rather than 139 and the longest heading needs one more break. The wording is unchanged.
  contrasts <- c(fcg_log2FC = "Mouse liver\nmale /\nfemale\n(all features)",
    human_sex_log2 = "Human\nplasma\nmale /\nfemale\n(matched\nspecies)",
    human_meno_log2 = "Human\nfemales\nafter /\nbefore\nmenopause")
  long <- rbind(
    data.frame(row = mouse$row, value = mouse$value, contrast = "fcg_log2FC"),
    data.frame(row = human_species$row, value = human_species$human_sex_log2, contrast = "human_sex_log2"),
    data.frame(row = human_species$row, value = human_species$human_meno_log2, contrast = "human_meno_log2"))
  long$contrast <- factor(long$contrast, levels = names(contrasts))
  long$direction <- ifelse(long$value > 0, "positive", "negative")
  long$direction[long$contrast == "human_meno_log2" & long$direction == "positive"] <- "post_menopause"

  # Mouse and human n now differ, so the row label carries both rather than one that would be true
  # of only one of the three columns. Set inside the label, where there is paper for it: printed in
  # the columns themselves they landed on the leftmost points.
  mouse_n <- as.integer(table(mouse$row)[levels_row])
  human_n <- as.integer(table(human_species$row)[levels_row])
  # Eight rows in 44 mm leave no paper for both counts in the label, so the label stays the
  # headgroup and the two n are reported in the legend; they are in the source tables as well.
  row_counts <- data.frame(row = levels_row, mouse_features = mouse_n, human_species = human_n)
  message("Figure S2B rows (mouse features | matched human species): ",
    paste(sprintf("%s %d|%d", levels_row, mouse_n, human_n), collapse = ", "), ".")
  # The share of points above zero is the panel's point in every column, so it is printed rather
  # than estimated off the jitter. Until 27 December 2026 only the menopause column carried it, and
  # the fact that the ether/diacyl split runs the OPPOSITE way between the sexes in human plasma was
  # drawn but unreadable. Each column's share is computed on the points that column actually draws,
  # so the mouse share is over all 244 diacyl and 97 ether MEASURED FCG features and the two human
  # shares are over the 96 and 52 matched AusDiab species. The three denominators differ, and a
  # number quoted in prose must therefore name the column it came from.
  share <- do.call(rbind, lapply(names(contrasts), function(key) {
    drawn <- long[long$contrast == key, ]
    data.frame(row = factor(levels_row, levels = levels_row),
      contrast = factor(key, levels = names(contrasts)),
      n = as.integer(table(drawn$row)[levels_row]),
      fraction = as.vector(tapply(drawn$value > 0, drawn$row, mean)[levels_row]))
  }))
  share$label <- sprintf("%.0f%%", 100 * share$fraction)
  stopifnot("A row of Figure S2B prints a share over no points" = !anyNA(share$fraction),
    "Figure S2B's shares are no longer computed over the three columns it draws" =
      nrow(share) == 3L * length(levels_row) &&
      identical(as.integer(tapply(share$n, share$contrast, sum)[names(contrasts)]),
        c(341L, 148L, 148L)))
  share$form <- ifelse(grepl(" O-$", as.character(share$row)), "ether", "diacyl")
  message("Figure S2B shares above zero, per row (mouse / human sex / menopause): ",
    paste(vapply(levels_row, function(r) sprintf("%s %s", r,
      paste(share$label[share$row == r], collapse = "/")), ""), collapse = ", "), ".")
  # Pooled over the four headgroups, per column and per form. These are the numbers the Results and
  # the legend quote, so they are pinned here: the mouse column is the all-features count, NOT the
  # 59/96 and 18/52 of the matched 148-species subset that TableS3b supports.
  pooled_share <- do.call(rbind, lapply(names(contrasts), function(key) do.call(rbind,
    lapply(c("diacyl", "ether"), function(f) {
      part <- share[share$contrast == key & share$form == f, ]
      data.frame(contrast = key, form = f, higher = as.integer(round(sum(part$fraction * part$n))),
        n = sum(part$n))
    }))))
  message("Figure S2B shares above zero, pooled over the four headgroups: ",
    paste(sprintf("%s %s %d/%d = %.0f%%", pooled_share$contrast, pooled_share$form,
      pooled_share$higher, pooled_share$n, 100 * pooled_share$higher / pooled_share$n),
      collapse = "; "), ".")
  stopifnot(
    "Figure S2B's printed shares have moved from the counts the manuscript quotes" =
      identical(pooled_share$higher, c(169L, 37L, 35L, 39L, 69L, 6L)) &&
      identical(pooled_share$n, c(244L, 97L, 96L, 52L, 96L, 52L)),
    # The point of printing all three columns: the human between-sex column runs the other way.
    "Figure S2B's ether/diacyl split no longer flips between the human sex and the two ovarian-function columns" =
      with(pooled_share, {
        rate <- higher / n
        rate[form == "ether" & contrast == "fcg_log2FC"] < rate[form == "diacyl" & contrast == "fcg_log2FC"] &&
          rate[form == "ether" & contrast == "human_meno_log2"] < rate[form == "diacyl" & contrast == "human_meno_log2"] &&
          rate[form == "ether" & contrast == "human_sex_log2"] > rate[form == "diacyl" & contrast == "human_sex_log2"]
      }))

  plot <- ggplot2::ggplot(long, ggplot2::aes(value, row)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32",
      linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1, stroke = 0, alpha = .85,
      position = ggplot2::position_jitter(height = .2, width = 0, seed = 1)) +
    ggplot2::geom_text(data = share, ggplot2::aes(x = Inf, y = row, label = label), inherit.aes = FALSE,
      hjust = 1.08, vjust = .5, size = 6.4 / ggplot2::.pt, colour = "grey15", family = manuscript_panel_font) +
    ggplot2::facet_grid(~contrast, scales = "free_x", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    # The right-hand expansion is the paper the printed share sits on. It was .30 while only the
    # menopause column carried a label; with all three labelled the human between-sex column's
    # rightmost species ran into its own "92%" and "100%", so the gutter is .46 of the range.
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 4), labels = msp_minus,
      expand = ggplot2::expansion(mult = c(.10, .46))) +
    ggplot2::labs(x = "Log2 ratio", y = NULL) + msp_theme(7) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.2),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 6.4, lineheight = .95),
      panel.spacing.x = grid::unit(1.4, "mm"),
      plot.margin = ggplot2::margin(1.9, .6, 1.9, 2, "mm"))
  list(plot = plot, counts = row_counts,
    shares = data.frame(contrast = as.character(share$contrast), row = as.character(share$row),
      form = share$form, n = share$n, higher_than_zero = as.integer(round(share$fraction * share$n)),
      printed = share$label))
}

# The cohort column: one number per mouse, male minus female, with Welch's interval. A cohort whose
# interval clears zero is in black; CSB177 sham, which does not, is grey, and is labelled so the
# exception is read as an exception and not as noise.
subclass_ether_cohorts <- function(scores) {
  data <- scores[rev(seq_len(nrow(scores))), ]
  data$cohort <- factor(data$cohort, levels = data$cohort)
  data$clears_zero <- data$upper < 0 | data$lower > 0
  stopifnot(
    "A cohort of Figure S2B is outside its axis" =
      max(abs(c(data$lower, data$upper))) < SUBCLASS_SCORE_LIMIT,
    "Figure S2B no longer has six cohorts" = nrow(data) == 6L,
    "The CSB177 sham mice are no longer the one cohort without the ether split" =
      sum(!data$clears_zero) == 1L && data$cohort[!data$clears_zero] == "CSB177 sham")
  limit <- c(-SUBCLASS_SCORE_LIMIT, SUBCLASS_SCORE_LIMIT)
  ggplot2::ggplot(data, ggplot2::aes(estimate, cohort)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32",
      linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper, colour = I(ifelse(clears_zero, "black", "grey58"))),
      height = 0, linewidth = msp_pt_to_linewidth(.5)) +
    ggplot2::geom_point(ggplot2::aes(colour = I(ifelse(clears_zero, "black", "grey58"))), size = 1.1, stroke = 0) +
    ggplot2::geom_text(ggplot2::aes(x = .42, label = sprintf("%d\u2642 %d\u2640", mice_male, mice_female)),
      hjust = 0, vjust = .5, size = 5.8 / ggplot2::.pt, colour = "grey40", family = manuscript_panel_font) +
    ggplot2::scale_x_continuous(breaks = seq(-1.5, 1.5, .5), labels = msp_sparse_labels(c(-1.5, 0, 1.5))) +
    ggplot2::coord_cartesian(xlim = limit, expand = FALSE, clip = "off") +
    ggplot2::labs(x = msp_axis_title("Ether \u2212 diacyl", "male \u2212 female (log2)", TRUE), y = NULL) +
    msp_theme(7) + msp_markdown_titles("x") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.2),
      plot.margin = ggplot2::margin(1.6, 2, 1.4, .6, "mm"))
}

subclass_panel_s2b <- function(fcg, matched, palette) {
  mouse <- subclass_mouse_features(fcg)
  human <- lss_human_ether_tests(matched, SUBCLASS_ETHER_PAIRS)
  scores <- lss_ether_by_cohort(subclass_cohort_cache$cohorts)
  pooled <- human$pooled
  counts <- table(mouse$form)
  message("Figure S2B: mouse ", counts[["diacyl"]], " diacyl and ", counts[["ether"]],
    " ether features; human ", sum(human$species$form == "diacyl"), " diacyl and ",
    sum(human$species$form == "ether"), " matched species, ",
    sum(human$species$form == "ether" & human$species$human_meno_log2 > 0), " of them higher after ",
    "menopause against ", sum(human$species$form == "diacyl" & human$species$human_meno_log2 > 0),
    " diacyl (pooled Fisher p = ", format(pooled$p.value, digits = 3), ", OR ",
    format(unname(pooled$estimate), digits = 3), ").")
  stopifnot(
    "Figure S2B no longer draws the four both-form headgroups" =
      setequal(unique(mouse$headgroup), LSS_ETHER_HEADGROUPS) &&
      setequal(unique(human$species$headgroup), LSS_ETHER_HEADGROUPS),
    "Figure S2B no longer draws all 244 diacyl and 97 ether measured FCG features" =
      counts[["diacyl"]] == 244L && counts[["ether"]] == 97L,
    "Figure S2B's matched human species are not the 96 diacyl and 52 ether of the AusDiab match" =
      sum(human$species$form == "diacyl") == 96L && sum(human$species$form == "ether") == 52L,
    "Figure S2B's pooled ether result is no longer significant in the direction drawn" =
      pooled$p.value < 1e-6 && unname(pooled$estimate) < 1,
    "A species of Figure S2B is outside its axes" =
      max(abs(c(mouse$value, human$species$human_sex_log2, human$species$human_meno_log2))) < 12)
  decomposition <- subclass_ether_decomposition(mouse, human$species, palette)
  plot <- patchwork::wrap_plots(decomposition$plot,
    subclass_ether_cohorts(scores), nrow = 1, widths = c(2.45, 1))
  msp_panel(plot, list(row_counts = decomposition$counts, shares = decomposition$shares,
    mouse_features = mouse, human_species = human$species,
    human_tests = human$tests, cohort_scores = scores,
    mouse_levels = do.call(rbind, lapply(names(subclass_cohort_cache$cohorts), function(k)
      cbind(cohort = k, lss_ether_levels(subclass_cohort_cache$cohorts[[k]]))))),
    SUBCLASS_WIDTH[["S2B"]], SUBCLASS_HEIGHT[["S2B"]])
}

### Figure S2C ###############################################################################

subclass_slope_table <- function(cohorts, human) {
  mouse <- lss_slopes_by_cohort(cohorts[SUBCLASS_SLOPE_COHORTS], SUBCLASS_SLOPE_CLASSES)
  human_rows <- lss_human_slopes(human, SUBCLASS_SLOPE_CLASSES)
  slopes <- rbind(mouse, human_rows)
  slopes <- slopes[slopes$row %in% SUBCLASS_SLOPE_ROWS, ]
  slopes$row <- factor(slopes$row, levels = rev(SUBCLASS_SLOPE_ROWS))
  slopes$cohort <- factor(slopes$cohort, levels = c(SUBCLASS_SLOPE_COHORTS, "AusDiab"))
  slopes$source <- ifelse(slopes$cohort == "AusDiab", "AusDiab", "Mouse liver cohorts")
  slopes$column <- factor(paste(slopes$term, slopes$source, sep = "|"),
    levels = c("per 2 carbons|Mouse liver cohorts", "per double bond|Mouse liver cohorts",
      "per 2 carbons|AusDiab", "per double bond|AusDiab"))
  stopifnot(!anyNA(slopes$row), !anyNA(slopes$cohort), !anyNA(slopes$column))
  slopes[order(slopes$column, slopes$row, slopes$cohort), ]
}

subclass_panel_s2c <- function(cohorts, human) {
  slopes <- subclass_slope_table(cohorts, human)
  mouse <- slopes[slopes$source != "AusDiab", ]
  ausdiab <- slopes[slopes$source == "AusDiab", ]
  acyl <- mouse[mouse$row == "Cer, N-acyl" & mouse$term == "per double bond", ]
  base <- mouse[mouse$row == "Cer, sphingoid base" & mouse$term == "per double bond", ]
  stopifnot(
    "Figure S2C no longer draws every class it was built for" =
      setequal(as.character(unique(mouse$row)), SUBCLASS_SLOPE_ROWS),
    "Figure S2C no longer draws all four mouse cohorts in every row" =
      all(table(droplevels(mouse$row), droplevels(mouse$cohort), mouse$term) == 1L),
    "The ceramide sex effect is no longer in the N-acyl chain in every mouse cohort" =
      nrow(acyl) == length(SUBCLASS_SLOPE_COHORTS) && all(acyl$estimate < 0) && all(acyl$p_welch < .01),
    "The ceramide sphingoid base no longer runs the other way" =
      nrow(base) == length(SUBCLASS_SLOPE_COHORTS) && all(base$estimate > 0),
    "A mouse slope of Figure S2C is outside its axis" =
      max(abs(c(mouse$lower, mouse$upper))) < SUBCLASS_MOUSE_SLOPE_LIMIT,
    "An AusDiab slope of Figure S2C is outside its axis" =
      nrow(ausdiab) > 0L && max(abs(c(ausdiab$lower, ausdiab$upper))) < SUBCLASS_HUMAN_SLOPE_LIMIT)
  message("Figure S2C: ", nrow(mouse), " mouse and ", nrow(ausdiab), " AusDiab slopes over ",
    nlevels(droplevels(slopes$row)), " rows; AusDiab has no row for ",
    paste(setdiff(SUBCLASS_SLOPE_ROWS, as.character(ausdiab$row)), collapse = ", "), ".")

  # Broken over more lines than the two the 139 mm panel used; see the note in Figure S2B.
  labels <- c(`per 2 carbons|Mouse liver cohorts` = "Chain\nlength\nmouse, per\n2 carbons",
    `per double bond|Mouse liver cohorts` = "Double\nbonds\nmouse,\nper bond",
    `per 2 carbons|AusDiab` = "Chain\nlength\nAusDiab,\nper 2\ncarbons",
    `per double bond|AusDiab` = "Double\nbonds\nAusDiab,\nper bond")
  # AusDiab is named by its own two strips and drawn as an open diamond, so it is left out of the
  # word key: FCG and it would otherwise be the same black word.
  key_names <- SUBCLASS_SLOPE_COHORTS
  # The cohorts are separated inside the row by a fixed offset rather than by a dodge, so the same
  # cohort sits at the same height in every row and the eye can read down a cohort.
  offsets <- stats::setNames(seq(.30, -.30, length.out = length(SUBCLASS_SLOPE_COHORTS)), SUBCLASS_SLOPE_COHORTS)
  slopes$offset <- ifelse(slopes$source == "AusDiab", 0, offsets[as.character(slopes$cohort)])
  slopes$y <- as.integer(slopes$row) + slopes$offset
  plot <- ggplot2::ggplot(slopes, ggplot2::aes(estimate, y, colour = cohort)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32",
      linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = 0,
      linewidth = msp_pt_to_linewidth(.4)) +
    ggplot2::geom_point(ggplot2::aes(shape = source), size = .95, stroke = .3, fill = "white") +
    ggplot2::facet_wrap(~column, nrow = 1, scales = "free_x",
      labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_colour_manual(values = SUBCLASS_COHORT_GREY, guide = "none") +
    ggplot2::scale_shape_manual(values = c(`Mouse liver cohorts` = 16L, AusDiab = 23L), guide = "none") +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(slopes$row)), labels = levels(slopes$row),
      limits = c(.4, length(levels(slopes$row)) + .6), expand = ggplot2::expansion(0)) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 3), labels = msp_minus,
      expand = ggplot2::expansion(mult = .14)) +
    ggplot2::labs(x = paste0(msp_axis_title("Male \u2212 female", "slope of log2 abundance", TRUE),
      "<br>", subclass_word_key(key_names, SUBCLASS_COHORT_GREY)), y = NULL) +
    msp_theme(7) + msp_markdown_titles("x") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.2),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 6.4, lineheight = .95),
      panel.spacing.x = grid::unit(1.6, "mm"),
      plot.margin = ggplot2::margin(1.9, 2, 1.9, 2, "mm"))
  msp_panel(plot, list(slopes = slopes), SUBCLASS_WIDTH[["S2C"]], SUBCLASS_HEIGHT[["S2C"]])
}

### Figure S2F ###############################################################################

# The Figure 1E and 1H exceptions in every cohort: the TG and SM pockets of LSS_POCKETS, defined in
# FCG and tested unchanged elsewhere. Every mouse is a point, set relative to the female mean of its
# cohort, so the black mark with its 95% interval is the male-minus-female difference and the points
# are the animals it is taken over. CF453 is drawn for TG although it does not carry the shift: it is
# the one F1 hybrid, and leaving it out would hide the exception.
SUBCLASS_POCKET_LIMIT <- c(-3.2, 2.6)

subclass_panel_s2f <- function(cohorts) {
  shift <- lss_pocket_shift(cohorts)
  tests <- shift$summary
  mice <- shift$mice
  titles <- vapply(LSS_POCKETS, `[[`, character(1L), "label")
  names(titles) <- vapply(LSS_POCKETS, `[[`, character(1L), "block")
  tests$block <- factor(tests$block, names(titles))
  mice$block <- factor(mice$block, names(titles))
  tests$cohort <- factor(tests$cohort, rev(names(cohorts)))
  mice$cohort <- factor(mice$cohort, rev(names(cohorts)))
  tests$clears_zero <- tests$upper < 0 | tests$lower > 0
  tests$counts <- sprintf("%d\u2642 %d\u2640", tests$mice_male, tests$mice_female)
  tg <- tests[tests$block == "TG", ]
  sm <- tests[tests$block == "SM", ]
  stopifnot(
    "Figure S2F no longer draws six cohorts in each block" = nrow(tg) == 6L && nrow(sm) == 6L,
    "The TG pocket no longer shifts toward females in the four C57BL/6 cohorts alone" =
      setequal(as.character(tg$cohort[tg$clears_zero & tg$estimate < 0]),
        c("FCG", "B6 38 wk", "Cyp2c38 controls", "CSB177 sham")) && sum(tg$clears_zero) == 4L,
    "The SM pocket is no longer male-biased in all six cohorts" = all(sm$lower > 0),
    "A mouse of Figure S2F is outside its axis" =
      all(mice$relative > SUBCLASS_POCKET_LIMIT[1L] & mice$relative < SUBCLASS_POCKET_LIMIT[2L]),
    "An interval of Figure S2F is outside its axis" =
      all(tests$lower > SUBCLASS_POCKET_LIMIT[1L] & tests$upper < SUBCLASS_POCKET_LIMIT[2L]))
  message("Figure S2F: ", paste(sprintf("%s %s %+.2f (permutation p %.4f)", tests$block, tests$cohort,
    tests$estimate, tests$p_permutation), collapse = "; "))
  colours <- get_color_palette("gonadal")
  key <- sprintf("<span style='color:%s'>\u2642</span> and <span style='color:%s'>\u2640</span> mice, relative to the \u2640 mean (log2)",
    colours[["Testes"]], colours[["Ovaries"]])
  plot <- ggplot2::ggplot(tests, ggplot2::aes(estimate, cohort)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32",
      linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::geom_point(data = mice, ggplot2::aes(relative, cohort, colour = sex), size = .9, stroke = 0,
      alpha = .6, position = ggplot2::position_jitter(height = .22, width = 0, seed = 1)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), orientation = "y", colour = "black",
      width = .3, linewidth = msp_pt_to_linewidth(.6)) +
    ggplot2::geom_point(colour = "black", size = 1.3, stroke = 0) +
    ggplot2::geom_text(ggplot2::aes(x = Inf, label = counts), hjust = -.12, vjust = .5,
      size = 6 / ggplot2::.pt, colour = "grey40", family = manuscript_panel_font) +
    ggplot2::facet_grid(~block, labeller = ggplot2::as_labeller(titles)) +
    ggplot2::scale_colour_manual(values = c(Male = colours[["Testes"]], Female = colours[["Ovaries"]]), guide = "none") +
    ggplot2::scale_x_continuous(breaks = -3:2, labels = msp_minus) +
    ggplot2::coord_cartesian(xlim = SUBCLASS_POCKET_LIMIT, expand = FALSE, clip = "off") +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = .55)) +
    ggplot2::labs(x = key, y = NULL) + msp_theme(7) + msp_markdown_titles("x") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.4),
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7, margin = ggplot2::margin(b = 4)),
      panel.spacing.x = grid::unit(12, "mm"), plot.margin = ggplot2::margin(1.2, 11, 1, 1, "mm"))
  msp_panel(plot, list(tests = tests, mice = mice), SUBCLASS_WIDTH[["S2F"]], SUBCLASS_HEIGHT[["S2F"]])
}

### Workflow 19 entry point ###################################################################

# The cohort matrices are read once and used by both panels; an environment rather than an argument
# so that the two panel functions keep the signature every other cohort file uses.
subclass_cohort_cache <- new.env(parent = emptyenv())

subclass_cohort_panels <- function(input, panels, overrides = character()) {
  books <- c("sex-effects" = "journal.pbio.3000870.s024.xlsx", "figure-data" = "journal.pbio.3000870.s037.xlsx")
  paths <- c(cohort_paths(input, books, overrides[intersect(names(overrides), names(books))]),
    fcg_lipidome_inputs(), lss_cohort_inputs())
  fcg_keys <- intersect(names(overrides), c("lipids", "fcg-reference"))
  paths[fcg_keys] <- unname(overrides[fcg_keys])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(!any(dir.exists(paths)))
  dois <- c("sex-effects" = "https://doi.org/10.1371/journal.pbio.3000870.s024",
    "figure-data" = "https://doi.org/10.1371/journal.pbio.3000870.s037")
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes", source_url = unname(dois[names(paths)]))
  panel_inputs <- data.frame(panel = rep(panels, each = length(paths)),
    input = rep(names(paths), times = length(panels)), path = rep(unname(paths), times = length(panels)))

  human <- beyene_read_effects(paths[["sex-effects"]], paths[["figure-data"]])
  fcg <- fcg_lipidome_reference(paths)
  matched <- beyene_match_lipidomes(fcg$fit, human)
  message("Matched ", nrow(matched), " species across ", length(unique(matched$class)), " classes.")
  subclass_cohort_cache$cohorts <- lss_cohorts(paths, fcg)

  colors <- get_color_palette("gonadal")
  # post_menopause: a darker shade of the female red, as in Figure 1J. Post-menopause is not male.
  palette <- c(positive = colors[["Testes"]], negative = colors[["Ovaries"]], post_menopause = "#8c1c1c")
  result <- list(panels = list(), provenance = provenance, panel_inputs = panel_inputs,
    section = "01_gonadal_sex_and_hepatic_lipid_homeostasis",
    title = "Lipid sub-class structure of the gonadal sex difference",
    description = sprintf(paste("Ether against diacyl, and chain length and double bonds class by class,",
      "in the FCG lipidome and four replication cohorts, beside the AusDiab plasma effects of",
      "[Beyene S5 Table](%s) and [Beyene S1 Data](%s)."), dois[["sex-effects"]], dois[["figure-data"]]))
  if ("S2B" %in% panels) result$panels[["S2B"]] <- subclass_panel_s2b(fcg, matched, palette)
  if ("S2C" %in% panels) result$panels[["S2C"]] <- subclass_panel_s2c(subclass_cohort_cache$cohorts, human)
  if ("S2F" %in% panels) result$panels[["S2F"]] <- subclass_panel_s2f(subclass_cohort_cache$cohorts)
  result
}
