# Figure S16G: is the hepatic lipid sex bias a zonation phenomenon? Three assays, matched lipid by lipid.
#
# THE QUESTION. Figure 1 measures a large sex bias in the bulk liver lipidome. Figures 5H and 5I-J
# measure zonation, and a sex x zone interaction, in situ. Nothing in the paper had asked whether
# these are the same thing. If the bulk sex bias were a zonation phenomenon - males and females
# differing because their pericentral and periportal compartments differ - then the species that
# carry the bulk sex bias would be the species that are zonated. This panel shows that they are not,
# and shows it beside the agreements that say the measurement works.
#
# THE THREE ASSAYS, and why the middle one is the bridge.
#   bulk FCG liver   43 mice, gonadal contrast testes - ovaries, LC-MS, retention-time resolved.
#                    TableS3c's fcg_logFC / fcg_t columns, which are the Figure S1G join of
#                    ttop_full_list.RData ("Testes vs Ovaries") onto the sorted-cohort names.
#   sorted hepatocytes   cohort TFN29, wild-type C57BL/6J (Janvier), 5 female + 5 male, magnetically
#                    sorted pericentral and periportal fractions. Sex bias from Table S3c; zonation
#                    and the sex x zone interaction from the Figure S16F source table.
#   MALDI-MSI        Experiment 4, wild-type, 3 + 3 mice, FISH zones (Table S26).
# The sorted cohort shares NAMES with the bulk (both LC-MS, both named through the Workflow 50
# crosswalk) and MASSES with MALDI (the Figure S16F m/z match). So a MALDI ion reaches the bulk
# lipidome through an identified species rather than through a mass coincidence. That is the whole
# point of the panel: without the sorted cohort there is no lipid-by-lipid link at all.
#
# WHAT IS A MATCH, AND WHAT IT IS NOT. The sorted-to-MALDI link is Figure S16F's, unchanged: MALDI
# Experiment 4 is not mass-recalibrated, its bins are a fixed +-10 mDa (about 26 ppm at m/z 800) and
# it has no retention time, so a match is a CANDIDATE and not an identification. This panel accepts
# exactly the standard Figure S16F already accepts and adds nothing to it. Two cardiolipins match two
# adjacent bins each, so the 97 comparisons are 97 ion matches over 95 species; both are asserted.
#
# COHORTS DIFFER, AND THE PANEL SAYS SO. The bulk contrast is GONADAL (Four Core Genotypes, so
# chromosomal sex is controlled). The sorted and MALDI cohorts are wild-type, where gonadal and
# chromosomal sex are confounded. Every bulk-to-anything correlation therefore compares a gonadal
# effect with a total sex effect. Figure S1G already makes that comparison and the manuscript already
# relies on it; this panel inherits the limitation rather than introducing one.
#
# THE CONTROL LEG IS NOT A NEW RESULT. "Sex bias, bulk <-> sorted" is Figure S1G restricted to the
# species that reach MALDI. S1G reports rho = +0.734 on 368 species (Spearman on the limma t
# statistics); these 97 give +0.694 on t and +0.680 on log2 fold change. It is printed here to show
# that the subset is representative, and must never be quoted as an independent finding.
#
# WHAT IS NOT BUILT ON. The bulk-sex-bias-against-MALDI-sex-x-zone correlation is unstable across
# nested subsets: -0.168 (p = 0.10) on all 97 matches and -0.317 (p = 0.003) on the 85 primary
# [M-H]- matches alone. It is drawn, because leaving it out would be selection, but no sentence
# anywhere should rest on it.
#
# THE DESIGN. A bare null reads as a failed measurement, so the nulls are never shown alone. The
# panel is one dot-and-interval chart in two blocks: six correlations in which two assays measure the
# SAME quantity, then the four in which the bulk sex bias is set against zonation. A correlation
# matrix would show the ten numbers but not their uncertainty, and the argument rests on telling
# "small" apart from "uncertain" - so the interval is the point, and the eye reads the verdict off
# which intervals cross zero rather than off a label that asserts it. Filled circles are the
# intervals that exclude zero, open circles those that do not. The two sex-specific zonation rows
# take Figure 5's female and male colours; everything else is black.
#
# The interval is Spearman's rho transformed by Fisher's z with the Bonett-Wright standard error
# 1.06 / sqrt(n - 3), which is the standard interval for a rank correlation of this size.

# msp_artboard_panel(), msp_text_pt() and msp_line_pt() place every element in absolute artboard
# points. They live with the other artboard panels; Workflow 19 does not source that file, so it is
# taken in here if it is not already loaded.
if (!exists("msp_artboard_panel", mode = "function")) source("scripts/reports/saved_panels_networks.R")

THREE_ASSAY_TABLES <- c(
  sorted_maldi = "results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data/FigureS16F_sorted_maldi_ions.csv",
  sorted_sex = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3c_sorted_hepatocyte_lipid_sex_bias.csv",
  maldi_expt4 = "results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt4_ion_statistics.csv")

# Every effect is oriented so that a positive value means MALE, and zonation means log2 pericentral /
# periportal. The saved MALDI columns are female minus male (maldi_msi_analysis.R), and the saved
# sorted interaction is female minus male (cohort_panels_sorted_maldi.R), so both are negated here.
# Negating an axis flips the sign of its correlations, so this is the one place the orientation is
# decided and nothing downstream negates anything again.
three_assay_species <- function(tables = THREE_ASSAY_TABLES) {
  ions <- utils::read.csv(tables[["sorted_maldi"]], check.names = FALSE)
  sex <- utils::read.csv(tables[["sorted_sex"]], check.names = FALSE)
  expt4 <- utils::read.csv(tables[["maldi_expt4"]], check.names = FALSE)
  msp_require(ions, c("species", "class", "tier", "maldi_id", "maldi_mz", "delta_ppm",
    "sorted_female_log2_PC_PP", "sorted_male_log2_PC_PP", "sorted_interaction",
    "maldi_log2_PC_PP_female", "maldi_log2_PC_PP_male", "maldi_interaction"), "maldi_id")
  msp_require(sex, c("lipid", "logFC_male_vs_female", "t", "fcg_logFC", "fcg_t", "fcg_adj.P.Val"), "lipid")
  msp_require(expt4, c("id", "sex_log2fc_combined"), "id")
  stopifnot("A MALDI ion of Figure S16F is not in Table S26" = all(ions$maldi_id %in% expt4$id))
  # Both tables carry a `class` column, so the sex table is cut to the columns taken from it before
  # the merge rather than left to acquire a .x / .y suffix.
  sex <- sex[, c("lipid", "logFC_male_vs_female", "t", "fcg_logFC", "fcg_t", "fcg_adj.P.Val")]
  joined <- merge(ions, sex, by.x = "species", by.y = "lipid", sort = FALSE)
  joined$maldi_sex_log2fc <- -expt4$sex_log2fc_combined[match(joined$maldi_id, expt4$id)]
  joined <- joined[!is.na(joined$fcg_logFC), , drop = FALSE]
  out <- data.frame(species = joined$species, class = joined$class, tier = joined$tier,
    maldi_id = joined$maldi_id, maldi_mz = joined$maldi_mz, delta_ppm = joined$delta_ppm,
    bulk_sex_logFC = joined$fcg_logFC, bulk_sex_t = joined$fcg_t, bulk_sex_adj_P = joined$fcg_adj.P.Val,
    sorted_sex_logFC = joined$logFC_male_vs_female, sorted_sex_t = joined$t,
    sorted_zonation_female = joined$sorted_female_log2_PC_PP,
    sorted_zonation_male = joined$sorted_male_log2_PC_PP,
    sorted_zonation = (joined$sorted_female_log2_PC_PP + joined$sorted_male_log2_PC_PP) / 2,
    sorted_sex_by_zone = -joined$sorted_interaction,
    maldi_sex_log2fc = joined$maldi_sex_log2fc,
    maldi_zonation_female = joined$maldi_log2_PC_PP_female,
    maldi_zonation_male = joined$maldi_log2_PC_PP_male,
    maldi_zonation = (joined$maldi_log2_PC_PP_female + joined$maldi_log2_PC_PP_male) / 2,
    maldi_sex_by_zone = -joined$maldi_interaction, row.names = NULL)
  out[order(out$class, out$species, out$maldi_id), , drop = FALSE]
}

# The ten correlations the panel draws, in the order it draws them. x is always the quantity named
# first in the label.
THREE_ASSAY_COMPARISONS <- utils::read.csv(stringsAsFactors = FALSE, text = '
block,quantity,assays,x,y
same,Sex bias,bulk <-> sorted,bulk_sex_logFC,sorted_sex_logFC
same,Sex bias,bulk <-> MALDI,bulk_sex_logFC,maldi_sex_log2fc
same,Sex bias,sorted <-> MALDI,sorted_sex_logFC,maldi_sex_log2fc
same,Zonation F,sorted <-> MALDI,sorted_zonation_female,maldi_zonation_female
same,Zonation M,sorted <-> MALDI,sorted_zonation_male,maldi_zonation_male
same,Sex x zone,sorted <-> MALDI,sorted_sex_by_zone,maldi_sex_by_zone
against,Zonation,sorted,bulk_sex_logFC,sorted_zonation
against,Zonation,MALDI,bulk_sex_logFC,maldi_zonation
against,Sex x zone,sorted,bulk_sex_logFC,sorted_sex_by_zone
against,Sex x zone,MALDI,bulk_sex_logFC,maldi_sex_by_zone
')

# Fisher-z interval for Spearman's rho, with Bonett and Wright's standard error for a rank
# correlation. z is clamped only by atanh's own domain; rho never reaches +-1 here, and the
# assertion below would fail first if it did.
three_assay_interval <- function(rho, n, level = .95) {
  z <- atanh(rho)
  half <- stats::qnorm(1 - (1 - level) / 2) * 1.06 / sqrt(n - 3)
  c(tanh(z - half), tanh(z + half))
}

three_assay_correlations <- function(species, comparisons = THREE_ASSAY_COMPARISONS) {
  rows <- lapply(seq_len(nrow(comparisons)), function(i) {
    a <- species[[comparisons$x[i]]]
    b <- species[[comparisons$y[i]]]
    stopifnot(!anyNA(a), !anyNA(b))
    test <- suppressWarnings(stats::cor.test(a, b, method = "spearman", exact = FALSE))
    interval <- three_assay_interval(unname(test$estimate), length(a))
    cbind(comparisons[i, ], data.frame(n = length(a), spearman_rho = unname(test$estimate),
      spearman_p = test$p.value, ci_low = interval[1L], ci_high = interval[2L],
      n_same_sign = sum(sign(a) == sign(b)), row.names = NULL))
  })
  out <- do.call(rbind, rows)
  out$significant <- out$ci_low > 0 | out$ci_high < 0
  out
}

## ---- the panel ----------------------------------------------------------------

# Everything below is in points on the 612 x 792 artboard, y down. The panel was laid out for the
# bottom left of Figure 5 and moved to the supplement as Figure S16G on 28 December 2026, when James
# asked for a main-figure panel carrying the positive cross-assay result instead (now Figure 5G).
# A supplementary panel is placed from its own page, so the window these numbers describe no longer
# has to correspond to anything in main_figure_layout.csv; the panel keeps the Figure 5 corner's
# geometry, 10 pt shorter since the one-page fit of 28 December 2026 (see THREE_ASSAY_PAGE).
THREE_ASSAY_PAGE <- c(left = 11, top = 528, width = 176, height = 210)
THREE_ASSAY_AXIS <- c(left = 102, right = 178, low = -.45, high = .80)
THREE_ASSAY_LABEL_X <- c(quantity = 13, assays = 52)
THREE_ASSAY_ROWS <- c(541.0,                                      # heading of the first block
  553.5, 566.0, 578.5, 591.0, 603.5, 616.0,                       # its six correlations
  631.0,                                                          # heading of the second block
  643.5, 656.0, 668.5, 681.0)                                     # its four correlations
THREE_ASSAY_AXIS_Y <- c(line = 692.0, tick = 694.5, labels = 702.0, title = 712.5,
  note = 723.86, note2 = 731.86)   # the second line's descender ends at 732.86 pt, 5.14 pt above the page
# TIGHTENED 28 December 2026, from 220 pt to 210 pt. Figure S16 ran to 1133.91 pt assembled, over
# the 946.45 pt that fits one page of the manuscript Doc, so S16E, S16F and S16G now share a row
# (ROWS["S16"] in assemble_manuscript_figures.py) and the row's height is this panel's. The only
# thing that changed is leading: the row step is 12.5 pt instead of 13.5 (1.95x the 6.4 pt row
# labels, so still open), the gap before the second block's heading 15 pt instead of 17, and the
# gap from the last row to the axis 11 pt instead of 13.5. No type size moved.
# The window also starts 5 pt higher (top 528, not 533) while the drawing stays where it was, so
# the first heading has 13 pt of headroom instead of 8. The assembler sets the 12 pt panel letter
# at the panel's top-left corner with its baseline 1 mm inside the panel, and at 100% the heading's
# capitals cleared that baseline by 0.16 pt; in a scaled row they would not. The headroom is
# asserted below against the letter, not against the page edge.
# Minor ticks every 0.2, named every 0.4: at 6.4 pt "\u22120.4" is wider than the 0.2 step on a
# 72 pt axis, so naming every tick would overprint.
THREE_ASSAY_TICKS <- seq(-.4, .8, by = .2)
THREE_ASSAY_NAMED <- c(-.4, 0, .4, .8)
THREE_ASSAY_HEADINGS <- c(same = "The same effect, two assays", against = "Bulk sex bias against zonation")
# Figure 5's gonadal colours, by the name the row carries.
THREE_ASSAY_COLOURS <- c(`Zonation F` = "#e54141", `Zonation M` = "#4173d8")

three_assay_x <- function(rho, axis = THREE_ASSAY_AXIS) {
  axis[["left"]] + (rho - axis[["low"]]) / (axis[["high"]] - axis[["low"]]) * (axis[["right"]] - axis[["left"]])
}

# A title with one bold keyword, drawn as two pieces because an artboard panel has no markdown axis
# title. The pieces are placed from the measured width of the bold word, so the join is right at any
# font size and a longer keyword cannot overlap the rest.
three_assay_title <- function(keyword, rest, x, y, size = 7) {
  width <- msp_width_pt(keyword, size, "bold")
  list(msp_text_pt(x, y, keyword, size, hjust = 0, fontface = "bold"),
    msp_text_pt(x + width, y, rest, size, hjust = 0))
}

three_assay_panel <- function(tables = THREE_ASSAY_TABLES) {
  species <- three_assay_species(tables)
  stats <- three_assay_correlations(species)
  classes <- sort(table(species$class), decreasing = TRUE)

  # WHAT THE DATA HAVE TO BE. The counts and every drawn rho are fixed here, so that a change in any
  # of the three saved tables stops the build instead of redrawing the panel with other numbers.
  stopifnot(
    "Figure S16G no longer has 97 sorted-to-MALDI matches in all three assays" = nrow(species) == 97L,
    "Figure S16G no longer has 95 species behind its 97 matches" = length(unique(species$species)) == 95L,
    "Figure S16G no longer has 85 primary [M-H]- matches" = sum(species$tier == "primary") == 85L,
    "Figure S16G no longer has one sorted species per MALDI ion" = !anyDuplicated(species$maldi_id),
    "The lipid classes behind Figure S16G changed" =
      identical(as.integer(classes[c("PE", "FA", "CL", "PI", "PS", "PA", "SM")]), c(29L, 13L, 10L, 10L, 8L, 7L, 7L)),
    "A Figure S16G correlation is not on 97 matches" = all(stats$n == 97L))
  drawn <- stats$spearman_rho
  names(drawn) <- paste(stats$quantity, stats$assays)
  stopifnot("A Figure S16G correlation moved by more than 0.005" = all(abs(drawn - c(
    "Sex bias bulk <-> sorted" = .680, "Sex bias bulk <-> MALDI" = .187, "Sex bias sorted <-> MALDI" = .261,
    "Zonation F sorted <-> MALDI" = .294, "Zonation M sorted <-> MALDI" = .309,
    "Sex x zone sorted <-> MALDI" = .315, "Zonation sorted" = -.040, "Zonation MALDI" = .195,
    "Sex x zone sorted" = .108, "Sex x zone MALDI" = -.168)[names(drawn)]) < .005))
  # The borrowed geometry has to still hold the data: every interval inside the axis, and every label
  # inside the column it is given.
  stopifnot("A Figure S16G interval runs off its axis" =
      min(stats$ci_low) > THREE_ASSAY_AXIS[["low"]] && max(stats$ci_high) < THREE_ASSAY_AXIS[["high"]],
    "A Figure S16G row label runs into the axis" =
      max(vapply(unique(stats$quantity), msp_width_pt, numeric(1L), size = 6.4)) <
        THREE_ASSAY_LABEL_X[["assays"]] - THREE_ASSAY_LABEL_X[["quantity"]] - 1 &&
      max(vapply(unique(stats$assays), function(s) msp_width_pt(three_assay_text(s), 6.4), numeric(1L))) <
        THREE_ASSAY_AXIS[["left"]] - THREE_ASSAY_LABEL_X[["assays"]] - 3)

  y <- THREE_ASSAY_ROWS
  heads <- c(1L, 8L)
  rows <- setdiff(seq_along(y), heads)
  # row_y, not y: `y` is the name of the column the correlation is computed on.
  stats$row_y <- y[rows]
  stats$colour <- unname(ifelse(stats$quantity %in% names(THREE_ASSAY_COLOURS),
    THREE_ASSAY_COLOURS[stats$quantity], "black"))
  ticks <- data.frame(rho = THREE_ASSAY_TICKS, x = three_assay_x(THREE_ASSAY_TICKS))
  named <- data.frame(rho = THREE_ASSAY_NAMED, x = three_assay_x(THREE_ASSAY_NAMED),
    label = sub("^-", "\u2212", formatC(THREE_ASSAY_NAMED, format = "g")))
  note <- c(sprintf("%d sorted-to-MALDI matches, %d species, %d [M\u2212H]\u2212",
      nrow(species), length(unique(species$species)), sum(species$tier == "primary")),
    "bulk FCG 43 mice, sorted 5 + 5, MALDI 3 + 3")
  stopifnot("A Figure S16G provenance line runs off the page" =
    max(vapply(note, msp_width_pt, numeric(1L), size = 6)) <
      THREE_ASSAY_PAGE[["left"]] + THREE_ASSAY_PAGE[["width"]] - THREE_ASSAY_LABEL_X[["quantity"]] - 8)
  # The page was shortened to 205 pt on 28 December 2026 so that S16E, S16F and S16G fit one row of
  # Figure S16's assembled page. These three say the drawing still fits the shorter window: the first
  # heading's capital stands inside the top, the last provenance line's descender inside the bottom,
  # and the rows stay clear of the axis they sit above. A further trim fails here instead of printing
  # type that runs off the panel.
  stopifnot(
    # 2.83465 pt is the 1 mm the assembler drops the panel letter's baseline below the panel's top.
    "Figure S16G's first heading runs into the panel letter" =
      THREE_ASSAY_ROWS[1L] - .716 * 7 > THREE_ASSAY_PAGE[["top"]] + 2.83465 + 2,
    "Figure S16G's provenance lines run below its page" =
      THREE_ASSAY_AXIS_Y[["note2"]] + .22 * 6 < THREE_ASSAY_PAGE[["top"]] + THREE_ASSAY_PAGE[["height"]],
    "A Figure S16G row runs into its axis" =
      max(THREE_ASSAY_ROWS) + 7 < THREE_ASSAY_AXIS_Y[["line"]],
    "Figure S16G's rows are set tighter than their 6.4 pt type" =
      min(diff(THREE_ASSAY_ROWS)) >= 9)

  # The axis title is centred under the axis, not under the label columns, so it reads as the axis's
  # own title; its left end is found from the measured width of both pieces.
  title_x <- mean(THREE_ASSAY_AXIS[c("left", "right")]) -
    (msp_width_pt("Spearman", 7, "bold") + msp_width_pt(" \u03c1 (95% CI)", 7)) / 2
  layers <- list(
    # The zero line is drawn under the points, as in Figure S16F, because a vertical rule over ten
    # markers cuts them in half.
    msp_line_pt(three_assay_x(0), y[2L] - 7, three_assay_x(0), y[length(y)] + 7, .25,
      colour = "grey62", linetype = "22"),
    msp_text_pt(THREE_ASSAY_LABEL_X[["quantity"]], y[heads], unname(THREE_ASSAY_HEADINGS), 7,
      hjust = 0, fontface = "bold"),
    msp_text_pt(THREE_ASSAY_LABEL_X[["quantity"]], stats$row_y, three_assay_text(stats$quantity), 6.4,
      hjust = 0, colour = stats$colour),
    msp_text_pt(THREE_ASSAY_LABEL_X[["assays"]], stats$row_y, three_assay_text(stats$assays), 6.4, hjust = 0),
    msp_line_pt(three_assay_x(stats$ci_low), stats$row_y - 2.2, three_assay_x(stats$ci_high), stats$row_y - 2.2,
      .5, colour = stats$colour),
    ggplot2::annotate("point", x = three_assay_x(stats$spearman_rho), y = stats$row_y - 2.2,
      shape = ifelse(stats$significant, 16L, 1L), size = 1.5, stroke = .4, colour = stats$colour),
    msp_line_pt(THREE_ASSAY_AXIS[["left"]], THREE_ASSAY_AXIS_Y[["line"]],
      THREE_ASSAY_AXIS[["right"]], THREE_ASSAY_AXIS_Y[["line"]], .2),
    msp_line_pt(ticks$x, THREE_ASSAY_AXIS_Y[["line"]], ticks$x,
      THREE_ASSAY_AXIS_Y[["line"]] + ifelse(ticks$rho %in% THREE_ASSAY_NAMED, 2.5, 1.5), .2),
    msp_text_pt(named$x, THREE_ASSAY_AXIS_Y[["labels"]], named$label, 6.4),
    three_assay_title("Spearman", " \u03c1 (95% CI)", title_x, THREE_ASSAY_AXIS_Y[["title"]]),
    msp_text_pt(THREE_ASSAY_LABEL_X[["quantity"]],
      c(THREE_ASSAY_AXIS_Y[["note"]], THREE_ASSAY_AXIS_Y[["note2"]]), note, 6, hjust = 0, colour = "grey25"))

  message(sprintf("S16G: %s %s rho %+.3f [%+.3f, %+.3f] p %.3g", stats$quantity, stats$assays,
    stats$spearman_rho, stats$ci_low, stats$ci_high, stats$spearman_p))
  msp_artboard_panel(layers, list(three_assay_species = species,
      three_assay_correlations = stats[, setdiff(names(stats), c("row_y", "colour"))]),
    unname(THREE_ASSAY_PAGE))
}

# "<->" and "x" are written in the source tables as ASCII so that the CSV stays plain; the panel
# prints the real characters.
three_assay_text <- function(x) {
  x <- gsub("<->", "\u2194", x, fixed = TRUE)
  x <- gsub(" x ", " \u00d7 ", x, fixed = TRUE)
  x <- sub(" F$", " \u2640", x)
  sub(" M$", " \u2642", x)
}
