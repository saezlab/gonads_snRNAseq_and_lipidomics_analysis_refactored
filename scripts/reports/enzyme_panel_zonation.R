# Figure 5G: the lipid-structure enzyme panel of Figure 2, read in the zonation fit Figure 5 is
# built on.
#
#   Rscript scripts/reports/enzyme_panel_zonation.R                 # to results/figure_panels/Figure5/
#   Rscript scripts/reports/enzyme_panel_zonation.R --output=DIR    # to a scratch directory
#
# Figure 2 asks which enzymes of the lipid-structure machinery carry a gonadal sex bias in
# hepatocytes, and follows Cers6. Figure 6 asks which genes are zonated differently in the two
# gonadal sexes. This panel puts the first question's genes on the second question's axes: every
# hepatocyte-expressed enzyme of the panel (Table S15), each at its periportal minus pericentral t
# inside ovary-bearing mice (x) and inside testis-bearing mice (y), which are the axes of Figure 5A.
# Colour is the four sex-and-zone classes of Figure 5A-B, carried by the enzymes that are zonated in
# exactly one gonadal sex and whose zonation differs between the two, both at |t| > 4.4. Everything
# else is the grey ground, drawn at the same size and behind
# them. The page writes no key: 5H stands beside it in the same row and fills its four boxes in the
# same four colours, over named sexes and named zones, so the colours are read off it directly. One
# rule runs across the whole row: the hue is the gonadal sex, red for female and blue for male, and
# the lightness is the end of the lobule, dark for pericentral and light for periportal.
#
# Nothing is fitted here. Every value is read at run time from the saved release tables of Workflows
# 26 and 05, so a change to the enzyme panel reaches this page without an edit here. No count or
# threshold is written into the panel: the assertions below are expressed against the tables as they
# are read, and the one gene list in the file is the set of names the page places by hand.
#
# MEMBERSHIP OF FIGURE 5A'S SEX-POLARISED SET IS NO LONGER DRAWN. Until 27 December 2026 a black ring
# was put round every enzyme Workflow 05 selects, a second drawn encoding on top of colour and name.
# James asked for it to go, so the ring is gone and nothing replaced it: the selected enzymes are
# among the ones this page already colours and names, so a reader loses no mark, only a redundant
# one. The membership itself is still read from Workflow 05's own summary and is still never
# recomputed from a cut on the interaction t, because Workflow 05's selection is stricter than that
# cut — across this panel 16 enzymes cross |t| > 4.4 and 2 of them are selected. The guards below
# still check that selected set against the names this page places, so a gene entering Figure 5's
# selection fails here rather than being drawn unnamed.
#
# NAMES ARE PLACED BY HAND, NOT BY ggrepel, and each one is joined to its own point by a long leader.
# The short leaders this page used until 27 December 2026 were the real readability problem the ring
# was covering for: a name a few points from a cluster does not say which member of the cluster it
# belongs to. Every name now sits in empty ground four to six t-units from its enzyme, with a leader
# that crosses the gap, and the clearance of both the name and its leader is asserted below. Hand
# placement is kept rather than handed to ggrepel because this page is a committed PDF: ggrepel
# solves the layout afresh on every run, so the artwork would move whenever the data or the font
# metrics shifted, and the first submission places names this way in any case.
#
# What it shows, from those tables as they stand: the machinery is zonated, but it sits on the
# identity line, so the zonation is the same in both gonadal sexes; the exceptions are the enzymes
# Figure 5 itself selects, which are the coloured and named ones; and Cers6, the enzyme Figure 2
# follows, is periportal in both gonadal sexes and is not among them, so the chain-length result of
# Figure 2 is a gonadal result and not a zonal one.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

EPZ_ENZYMES <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel_expanded/tables/TableS15_enzyme_panel.csv"
EPZ_ZONE <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05"
# The interaction t Workflow 05 screens on. Its selection is stricter than this cut, so the cut is
# used only to check that nothing Figure 5 selects fails it, never to decide the selection.
EPZ_THRESHOLD <- 4.4
# The drawn square, and the frame drawn around it. Both are Figure 5A's: that panel plots the same
# two axes over every gene, draws them to +/- 15 with the frame .8 wider, and sets any gene beyond
# the bound on the bound rather than dropping it. The enzyme panel reaches |t| 23.46, so the crop
# puts a handful of the grey ground on the limit; it is asserted below that no coloured, selected or
# named enzyme is ever among them, and the count is printed on every run.
EPZ_BOUND <- 15
EPZ_FRAME <- EPZ_BOUND + .8
EPZ_LAYOUT <- "results/figure_panels/main_figure_layout.csv"
# The four sex-and-zone classes of Figure 5A-B. The values are HZ_CLASS_COLS in
# scripts/core/hormone_zonation_panels.R, which draws Figure S17C on the same classes. They are
# repeated here rather than sourced, and checked against that file at run time so the two pages
# cannot drift apart. This page writes no key; 5H beside it names the same four colours.
EPZ_SOURCE_CLASSES <- "scripts/core/hormone_zonation_panels.R"
EPZ_CLASS_COLS <- c("Ovaries pericentral" = "#bf2e2e", "Ovaries periportal" = "#ff6969",
  "Testes pericentral" = "#205cbc", "Testes periportal" = "#7ba7ff")
# The enzyme Figure 2 follows, in a dark grey with a bold name so it can be found in a cloud of several
# hundred. That grey is not one of the four classes and not the ground's grey, so the mark reads as "the
# gene this figure is about" and nothing else.
EPZ_LEAD <- "Cers6"
# The colour of that mark and of its name, dark grey since 28 December 2026 (James: "colour Cers6 dark grey
# instead of black"). Taken from the one named constant so the paper's other emphases of this gene follow it.
EPZ_LEAD_COLOUR <- MSP_LEAD_ENZYME_GREY
# One marker size for every enzyme, in ggplot's point units: the ground, the four classes and the lead
# enzyme. Order of drawing, not size, keeps the coloured points on top.
EPZ_POINT_PT <- 1.35
# How many coloured enzymes are named for the size of their sex-by-zone interaction |t| (James, 29 December
# 2026: "label a couple more points in G"): the five largest, which hold two of the class exemplars.
EPZ_NAMED_INTERACTIONS <- 5L

epz_check_palette <- function() {
  src <- paste(readLines(EPZ_SOURCE_CLASSES, warn = FALSE), collapse = "\n")
  named <- sprintf('"%s" = "%s"', names(EPZ_CLASS_COLS), unname(EPZ_CLASS_COLS))
  stopifnot("The shared sex-and-zone palette has changed; Figure 5G no longer matches it" =
    all(vapply(named, function(pair) grepl(pair, src, fixed = TRUE), logical(1L))))
}

# The page is the slot Figure 6 gives this link, read from the measured layout rather than written
# here, so the drawn page and the assembled figure can never disagree. Placed at 100%.
epz_page <- function() {
  layout <- utils::read.csv(EPZ_LAYOUT, stringsAsFactors = FALSE)
  slot <- layout[layout$reference == "Fig5G", ]
  stopifnot("Figure 5G has no single row in main_figure_layout.csv" = nrow(slot) == 1L,
    "Figure 5G is not placed at 100%" = slot$scale == 1)
  c(width = slot$width_pt, height = slot$height_pt)
}

# The side of the drawn square in points. coord_fixed() makes the square as large as the smaller of
# the two directions allows once the axis furniture is taken off, so it follows the layout row
# instead of being written here: the key and the placed names are laid out in the square's own data
# units and have to know how many points a unit is worth.
epz_square_pt <- function(page) min(page[["width"]] - 22, page[["height"]] - 20)

# A length in points, expressed in the units of the drawn square.
epz_units <- function(points, square) points * 2 * EPZ_BOUND / square

# The width of a gene name as it will be set, in the square's units: the real Arial advance, not an
# average per character, because a name that measures short runs off the frame instead of failing
# the clearance test. The lead enzyme is set bold, so it is measured bold.
epz_text_units <- function(label, square, size = 7) {
  width <- systemfonts::string_width(label, family = manuscript_panel_font, size = size,
    italic = TRUE, weight = ifelse(label == EPZ_LEAD, "bold", "normal"))
  epz_units(width, square)
}

epz_data <- function() {
  panel <- utils::read.csv(EPZ_ENZYMES, stringsAsFactors = FALSE)
  enzymes <- panel[panel$expressed_hepatocytes, ]
  zone <- utils::read.csv(file.path(EPZ_ZONE, "t_table_zonation.csv"), stringsAsFactors = FALSE)
  selected <- utils::read.csv(file.path(EPZ_ZONE, "sex_specific_zonation_genes_summary.csv"), stringsAsFactors = FALSE)
  index <- match(enzymes$gene, zone$gene)
  # The drawn points are the hepatocyte-expressed rows of Table S15 and nothing else, whatever the
  # panel holds: an enzyme added to or taken out of the panel moves this page and no count here.
  stopifnot("An enzyme of the Figure 2 panel is missing from the Figure 5 zonation fit" = !anyNA(index),
    "The drawn points are not the hepatocyte-expressed rows of Table S15" =
      nrow(enzymes) == sum(panel$expressed_hepatocytes) && !anyDuplicated(enzymes$gene),
    "An enzyme is drawn without a sex-bias call" = !anyNA(enzymes$sex_biased))
  d <- data.frame(gene = enzymes$gene, group = enzymes$group,
    x = zone$portalova_vs_centralova[index], y = zone$portaltestes_vs_centraltestes[index],
    interaction_t = zone$testes_effect_zonation[index],
    bias = ifelse(enzymes$sex_biased, paste0(enzymes$direction, "-biased"), "not biased"),
    stringsAsFactors = FALSE)
  # Membership of Figure 5A's own sex-polarised gene set, read from Workflow 05's summary. It is not
  # the threshold: Workflow 05 selects a subset of the genes that clear the cut, so recomputing it
  # here would mark genes Figure 6 does not pick. Nothing on the page is drawn from this column now
  # that the ring is gone; it is what the naming guards below are measured against.
  d$selected <- d$gene %in% selected$gene
  stopifnot("Figure 5's sex-polarised gene list is empty" = nrow(selected) > 0L,
    "Figure 5 selects an enzyme that does not clear its own interaction threshold" =
      all(abs(d$interaction_t[d$selected]) > EPZ_THRESHOLD))
  # Colour marks an enzyme that is zonated in exactly one gonadal sex and whose zonation differs between
  # the two, in the class Figure 5A-B name: the sex it is zonated in, and the end of the lobule it
  # favours there. Both conditions use EPZ_THRESHOLD, the cut Figure 5A's own selection uses.
  #
  # Workflow 05 also asks for |t| < 1 in the other sex. That last condition is left out here, because it
  # would colour two enzymes of this panel only; so the rule is weaker than Figure 5A's by that one
  # condition, and every gene Workflow 05 does classify is asserted below to take the class it was given.
  # Without the interaction term an enzyme just over the cut in one sex and just under it in the other
  # would be coloured although the two sexes do not differ.
  zonated_ova <- abs(d$x) > EPZ_THRESHOLD
  zonated_testes <- abs(d$y) > EPZ_THRESHOLD
  differs <- abs(d$interaction_t) > EPZ_THRESHOLD
  d$class <- ifelse(differs & zonated_ova & !zonated_testes,
      ifelse(d$x < 0, "Ovaries pericentral", "Ovaries periportal"),
    ifelse(differs & zonated_testes & !zonated_ova,
      ifelse(d$y < 0, "Testes pericentral", "Testes periportal"), NA_character_))
  published <- selected$category[match(d$gene, selected$gene)]
  stopifnot("A class drawn here is not one of Figure 5's four sex-and-zone classes" =
      all(stats::na.omit(d$class) %in% names(EPZ_CLASS_COLS)),
    "Figure 5 classifies an enzyme and this page gives it another colour" =
      all(is.na(published) | (!is.na(d$class) & d$class == published)))
  # Figure 5A's treatment of a gene beyond the bound: it is drawn on the bound, never dropped.
  # The class above is taken from the unclamped values, so the crop cannot change what is coloured.
  d$plot_x <- pmax(-EPZ_BOUND, pmin(EPZ_BOUND, d$x))
  d$plot_y <- pmax(-EPZ_BOUND, pmin(EPZ_BOUND, d$y))
  d$clamped <- d$plot_x != d$x | d$plot_y != d$y
  d
}

# One name per colour group, chosen by the panel's own question rather than by hand: the enzyme of
# that group whose zonation differs most between the two gonadal sexes, |x - y|, which is the
# distance from the identity line up to a constant factor. A class that holds no enzyme has no exemplar.
# The enzymes with the largest interaction |t|, EPZ_NAMED_INTERACTIONS of them, and the lead enzyme are named on top.
epz_named_genes <- function(d) {
  exemplar <- vapply(intersect(names(EPZ_CLASS_COLS), d$class), function(class) {
    group <- d[which(d$class == class), ]
    group$gene[which.max(abs(group$x - group$y))]
  }, "")
  coloured <- d[!is.na(d$class), ]
  strongest <- utils::head(coloured$gene[order(-abs(coloured$interaction_t))], EPZ_NAMED_INTERACTIONS)
  unique(c(unname(exemplar), strongest, EPZ_LEAD))
}

epz_panel <- function(d, square) {
  # Nothing the panel says may sit on the limit: a coloured, selected or named enzyme growing past the
  # bound in a future release fails here rather than being drawn against the frame.
  stopifnot("A coloured or named enzyme now lies outside the drawn square" =
    !any(d$clamped & (!is.na(d$class) | d$selected | d$gene %in% epz_named_genes(d))))
  epz_check_palette()
  # The ground's grey is Figure 5A's own #CECECE, so the two panels put the same weight on the genes
  # neither of them is about.
  colours <- c(EPZ_CLASS_COLS, "no zonation difference between the gonadal sexes" = "#CECECE")
  d$category <- ifelse(is.na(d$class), "no zonation difference between the gonadal sexes", d$class)
  # The enzymes with no class are the ground of the panel and are drawn first, so a grey marker can
  # never sit over a coloured one. The split is asserted rather than left to the row order.
  back <- d[is.na(d$class), ]
  front <- d[!is.na(d$class), ]
  stopifnot("The grey cloud is not behind the coloured points" =
    nrow(back) + nrow(front) == nrow(d) && !any(!is.na(back$class)) && !anyNA(front$class))
  # The lead enzyme is drawn over everything, in a dark grey. It was black until 28 December 2026, when
  # James asked for "dark grey instead of black"; the grey is MSP_LEAD_ENZYME_GREY, named once in
  # manuscript_panel_io.R because Cers6 is marked out in Figure 2E and in the knockdown read-outs too and
  # the three must not drift apart. The colour is still none of the four classes and none of the ground's
  # grey, so the mark says "the gene this figure is about" and nothing else, and both of those are asserted
  # rather than assumed. The gene is also not one Figure 5 selects; if it ever were, the panel's own
  # sentence - that the chain-length result is gonadal and not zonal - would no longer hold, so that is
  # checked too. The check outlived the ring it was first written for.
  lead <- d[d$gene == EPZ_LEAD, ]
  lead_hex <- grDevices::rgb(t(grDevices::col2rgb(EPZ_LEAD_COLOUR)), maxColorValue = 255)
  stopifnot("The enzyme Figure 2 follows is not drawn on this page" = nrow(lead) == 1L,
    "The lead enzyme is now one Figure 5 selects; this page no longer reads as a gonadal result" =
      !lead$selected,
    "Figure 5G's lead enzyme is drawn in a colour the panel already uses for something else" =
      !toupper(lead_hex) %in% toupper(unname(colours)),
    "Figure 5G's lead enzyme is drawn in black again, not the dark grey James asked for" =
      !toupper(lead_hex) %in% c("#000000", "BLACK"),
    "Figure 5G's lead enzyme no longer stands out against the panel's grey ground" =
      sum(grDevices::col2rgb(EPZ_LEAD_COLOUR)) < sum(grDevices::col2rgb("#CECECE")) - 300)
  # The names, placed in the empty ground away from their points and joined by a long leader, as
  # the first submission places names: one enzyme for each colour group that holds any and the five
  # largest interactions, by the rules in epz_named_genes(), and the enzyme Figure 2 follows. Which genes those are is derived from the
  # tables; only where their names sit on the page is written here, so a change in the data fails
  # the assertion below instead of printing a name beside the wrong point. Each anchor is chosen so
  # that the leader runs out of the cloud into open ground, which is what tells the reader which
  # point of a cluster the name belongs to.
  named <- data.frame(gene = c("Abca3", "Elovl3", "Serinc5", "Cers6", "Acer2", "Apoa2", "Apoc1"),
    label_x = c(9, 4, -5.5, 1, 6.5, .5, -1), label_y = c(-2.5, -11, 7.8, 13, -6.5, -12.6, -14.5),
    hjust = c(1, 0, 1, 1, 0, 0, 0), stringsAsFactors = FALSE)
  named$selected <- named$gene %in% d$gene[d$selected]
  place <- merge(named, d[c("gene", "plot_x", "plot_y", "category")], by = "gene")
  stopifnot("A name this page places is not an enzyme of the panel" = nrow(place) == nrow(named),
    "The enzymes this page names are no longer the group exemplars, the largest interactions and the lead enzyme" =
      setequal(named$gene, epz_named_genes(d)),
    "Figure 5 selects an enzyme this page leaves unnamed; place its name" =
      all(d$gene[d$selected] %in% named$gene[named$selected]))
  # A name has to stand clear of every point over its whole length, not only at its anchor.
  span <- epz_text_units(place$gene, square)
  room <- epz_units(7, square) * .45
  left <- place$label_x - ifelse(place$hjust == 1, span, 0)
  clear <- vapply(seq_len(nrow(place)), function(i) {
    !any(d$plot_x > left[i] - .8 & d$plot_x < left[i] + span[i] + .8 &
      abs(d$plot_y - place$label_y[i]) < room + .8)
  }, logical(1L))
  # The leader itself has to cross open ground, and it has to be long enough to read as a leader
  # rather than as a tick on the marker. Both are measured here, because the leader is now what
  # carries the name to its point: msp_placed_labels() draws it from the gap beside the name to the
  # enzyme, so the same two end points are reconstructed.
  lead_x <- place$label_x + ifelse(place$hjust == 1, .4, -.4)
  leader <- vapply(seq_len(nrow(place)), function(i) {
    others <- d[d$gene != place$gene[i], ]
    dx <- place$plot_x[i] - lead_x[i]
    dy <- place$plot_y[i] - place$label_y[i]
    along <- pmax(0, pmin(1, ((others$plot_x - lead_x[i]) * dx +
      (others$plot_y - place$label_y[i]) * dy) / (dx^2 + dy^2)))
    min(sqrt((others$plot_x - lead_x[i] - along * dx)^2 +
      (others$plot_y - place$label_y[i] - along * dy)^2))
  }, numeric(1L))
  # Apoa2, Apoc1 and Acer3 lie within half a unit of one another. There the leader has to come no closer to a
  # neighbour than its own point does, so that it still ends at the enzyme it names.
  neighbour <- vapply(seq_len(nrow(place)), function(i) {
    others <- d[d$gene != place$gene[i], ]
    min(sqrt((others$plot_x - place$plot_x[i])^2 + (others$plot_y - place$plot_y[i])^2))
  }, numeric(1L))
  length_units <- sqrt((place$plot_x - lead_x)^2 + (place$plot_y - place$label_y)^2)
  stopifnot("A gene name of Figure 5G sits on an enzyme" = all(clear),
    "A leader of Figure 5G passes over an enzyme that is not its own" = all(leader >= pmin(.5, neighbour) - 1e-9),
    "A leader of Figure 5G is too short to say which enzyme its name belongs to" =
      all(length_units > 3),
    "A gene name of Figure 5G runs off the frame" =
      all(left > -EPZ_FRAME & left + span < EPZ_FRAME & abs(place$label_y) < EPZ_FRAME))
  # No key is written on this page. Figure 5H stands immediately to its right in the same row and
  # fills its four boxes in these same four colours over named sexes and named zones; the position of
  # a coloured marker on these axes says the same thing its colour does, so a second key here would
  # only repeat it.
  ggplot2::ggplot(d, ggplot2::aes(plot_x, plot_y)) +
    # The identity line is the panel's question: an enzyme on it is zonated the same way in both
    # gonadal sexes. Dashed, so msp_reference_lines_on_top() carries it above the points.
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .23, colour = "grey36") +
    # The ground's grey and the sparse axes are Figure 5A's, so the two scatters of the same two axes
    # read as one pair.
    ggplot2::geom_point(data = back, ggplot2::aes(colour = category), size = EPZ_POINT_PT, stroke = 0) +
    ggplot2::geom_point(data = front, ggplot2::aes(colour = category), size = EPZ_POINT_PT, stroke = 0) +
    ggplot2::geom_point(data = lead, size = EPZ_POINT_PT, stroke = 0, colour = EPZ_LEAD_COLOUR) +
    # msp_placed_labels() colours each name from a "category" column of the points, so a name carries
    # the colour of its own marker: the exemplars take their class colour, the lead enzyme takes
    # its dark grey, and any other unclassified name is set in black rather than in the ground's grey,
    # which would be too pale to read. The lead enzyme's name is set bold, as Figure 3 sets it.
    msp_placed_labels(transform(d, category = ifelse(d$gene == EPZ_LEAD, "lead",
        ifelse(is.na(class), "named", category)),
      face = ifelse(d$gene == EPZ_LEAD, "bold.italic", "italic")), named,
      "gene", "plot_x", "plot_y", c(colours, named = "black", lead = EPZ_LEAD_COLOUR),
      gap = .4, size = 7, face = "italic") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = c(-1, -.5, 0, .5, 1) * EPZ_BOUND,
      labels = msp_sparse_labels(c(-EPZ_BOUND, 0, EPZ_BOUND))) +
    ggplot2::scale_y_continuous(breaks = c(-1, -.5, 0, .5, 1) * EPZ_BOUND,
      labels = msp_sparse_labels(c(-EPZ_BOUND, 0, EPZ_BOUND))) +
    ggplot2::coord_fixed(xlim = c(-1, 1) * EPZ_FRAME, ylim = c(-1, 1) * EPZ_FRAME, expand = FALSE) +
    ggplot2::labs(x = msp_sex_title("female", "zonation bias (t-statistic)"),
      y = msp_sex_title("male", "zonation bias (t-statistic)")) +
    msp_theme() +
    # Figure 5A trims the y-axis title's right margin so its gap to the tick labels matches the
    # x axis's; the same trim is needed here for the same reason.
    msp_markdown_titles() + ggplot2::theme(axis.title.y = ggtext::element_markdown(angle = 90, margin = ggplot2::margin(r = 1.3)))
}

epz_write <- function(output) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  page <- epz_page()
  d <- epz_data()
  manuscript_panel_graphics(epz_panel(d, epz_square_pt(page)), file.path(output, "Figure5G"),
    msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
  message(sprintf(paste("%d enzymes; %d zonated at |t| > %.1f in at least one gonadal sex;",
    "r = %.3f between the two gonadal sexes; largest |t| %.2f, %d drawn on the +/- %d limit;",
    "%d selected by Figure 5 (%s)"),
    nrow(d), sum(abs(d$x) > EPZ_THRESHOLD | abs(d$y) > EPZ_THRESHOLD), EPZ_THRESHOLD,
    stats::cor(d$x, d$y), max(abs(c(d$x, d$y))), sum(d$clamped), EPZ_BOUND,
    sum(d$selected), paste(d$gene[d$selected], collapse = ", ")))
  classes <- table(factor(d$class, levels = names(EPZ_CLASS_COLS)))
  message(sprintf("coloured %d of %d: %s; %d grey", sum(classes), nrow(d),
    paste(sprintf("%s %d", names(classes), as.integer(classes)), collapse = ", "),
    sum(is.na(d$class))))
  lead <- d[d$gene == EPZ_LEAD, ]
  message(sprintf("%s: ovaries t %.2f, testes t %.2f, interaction t %.2f, class %s", EPZ_LEAD,
    lead$x, lead$y, lead$interaction_t, ifelse(is.na(lead$class), "none", lead$class)))
  invisible(file.path(output, "Figure5G.pdf"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  output <- if (length(args)) sub("^--output=", "", args[[1L]]) else "results/figure_panels/Figure5"
  epz_write(output)
}
