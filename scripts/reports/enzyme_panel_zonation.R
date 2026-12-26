# Figure 6H: the a priori chain-length enzyme panel of Figure 3, read in the zonation fit Figure 6
# is built on.
#
#   Rscript scripts/reports/enzyme_panel_zonation.R                 # to results/figure_panels/Figure6/
#   Rscript scripts/reports/enzyme_panel_zonation.R --output=DIR    # to a scratch directory
#
# Figure 3 asks which enzymes of the N-acyl chain-length and saturation machinery carry a gonadal
# sex bias in hepatocytes, and follows Cers6. Figure 6 asks which genes are zonated differently in
# the two gonadal sexes. This panel puts the first question's genes on the second question's axes:
# every hepatocyte-expressed enzyme of the a priori panel (Table S15), each at its periportal minus
# pericentral t inside ovary-bearing mice (x) and inside testis-bearing mice (y), which are the axes
# of Figure 6A. Colour is Figure 3B's: the gene's own gonadal sex bias in hepatocytes.
#
# Nothing is fitted here. Every value is read at run time from the saved release tables of Workflows
# 26 and 05, so a change to the enzyme panel reaches this page without an edit here. No count, gene
# name or threshold is written into the panel: the assertions below are expressed against the tables
# as they are read, and the one gene list in the file is the set of names the page places by hand.
#
# What it shows, from those tables as they stand: the machinery is zonated, but it sits on the
# identity line, so the zonation is the same in both gonadal sexes; the exceptions are the enzymes
# Figure 6 itself selects, which are ringed, as Figure 3C rings Cers6; and Cers6, the enzyme
# Figure 3 follows, is periportal in both gonadal sexes and is not among them, so the chain-length
# result of Figure 3 is a gonadal result and not a zonal one.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

EPZ_ENZYMES <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/tables/TableS15_enzyme_panel.csv"
EPZ_ZONE <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05"
# Figure 6's own selection threshold, |sex x zone interaction t|, from Workflow 05.
EPZ_THRESHOLD <- 4.4
# The drawn square. Wide enough that no enzyme is clamped, which is asserted below.
EPZ_BOUND <- 19.5
EPZ_LAYOUT <- "results/figure_panels/main_figure_layout.csv"

# The page is the slot Figure 6 gives this link, read from the measured layout rather than written
# here, so the drawn page and the assembled figure can never disagree. Placed at 100%.
epz_page <- function() {
  layout <- utils::read.csv(EPZ_LAYOUT, stringsAsFactors = FALSE)
  slot <- layout[layout$reference == "Fig6H", ]
  stopifnot("Figure 6H has no single row in main_figure_layout.csv" = nrow(slot) == 1L,
    "Figure 6H is not placed at 100%" = slot$scale == 1)
  c(width = slot$width_pt, height = slot$height_pt)
}

epz_data <- function() {
  panel <- utils::read.csv(EPZ_ENZYMES, stringsAsFactors = FALSE)
  enzymes <- panel[panel$expressed_hepatocytes, ]
  zone <- utils::read.csv(file.path(EPZ_ZONE, "t_table_zonation.csv"), stringsAsFactors = FALSE)
  selected <- utils::read.csv(file.path(EPZ_ZONE, "sex_specific_zonation_genes_summary.csv"), stringsAsFactors = FALSE)
  index <- match(enzymes$gene, zone$gene)
  # The drawn points are the hepatocyte-expressed rows of Table S15 and nothing else, whatever the
  # panel holds: an enzyme added to or taken out of the panel moves this page and no count here.
  stopifnot("An enzyme of the Figure 3 panel is missing from the Figure 6 zonation fit" = !anyNA(index),
    "The drawn points are not the hepatocyte-expressed rows of Table S15" =
      nrow(enzymes) == sum(panel$expressed_hepatocytes) && !anyDuplicated(enzymes$gene),
    "An enzyme is drawn without a sex-bias call" = !anyNA(enzymes$sex_biased))
  d <- data.frame(gene = enzymes$gene, group = enzymes$group,
    x = zone$portalova_vs_centralova[index], y = zone$portaltestes_vs_centraltestes[index],
    interaction_t = zone$testes_effect_zonation[index],
    bias = ifelse(enzymes$sex_biased, paste0(enzymes$direction, "-biased"), "not biased"),
    stringsAsFactors = FALSE)
  d$selected <- d$gene %in% selected$gene
  # The selection drawn is Figure 6's own, so the panel can never ring a gene that figure does not pick.
  stopifnot("The ringed enzymes are not the ones Figure 6 selects" =
    all(d$selected == (abs(d$interaction_t) > EPZ_THRESHOLD)))
  d
}

epz_panel <- function(d) {
  # Every enzyme has to fit inside the drawn square: a larger effect in a future release fails here
  # rather than being silently clipped at the axis.
  stopifnot("An enzyme lies outside the drawn square" = max(abs(c(d$x, d$y))) < EPZ_BOUND - .5)
  colours <- c("female-biased" = unname(GONADAL_COLORS[["Ovaries"]]),
    "male-biased" = unname(GONADAL_COLORS[["Testes"]]), "not biased" = "grey68")
  # Two names only, placed in the empty ground beside their points and joined by a leader, as the
  # first submission places names: the enzyme Figure 3 follows, and the one Figure 6 selects. The
  # names are placed by hand, so the page has to be redrawn if the selection grows; that is checked
  # here against the table as read rather than assumed.
  named <- data.frame(gene = c("Cers6", "Elovl3"), label_x = c(3.2, 3.6), label_y = c(14.2, -14.6),
    hjust = c(1, 0), stringsAsFactors = FALSE)
  place <- merge(named, d[c("gene", "x", "y", "bias")], by = "gene")
  stopifnot("A name this page places is not an enzyme of the panel" = nrow(place) == nrow(named),
    "Figure 6 selects an enzyme this page leaves unnamed; place its name" =
      all(d$gene[d$selected] %in% named$gene))
  clear <- vapply(seq_len(nrow(place)), function(i)
    !any(abs(d$x - place$label_x[i]) < 3.4 & abs(d$y - place$label_y[i]) < 1.8), logical(1L))
  stopifnot("A gene name of Figure 6H sits on an enzyme" = all(clear))
  # Figure 3B's key, written as coloured words rather than a legend box, stacked in the empty upper
  # left. Side by side the three words are wider than the panel; stacked they need 3 lines of 7 pt
  # over about 8 units of the drawn square, and the corner they stand in is checked to be empty.
  key <- data.frame(label = c("Female-biased", "Male-biased", "BH q \u2265 0.05"),
    y = EPZ_BOUND - 1.5 - c(0, 2.8, 5.6),
    colour = unname(colours[c("female-biased", "male-biased", "not biased")]), stringsAsFactors = FALSE)
  key$x <- -EPZ_BOUND + 1.2
  stopifnot("An enzyme stands in the corner the colour key is written in" =
    !any(d$x < 2 & d$y > min(key$y) - 1.5))
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    # The identity line is the panel's question: an enzyme on it is zonated the same way in both
    # gonadal sexes. Dashed, so msp_reference_lines_on_top() carries it above the points.
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .23, colour = "grey36") +
    ggplot2::geom_point(ggplot2::aes(colour = bias), size = 1.05, stroke = 0) +
    ggplot2::geom_point(data = d[d$selected, ], shape = 21, size = 2.1, stroke = .3,
      colour = "black", fill = NA) +
    # msp_placed_labels() colours each name from a "category" column of the points, so the names
    # carry the same gonadal colour as their markers.
    msp_placed_labels(transform(d, category = bias), named, "gene", "x", "y", colours,
      gap = .4, size = 7, face = "italic") +
    ggplot2::geom_text(data = key, ggplot2::aes(x, y, label = label), inherit.aes = FALSE,
      colour = key$colour, hjust = 0, vjust = 1, size = 7, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-15, 15, 5), labels = msp_sparse_labels(c(-15, 0, 15))) +
    ggplot2::scale_y_continuous(breaks = seq(-15, 15, 5), labels = msp_sparse_labels(c(-15, 0, 15))) +
    ggplot2::coord_fixed(xlim = c(-1, 1) * EPZ_BOUND, ylim = c(-1, 1) * EPZ_BOUND, expand = FALSE) +
    ggplot2::labs(x = msp_axis_title("Female", "zonation bias (t-value)"),
      y = msp_axis_title("Male", "zonation bias (t-value)")) +
    msp_theme()
}

epz_write <- function(output) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  page <- epz_page()
  d <- epz_data()
  manuscript_panel_graphics(epz_panel(d), file.path(output, "Figure6H"),
    msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
  message(sprintf("%d enzymes; %d zonated at |t| > %.1f in at least one gonadal sex; %d selected by Figure 6 (%s)",
    nrow(d), sum(abs(d$x) > EPZ_THRESHOLD | abs(d$y) > EPZ_THRESHOLD), EPZ_THRESHOLD,
    sum(d$selected), paste(d$gene[d$selected], collapse = ", ")))
  invisible(file.path(output, "Figure6H.pdf"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  output <- if (length(args)) sub("^--output=", "", args[[1L]]) else "results/figure_panels/Figure6"
  epz_write(output)
}
