# Figure S7G: the lipid-enzyme panel's sex bias in the mouse and the human liver proteome.
#
#   Rscript scripts/reports/human_proteome_panel.R [--output=DIR] [--source-data=DIR]
#
# Laid out as Figure 1J: one row per enzyme group, one point per enzyme, one column per
# comparison. Nothing is fitted here: every value is read from the source tables written by
# scripts/workflows/54_human_liver_proteome.R. A row is tinted where its group score passes
# q <= 0.10 within the column, the cut-off of Figure 1J. Old Figure 2D draws the mouse proteome alone
# (scripts/reports/mouse_proteome_panels.R). The human column is also drawn on a page of its own, which is in no figure.
args <- commandArgs(TRUE)
opt <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[1L]) else default
}
setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
SRC <- opt("source-data", paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/",
                                 "enzyme_panel/source_data"))
OUT <- opt("output", "results/figure_panels")
Q <- .10
LIMIT <- 10     # as Figure S7F: an enzyme beyond +/-10 t is drawn on the limit
PALETTE <- c(negative = unname(GONADAL_COLORS[["Ovaries"]]), positive = unname(GONADAL_COLORS[["Testes"]]),
             older = "#8c1c1c")   # Figure 1J's darker red: older women are not male

d <- utils::read.csv(file.path(SRC, "FigureS7G_human_proteome_points.csv"))
tests <- utils::read.csv(file.path(SRC, "FigureS7G_human_proteome_group_tests.csv"))
# The sex symbols of the headings are drawn below, in the gaps left for them here, in the colour of their points.
columns <- c(mouse = "Mouse\n ", human_sex = "Human\n ")
stopifnot("Figure S7G lists an enzyme twice" = !anyDuplicated(d$human),
          "Figure S7G has lost a column of tests" = all(names(columns) %in% tests$contrast))
n <- table(d$group)
rows <- names(sort(tapply(d$human_sex_t, d$group, mean), decreasing = TRUE))   # most male-biased at the foot
long <- do.call(rbind, Map(function(k, v) data.frame(contrast = factor(k, names(columns)),
  group = factor(d$group, rows), t = d[[v]]), names(columns), c("mouse_t", "human_sex_t")))
long <- long[!is.na(long$t), ]
cat(sprintf("S7G: %d enzymes, %d in the age column, %d drawn on the +/-%g limit\n", nrow(d),
            sum(!is.na(d$human_women_age_t)), sum(abs(long$t) > LIMIT), LIMIT))
stopifnot("too many enzymes of Figure S7G are held at its axis limit" = mean(abs(long$t) > LIMIT) < .05)
long$t <- pmax(pmin(long$t, LIMIT), -LIMIT)
long$side <- ifelse(long$t < 0, "negative", ifelse(long$contrast == "human_women_age", "older", "positive"))

tint <- function(colour) grDevices::colorRampPalette(c("white", colour))(100L)[16L]
hit <- tests[tests$q <= Q & tests$contrast %in% names(columns), ]
hit$fill <- vapply(ifelse(hit$score < 0, "negative", ifelse(hit$contrast == "human_women_age", "older",
  "positive")), function(s) tint(PALETTE[[s]]), "")
hit$y <- match(hit$group, rows); hit$contrast <- factor(hit$contrast, names(columns))
short <- c("Head group and backbone" = "Head group/backbone", "Storage and mobilisation" = "Storage/mobilisation",
           "Sphingoid base and N-acyl length" = "Sphingoid base/N-acyl")
label <- function(x) sprintf("%s (%d)", ifelse(x %in% names(short), short[x], x), n[x])
frame <- data.frame(contrast = factor(rep(names(columns), each = 2L), names(columns)),
                    t = c(-LIMIT, LIMIT, -4.6, 4.6), group = factor(rows[1L], rows))
# Figure 1F's symbols and line weight at .72 of its size, so that they stand on the second line of a heading.
symbol <- function(contrast, sex, x_pt) {
  drawn <- msp_sex_symbol(sex, grid::unit(.5, "npc") + grid::unit(x_pt, "bigpts"),
    grid::unit(1, "npc") + grid::unit(if (sex == "female") 9.2 else 6.2, "bigpts"),
    PALETTE[[if (sex == "female") "negative" else "positive"]], size = .72)
  drawn$data <- data.frame(contrast = factor(contrast, names(columns)))
  drawn
}
draw <- function(keep, stem, height_pt) {
  part <- function(x) { x <- x[x$contrast %in% keep, , drop = FALSE]; x$contrast <- droplevels(x$contrast); x }
  panel <- ggplot(part(long), aes(t, group)) + geom_blank(data = part(frame)) +
    geom_rect(data = part(hit), aes(xmin = -Inf, xmax = Inf, ymin = y - .5, ymax = y + .5), fill = part(hit)$fill,
              inherit.aes = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    geom_point(aes(colour = side), alpha = .85, size = 1.1, stroke = 0,
               position = position_jitter(height = .24, width = 0, seed = 1)) +
    facet_wrap(~contrast, ncol = 1L, scales = "free_x", strip.position = "top",
               labeller = as_labeller(columns)) +
    scale_colour_manual(values = PALETTE, guide = "none") +
    scale_x_continuous(breaks = function(x) if (diff(range(x)) > 15) seq(-10, 10, 10) else seq(-4, 4, 4),
                       labels = msp_minus) +
    scale_y_discrete(limits = rows, labels = label) +
    labs(x = "Enzyme t-statistic", y = NULL) + msp_theme(9) +
    theme(axis.text = element_text(size = 7), strip.background = element_blank(), strip.clip = "off",
          strip.text = element_text(size = 7.5, lineheight = .95), panel.spacing.y = grid::unit(2.2, "mm"), strip.text.x = element_text(hjust = .5, face = "bold", lineheight = .95))
  panel <- panel + coord_cartesian(clip = "off") +
    lapply(keep, function(k) list(symbol(k, "male", -5.6), symbol(k, "female", 5.6)))
  manuscript_panel_graphics(panel, file.path(OUT, stem), 203 * 25.4 / 72, height_pt * 25.4 / 72)
}
for (d in file.path(OUT, c("FigureS7", "orphaned_panels"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
draw(names(columns), "FigureS7/FigureS7G", 330)
draw("human_sex", "orphaned_panels/old_Figure3H_human", 180)
