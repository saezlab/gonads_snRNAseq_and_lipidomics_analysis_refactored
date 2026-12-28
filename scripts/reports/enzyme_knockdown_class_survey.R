# enzyme_knockdown_class_survey: the knockdown effect on every measured lipid class, one row per siRNA arm.
#
#   Rscript scripts/reports/enzyme_knockdown_class_survey.R                 # to results/figure_panels/_candidates/
#   Rscript scripts/reports/enzyme_knockdown_class_survey.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. The breadth behind Figure 3F's specificity claim: each siRNA arm against all 739
# species of the eighteen lipid classes the knockdown lipidomics measured, so that "it moved its own
# set and left the rest where they were" can be read class by class rather than taken on trust.
# Figure 3F carries the tests; this page carries the survey they were run inside.
#
# WHERE IT CAME FROM. Main Figure 3F until the knockdown read-outs became one grid. Two things
# changed with the move. It is drawn from Table S15 rather than from the saved
# enzyme_knockdown_class_survey_points.csv, which holds four arms and not the Elovl3-ordered one, so the arm reported
# as an Elovl1 knockdown - the arm Figures 3D and 3E are built on -
# is on the page for the first time. And the page is taller than the 148 pt it had in the main
# figure, so the background cloud is drawn small again and the marked sets large: at one marker
# size the 2,000-odd background species and the marked ones no longer separated.
#
# COLOUR. A row is drawn in the gonadal colour of the gene it depletes, read from the same saved
# hepatocyte fit that colours Figures 3D to 3F, and the siRNA name in the strip is that coloured word. A
# set marked in a row whose own test it is not - the C16:0 N-acyl sphingolipids are marked in the
# Sgms1 row as well as the Cers6 row, because Sgms1 was prespecified to leave them alone - is drawn
# in a mid grey under the row's own set. An arm with no prespecified set says so in its strip.
#
# GEOMETRY. Class columns are proportional to the number of species they carry, raised to the power
# 0.55 with a floor, so a five-species class keeps a readable width against TG's 148; the jitter
# seed is fixed, so no point moves between runs.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/reports/cohort_panels_assay_reference.R")
source("scripts/reports/cohort_panels_assay_transcripts.R")
source("scripts/reports/figure3_knockdown_block_common.R")

EKCS_SPAN  <- 1000        # arbitrary units; the panel's x limits
EKCS_GAP   <- 10          # a constant gap between classes
EKCS_POW   <- 0.55        # sublinear, so MLCL keeps a readable floor against TG
EKCS_FLOOR <- 8           # species-equivalents: no class is thinner than this
EKCS_SEED  <- 1L          # fixed, so no point moves between runs
EKCS_BG_SIZE <- 0.38      # the background cloud
EKCS_FG_SIZE <- 1.5       # a species of a marked set
EKCS_NOTED <- "grey30"    # a set marked in a row that is not that set's own test
EKCS_MIN_MEDIAN <- 3L     # species a class needs before its median rule is drawn

ekcs_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))

# The strip beside a row: the arm as a coloured word, then the set or sets it was prespecified to
# move or to leave alone, with the rank-sum p of each.
ekcs_strip <- function(arm, colour, own) {
  head <- sprintf("<span style='color:%s'>*%s*</span> siRNA", colour, arm)
  if (!nrow(own)) return(paste0(head, "<br>no prespecified set"))
  paste(c(head, sprintf("%s, *p* = %s%s", own$set, ekcs_p(own$p_ranksum),
                        ifelse(own$prespecified, "", "*"))), collapse = "<br>")
}

ekcs_panel <- function(width_pt = 577, height_pt = 300) {
  arms <- fkb_arms()
  effects <- fkb_effects()
  pre <- fkb_tests()
  classes <- attr(effects, "drawn_classes")
  colour_of <- stats::setNames(arms$colour, as.character(arms$reported))

  ## A row marks only the sets it was prespecified about, and nothing else: a set belonging to
  ## another arm's test is background here, as it is in that arm's own row. Where an arm was
  ## prespecified about two sets - Sgms1, which was to move the sphingomyelins and to leave the
  ## C16:0 N-acyl sphingolipids alone - the one it moved carries the row's colour and the other is
  ## drawn in a mid grey beneath it. Which is which is read from the tests rather than typed: the
  ## row's colour goes to its smallest rank-sum p.
  sets <- unname(FKB_SET_SHORT)
  own_cells <- unique(pre[pre$own, c("reported", "set", "p_ranksum")])
  own_cells <- own_cells[order(own_cells$reported, own_cells$p_ranksum), ]
  own_cells$headline <- !duplicated(own_cells$reported)
  effects$mark <- "Other"
  for (s in sets) {
    members <- effects[[s]]
    cell <- match(paste(effects$reported, s), paste(own_cells$reported, own_cells$set))
    mine <- members & !is.na(cell)
    effects$mark[mine] <- ifelse(own_cells$headline[cell[mine]],
                                 paste0("own:", as.character(effects$reported)[mine]), "noted")
  }
  ink <- c(stats::setNames(unname(colour_of), paste0("own:", names(colour_of))),
           noted = EKCS_NOTED, Other = FKB_BG)
  stopifnot("the class survey marks a species it cannot colour" = all(effects$mark %in% names(ink)),
            "the class survey would draw a colour outside the gonadal palette and its greys" =
              all(ink %in% c(FKB_FEMALE, FKB_MALE, FKB_GREY, EKCS_NOTED, FKB_BG)))
  effects$ink <- unname(ink[effects$mark])

  ## Class columns, proportional to the species they carry.
  n_class <- as.integer(table(effects$lipid_class[effects$reported == levels(effects$reported)[1L]]))
  names(n_class) <- classes
  stopifnot("the class survey has lost a class" = length(n_class) == 18L,
            "a class of the survey is empty in some arm" =
              all(table(effects$lipid_class, effects$reported) > 0))
  width_u <- pmax(n_class, EKCS_FLOOR)^EKCS_POW
  width_u <- width_u / sum(width_u) * (EKCS_SPAN - length(n_class) * EKCS_GAP)
  centre_u <- cumsum(width_u + EKCS_GAP) - width_u / 2 - EKCS_GAP / 2
  stopifnot("a class column of the survey has no width" = min(width_u) > 0,
            "the class columns of the survey run past the panel" =
              max(centre_u + width_u / 2) < EKCS_SPAN)
  effects$x <- centre_u[as.character(effects$lipid_class)] +
    withr::with_seed(EKCS_SEED, stats::runif(nrow(effects), -.45, .45)) *
      width_u[as.character(effects$lipid_class)]

  foreground <- effects[effects$mark != "Other", ]
  ## the borrowed set goes down first, so a row's own set is never hidden under it
  foreground <- foreground[order(foreground$mark != "noted"), ]

  ## Median rules: a thin grey one for the rest of a class, a thick coloured one for the part of it
  ## that is in a marked set. Descriptive, and not the test, whose reference set differs by row.
  med <- stats::aggregate(t ~ reported + lipid_class + mark, effects,
                          function(v) c(m = stats::median(v), n = length(v)))
  med <- data.frame(med[c("reported", "lipid_class", "mark")], m = med$t[, "m"], n = med$t[, "n"])
  hit <- unique(paste(foreground$reported, foreground$lipid_class))
  med <- med[paste(med$reported, med$lipid_class) %in% hit & med$n >= EKCS_MIN_MEDIAN, ]
  med <- med[order(med$mark != "noted"), ]
  med$ink <- unname(ink[med$mark])
  med$x0 <- centre_u[as.character(med$lipid_class)] - .42 * width_u[as.character(med$lipid_class)]
  med$x1 <- centre_u[as.character(med$lipid_class)] + .42 * width_u[as.character(med$lipid_class)]

  strips <- vapply(seq_len(nrow(arms)), function(i) {
    arm <- as.character(arms$reported[i])
    own <- pre[pre$own & as.character(pre$reported) == arm, ]
    ekcs_strip(arm, arms$colour[i], own[order(match(own$set, sets)), ])
  }, "")
  names(strips) <- as.character(arms$reported)

  plot <- ggplot2::ggplot(effects, ggplot2::aes(x, t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey50") +
    ggplot2::geom_point(data = effects[effects$mark == "Other", ], colour = FKB_BG, shape = 16,
                        size = EKCS_BG_SIZE, stroke = 0) +
    ggplot2::geom_segment(data = med[med$mark == "Other", ], inherit.aes = FALSE,
      ggplot2::aes(x = x0, xend = x1, y = m, yend = m), colour = "grey55",
      linewidth = msp_pt_to_linewidth(.55)) +
    ggplot2::geom_segment(data = med[med$mark != "Other", ], inherit.aes = FALSE,
      ggplot2::aes(x = x0, xend = x1, y = m, yend = m, colour = ink),
      linewidth = msp_pt_to_linewidth(1.3)) +
    ggplot2::geom_point(data = foreground, ggplot2::aes(colour = ink), shape = 16,
                        size = EKCS_FG_SIZE, stroke = 0) +
    ggplot2::facet_grid(reported ~ ., labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(0, EKCS_SPAN), breaks = unname(centre_u),
                                labels = classes, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(labels = msp_minus) +
    ggplot2::labs(x = NULL, y = "**Knockdown** effect (t, siRNA \u2212 Neg2)") +
    msp_theme(8) + msp_markdown_titles("y") +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text.y = ggtext::element_markdown(size = 7, angle = 0, hjust = 0, halign = 0,
        lineheight = 1.2, margin = ggplot2::margin(0, 0, 0, 1.6, "mm")),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.ticks.length.x = grid::unit(1.2, "pt"),
      panel.spacing.y = grid::unit(2.0, "mm"))

  cat(sprintf("enzyme_knockdown_class_survey: %d arms x %d classes, %d species, %d markers; %d in a marked set\n",
    nlevels(effects$reported), length(classes), attr(effects, "species"), nrow(effects),
    nrow(foreground)))
  cat(sprintf("enzyme_knockdown_class_survey widest %s %.0f units (%d species), narrowest %s %.0f units (%d species)\n",
    classes[which.max(width_u)], max(width_u), max(n_class),
    classes[which.min(width_u)], min(width_u), min(n_class)))
  list(plot = plot, width = width_pt, height = height_pt)
}

## ---- run --------------------------------------------------------------------

ekcs_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args, "results/figure_panels/_candidates")
  panel <- ekcs_panel()
  fkb_save(panel$plot, output, "enzyme_knockdown_class_survey", panel$width, panel$height)
  invisible(panel)
}

if (sys.nframe() == 0L) ekcs_run()
