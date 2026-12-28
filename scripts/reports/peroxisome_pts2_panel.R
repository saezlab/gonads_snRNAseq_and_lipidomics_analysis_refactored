### Figure S2E: peroxisomal PTS2 import, the mechanism the ether/diacyl split points at ###
#
# Added 27 December 2026. Figure S2B shows that ether-linked species do not follow the
# diacyl species: 6 of 52 ether species rise after menopause against 69 of 96 diacyl
# species. An ether bond is made in the peroxisome, by AGPS, and AGPS reaches the
# peroxisome only through the PTS2 import receptor PEX7. If ovarian function sets the
# ether/diacyl balance, PEX7 is where to look. This panel is that look, and it exists so
# that the "potentially because ..." clause of the menopause sentence is licensed by a
# drawn result rather than by an assertion.
#
#   S2E  Hepatocyte expression of Pex7, Agps and Gnpat - the PTS2 branch of ether-lipid
#        synthesis - and of Pex5, the PTS1 receptor, across the CSB177 gonadectomy and
#        hormone add-back cohort. One row per gene, one point per contrast.
#
# The argument, in the order the rows are drawn:
#   - Pex7 is female-biased in sham hepatocytes (-0.370, p = 0.006; male minus female).
#   - Its four oestrogen-related arms all move the way that bias predicts: ovariectomy
#     lowers it, orchidectomy raises it, and oestradiol add-back raises it in both sexes.
#     None of them is individually significant; the sign test over the four is p = 0.0625.
#   - Agps, the ether-bond enzyme PEX7 imports, carries the same baseline bias (-0.218).
#   - Pex5, the PTS1 receptor, runs the OTHER way (+0.244, p = 0.025). That is the point of
#     including it: a general change in peroxisome abundance would move both receptors
#     together, and it does not.
#
# What this panel does NOT claim: that any hormone arm is significant. Not one is, before
# or after correction (lowest Benjamini-Hochberg q over the four hormone arms drawn here is
# 0.55, Gnpat under oestradiol in males). The legend says "direction", never "effect", and
# nothing on the panel is starred or bolded. James, 27 December 2026: "it's ok if it's not
# significant, we can show the pvalue and use conservative language like 'direction'".
#
# Nothing is refitted. Every value drawn is read from the saved fit:
#   TableS10a_hormone_replacement_hepatocyte_genes.csv
# which Workflow 19 --cohort=gdx writes, and which carries `fit` and `n_mice` on every row.
# Rule B puts the three vehicle-only contrasts (sham_sex, f_gdx_vs_sham, m_gdx_vs_sham) in
# the 22-mouse vehicle fit and the four hormone contrasts in the 38-mouse fit; the two are
# never pooled, and the panel asserts that each contrast still comes from its own fit.
#
# Run from the repository root:
#   Rscript scripts/reports/peroxisome_pts2_panel.R
#
# Writes results/figure_panels/FigureS2/FigureS2E.pdf and the plotted values as
# results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/figure_script_source_data/
# FigureS2E_pts2_contrasts.csv.

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
stopifnot("Run this script from the repository root" =
  file.exists("scripts/reports/manuscript_panel_io.R"))
source("scripts/reports/manuscript_panel_io.R")

PTS2_TABLE <- file.path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression",
  "supplementary_tables/TableS10a_hormone_replacement_hepatocyte_genes.csv")
PTS2_PANEL_DIR <- "results/figure_panels/FigureS2"
PTS2_SOURCE_DIR <- file.path("results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis",
  "figure_script_source_data")

PTS2_FEMALE <- "#e54141"
PTS2_MALE <- "#4173d8"

# The rows, in the order the argument is made: the receptor, its cargo, the cargo's partner
# in the ether step, and the PTS1 control last, where its opposite sign reads as the answer
# to "is this just peroxisome abundance?".
PTS2_GENES <- c("Pex7", "Agps", "Gnpat", "Pex5")
PTS2_ROW_LABELS <- c(
  Pex7 = "***Pex7***, the PTS2 import receptor",
  Agps = "***Agps***, the ether-bond enzyme PEX7 imports",
  Gnpat = "***Gnpat***, its partner in the ether-lipid step",
  Pex5 = "***Pex5***, the PTS1 import receptor (control)")

# The columns. sham_sex is male minus female, confirmed against Cyp2b9 (-8.698, female-biased)
# and Cyp2d9 (+4.106, male-biased) in the same fit; every other contrast is treatment minus
# its own control. The sex a contrast was measured in carries the colour.
PTS2_CONTRASTS <- c(sham_sex = "Sham\n\u2642 \u2212 \u2640",
  f_gdx_vs_sham = "GDX\n\u2640", m_gdx_vs_sham = "GDX\n\u2642",
  f_e2_vs_veh = "E2\n\u2640", m_e2_vs_veh = "E2\n\u2642",
  f_testo_vs_veh = "T\n\u2640", m_testo_vs_veh = "T\n\u2642")
PTS2_VEHICLE_CONTRASTS <- c("sham_sex", "f_gdx_vs_sham", "m_gdx_vs_sham")
# The four arms in which oestrogen is added or ovarian oestrogen removed. The sign test of
# the legend runs over exactly these; the two testosterone arms are not among them.
PTS2_OESTROGEN_ARMS <- c("f_gdx_vs_sham", "m_gdx_vs_sham", "f_e2_vs_veh", "m_e2_vs_veh")
# The direction each oestrogen arm takes if Pex7 follows ovarian function: ovariectomy down,
# orchidectomy up, oestradiol add-back up in either sex.
PTS2_OESTROGEN_EXPECTED <- c(f_gdx_vs_sham = -1, m_gdx_vs_sham = 1, f_e2_vs_veh = 1, m_e2_vs_veh = 1)

# The values the panel is built to draw, asserted to +-0.005 so that a refit which moved them
# fails here instead of redrawing the argument silently.
PTS2_EXPECTED_LOGFC <- c(
  "Pex7|sham_sex" = -0.370, "Pex7|f_gdx_vs_sham" = -0.214, "Pex7|m_gdx_vs_sham" = 0.205,
  "Pex7|f_e2_vs_veh" = 0.198, "Pex7|m_e2_vs_veh" = 0.186,
  "Pex7|f_testo_vs_veh" = 0.073, "Pex7|m_testo_vs_veh" = 0.011,
  "Agps|sham_sex" = -0.218, "Gnpat|sham_sex" = -0.241, "Gnpat|m_e2_vs_veh" = 0.331,
  "Pex5|sham_sex" = 0.244)
PTS2_EXPECTED_P <- c("Pex7|sham_sex" = 0.006, "Agps|sham_sex" = 0.018,
  "Gnpat|sham_sex" = 0.069, "Gnpat|m_e2_vs_veh" = 0.024, "Pex5|sham_sex" = 0.025)

# Axis room. Points sit between -0.37 and +0.34; the p values are set in a row above them, so
# the axis is opened to leave that row its own paper rather than letting it land on a point.
PTS2_Y_LIMITS <- c(-0.52, 0.62)
PTS2_P_ROW <- 0.50

pts2_contrast_table <- function(path = PTS2_TABLE) {
  all_rows <- utils::read.csv(path, check.names = FALSE)
  msp_require(all_rows, c("contrast", "fit", "n_mice", "gene", "logFC", "t", "P.Value", "adj.P.Val"))
  rows <- all_rows[all_rows$gene %in% PTS2_GENES & all_rows$contrast %in% names(PTS2_CONTRASTS), ]
  rows$gene <- factor(rows$gene, levels = PTS2_GENES)
  rows$contrast <- factor(rows$contrast, levels = names(PTS2_CONTRASTS))
  rows <- rows[order(rows$gene, rows$contrast), ]
  rows$key <- paste(rows$gene, rows$contrast, sep = "|")
  rows$sex <- ifelse(rows$contrast == "sham_sex", "both",
    ifelse(startsWith(as.character(rows$contrast), "f_"), "female", "male"))

  # The orientation of sham_sex, checked rather than trusted: the panel's whole reading of
  # Pex7 as female-biased turns on male minus female.
  orientation <- all_rows[all_rows$contrast == "sham_sex" & all_rows$gene %in% c("Cyp2b9", "Cyp2d9"), ]
  stopifnot(
    "Figure S2E no longer finds all four genes in all seven contrasts of Table S10a" =
      nrow(rows) == length(PTS2_GENES) * length(PTS2_CONTRASTS) && !anyDuplicated(rows$key),
    "Figure S2E's sham_sex contrast is no longer male minus female" =
      nrow(orientation) == 2L &&
      orientation$logFC[orientation$gene == "Cyp2b9"] < -8 &&
      orientation$logFC[orientation$gene == "Cyp2d9"] > 4,
    "Figure S2E no longer reads each contrast from the fit rule A or rule B puts it in" =
      all(rows$fit[rows$contrast %in% PTS2_VEHICLE_CONTRASTS] == "vehicle_22") &&
      all(rows$fit[!rows$contrast %in% PTS2_VEHICLE_CONTRASTS] == "hormone_38"),
    "Figure S2E is no longer drawn on 22 vehicle and 38 hormone mice" =
      all(rows$n_mice[rows$fit == "vehicle_22"] == 22L) &&
      all(rows$n_mice[rows$fit == "hormone_38"] == 38L),
    "A value Figure S2E was built to draw has moved" =
      max(abs(rows$logFC[match(names(PTS2_EXPECTED_LOGFC), rows$key)] - PTS2_EXPECTED_LOGFC)) < .005,
    "A p value Figure S2E prints has moved" =
      max(abs(rows$P.Value[match(names(PTS2_EXPECTED_P), rows$key)] - PTS2_EXPECTED_P)) < .0015,
    # The panel's argument: the PTS1 receptor runs the other way from the PTS2 receptor, so
    # the baseline bias is not peroxisome abundance.
    "Figure S2E's PTS1 control no longer runs opposite to the PTS2 receptor at baseline" =
      sign(rows$logFC[rows$key == "Pex5|sham_sex"]) ==
        -sign(rows$logFC[rows$key == "Pex7|sham_sex"]),
    "Figure S2E's PTS2 branch is no longer female-biased at baseline" =
      all(rows$logFC[rows$contrast == "sham_sex" & rows$gene %in% c("Pex7", "Agps", "Gnpat")] < 0),
    # Nothing here survives correction, and the legend says so. If that ever changed the
    # legend would be wrong, so the build stops rather than let it go unnoticed.
    "A hormone arm of Figure S2E has become significant and the legend no longer describes it" =
      all(rows$adj.P.Val[!rows$contrast %in% PTS2_VEHICLE_CONTRASTS] > .5),
    "A point of Figure S2E is outside its axis" =
      max(abs(rows$logFC)) < abs(PTS2_Y_LIMITS[1L]))

  # The sign test quoted in the legend: four oestrogen-related arms of Pex7, each scored
  # against the direction the baseline bias predicts, one-sided binomial.
  pex7 <- rows[rows$gene == "Pex7", ]
  agree <- sign(pex7$logFC[match(PTS2_OESTROGEN_ARMS, pex7$contrast)]) ==
    PTS2_OESTROGEN_EXPECTED[PTS2_OESTROGEN_ARMS]
  sign_p <- stats::binom.test(sum(agree), length(agree), .5, alternative = "greater")$p.value
  stopifnot(
    "Figure S2E's oestrogen arms of Pex7 no longer all move in the predicted direction" = all(agree),
    "Figure S2E's sign test over the four oestrogen arms is no longer p = 0.0625" =
      abs(sign_p - .0625) < 1e-9)

  message("Figure S2E: ", nrow(rows), " contrasts over ", length(PTS2_GENES), " genes; ",
    "Pex7 sham sex ", sprintf("%.3f (p = %.3f)", pex7$logFC[pex7$contrast == "sham_sex"],
      pex7$P.Value[pex7$contrast == "sham_sex"]), ", Pex5 sham sex ",
    sprintf("%.3f (p = %.3f)", rows$logFC[rows$key == "Pex5|sham_sex"],
      rows$P.Value[rows$key == "Pex5|sham_sex"]), "; four oestrogen arms of Pex7 all in the ",
    "predicted direction, sign test p = ", format(sign_p), "; lowest hormone-arm BH q ",
    sprintf("%.2f", min(rows$adj.P.Val[!rows$contrast %in% PTS2_VEHICLE_CONTRASTS])), ".")
  rows$sign_test_p <- sign_p
  rows
}

pts2_panel <- function(rows) {
  rows$row <- factor(PTS2_ROW_LABELS[as.character(rows$gene)], levels = unname(PTS2_ROW_LABELS))
  rows$p_label <- msp_p_plotmath(rows$P.Value)
  colours <- c(both = "black", female = PTS2_FEMALE, male = PTS2_MALE)
  key <- paste(sprintf("<span style='color:%s'>%s</span>", c(PTS2_FEMALE, PTS2_MALE),
    c("female", "male")), collapse = " \u00b7 ")

  ggplot2::ggplot(rows, ggplot2::aes(contrast, logFC, colour = sex)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey32",
      linewidth = msp_pt_to_linewidth(.2)) +
    # The baseline sex difference is a different comparison from the seven-group intervention
    # arms beside it, and is the only one that is significant, so it is fenced off rather than
    # read as the first of a series.
    ggplot2::geom_vline(xintercept = 1.5, linetype = "dashed", colour = "grey32",
      linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::geom_point(size = 1.3, stroke = 0) +
    ggplot2::geom_text(ggplot2::aes(y = PTS2_P_ROW, label = p_label), parse = TRUE,
      size = 6.2 / ggplot2::.pt, colour = "grey15", family = manuscript_panel_font, vjust = .5) +
    ggplot2::facet_wrap(~row, ncol = 1) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_discrete(labels = PTS2_CONTRASTS) +
    ggplot2::scale_y_continuous(limits = PTS2_Y_LIMITS, breaks = c(-.4, -.2, 0, .2, .4),
      labels = msp_sparse_labels(c(-.4, 0, .4)), expand = ggplot2::expansion(0)) +
    ggplot2::labs(y = msp_axis_title("Hepatocyte", "expression (log2)", TRUE),
      x = paste0(msp_axis_title("Gonadectomy", "and hormone add-back, CSB177", TRUE),
        "<br>", key)) +
    msp_theme(7) + msp_markdown_titles(c("x", "y")) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 6.2, lineheight = .95),
      axis.text.y = ggplot2::element_text(size = 6.2),
      strip.background = ggplot2::element_blank(), strip.clip = "off",
      strip.text = ggtext::element_markdown(size = 7, hjust = 0,
        margin = ggplot2::margin(0, 0, .6, 0, "mm")),
      panel.spacing.y = grid::unit(1.6, "mm"),
      plot.margin = ggplot2::margin(1.6, 2, 1.6, 2, "mm"))
}

if (sys.nframe() == 0L) {
  rows <- pts2_contrast_table()
  dir.create(PTS2_PANEL_DIR, recursive = TRUE, showWarnings = FALSE)
  dir.create(PTS2_SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(rows[, c("gene", "contrast", "sex", "fit", "n_mice", "logFC", "t",
    "P.Value", "adj.P.Val", "sign_test_p")],
    file.path(PTS2_SOURCE_DIR, "FigureS2E_pts2_contrasts.csv"), row.names = FALSE)
  # 96 mm wide so the panel shares the bottom row of the assembled Figure S2 with S2D (101 mm)
  # inside the assembler's 197.9 mm of panel, at 100% scale: every type size here is as drawn.
  manuscript_panel_graphics(pts2_panel(rows), file.path(PTS2_PANEL_DIR, "FigureS2E"), 96, 104)
  message("Wrote ", file.path(PTS2_PANEL_DIR, "FigureS2E.pdf"), ".")
}
