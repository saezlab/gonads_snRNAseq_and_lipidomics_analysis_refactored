# Figure 4H: the lipid-treatment design, from hepatocyte isolation to its two read-outs. It uses
# the pictures, the applied-lipid icon and the well counts of hepatocyte_perturbation_design_schematic.R, which
# drew the same experiment as the right-hand arm of the old Figure 4D until the reorder of
# 30 December 2026 gave the lipid treatment a cartoon of its own and dropped the siRNA arm.
#
# James set its parts on 30 December 2026: no arrow between the lipids and the cells ("H: drop the
# arrow between the lipids and the hepatocytes"), one branching arrow with "48 h" beside it down to
# the two instruments, the applied lipids on either side of the hepatocytes, and the whole drawing
# smaller than the first attempt. The page is 4 pt wider than the drawing to the left of x = 0 so
# that "lipidomics" is not cut off at the page edge, and the drawing is otherwise placed in
# absolute page points, like every other artboard panel.
fig4h_source <- if (exists("FIG4H_SOURCE")) FIG4H_SOURCE else "scripts/reports/hepatocyte_perturbation_design_schematic.R"
source(fig4h_source)

FIG4H_PAGE <- c(-4, 0, 68, 110)
FIG4H_TEXT_PT <- 6
FIG4H_X <- 30
fig4h_lipid_panel <- function(numbers) {
  picture <- FIG3D_PICTURES
  picture$x <- c(12.4, 31.2, 17.9, 25.0, 30.4, 8.0, 40.4)
  picture$y <- c(16.5, 18.0, 50.6, 55.8, 50.2, 95.5, 95.0)
  picture$width <- c(15.7, 12.9, 11.4, 11.4, 11.4, 14.8, 11.6)
  picture$height <- c(12.07, 10.26, 11.17, 11.17, 11.17, 10.92, 11.89)
  text <- data.frame(label = c("1\u02da hepatocyte", "isolation", "lipid treatment", "lipidomics", "RNA-seq"),
    centre = c(rep(FIG4H_X, 3L), 13.5, 48), baseline = c(6, 13.3, 46.5, 92.5, 92.5))
  width <- vapply(text$label, msp_width_pt, numeric(1L), size = FIG4H_TEXT_PT)
  stopifnot("Figure 4H's text runs past its page" =
    all(text$centre - width / 2 >= 0 & text$centre + width / 2 <= FIG4H_PAGE[3L]))
  # One applied lipid on either side of the hepatocytes.
  lipids <- data.frame(x = FIG4H_X + c(-23, 19.5), y = c(54, 54), turn = c(-1, 1))
  layers <- c(lapply(seq_len(nrow(picture)), function(i) msp_picture_pt(file.path("support/artwork/instruments",
      picture$file[i]), picture$x[i], picture$y[i], picture$width[i], picture$height[i])),
    unlist(lapply(1:2, function(i) fig3d_lipid_layers(lipids[i, ])), recursive = FALSE),
    msp_arrow_pt(c(FIG4H_X, FIG4H_X, FIG4H_X), c(31.5, 77, 77), c(FIG4H_X, 17, 44),
      c(39, 85, 85), FIG3D_ARROW_PT, FIG3D_HEAD_PT),
    # One arrow that branches to the two read-outs, with the length of the treatment beside its stem.
    list(msp_line_pt(FIG4H_X, 69, FIG4H_X, 77, FIG3D_ARROW_PT),
      msp_text_pt(FIG4H_X + 3, 75.3, "48 h", FIG4H_TEXT_PT, hjust = 0),
      msp_text_pt(text$centre - width / 2, text$baseline, text$label, FIG4H_TEXT_PT, hjust = 0)))
  msp_artboard_panel(unname(layers), list(numbers = as.data.frame(numbers)), FIG4H_PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fig4h_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_4h_lipid_treatment_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure4"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- fig4h_lipid_panel(fig3d_numbers())
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure4H"), panel$width, panel$height,
    panel$bg)
  message(sprintf("Figure4H  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height,
    FIG4H_PAGE[3L] - FIG4H_PAGE[1L], FIG4H_PAGE[4L] - FIG4H_PAGE[2L]))
  invisible(panel)
}

if (sys.nframe() == 0L) fig4h_run()
