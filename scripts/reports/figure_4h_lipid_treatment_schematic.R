# Figure 3H: the lipid-treatment design, from hepatocyte isolation to its two read-outs. It uses
# the pictures, the applied-lipid icon and the well counts of hepatocyte_perturbation_design_schematic.R, which
# drew the same experiment as the right-hand arm of the old Figure 3D until the reorder of
# 30 December 2026 gave the lipid treatment a cartoon of its own and dropped the siRNA arm.
#
# James set its parts on 30 December 2026: no arrow between the lipids and the cells ("H: drop the
# arrow between the lipids and the hepatocytes"), one branching arrow with "48 h" beside it down to
# the two instruments, the applied lipids on either side of the hepatocytes, and the whole drawing
# smaller than the first attempt. Old Figure 3D shows the siRNA round in the same format, so the column
# itself is fig3d_flow_panel() in that script and only the lipids are placed here.
fig4h_source <- if (exists("FIG4H_SOURCE")) FIG4H_SOURCE else "scripts/reports/hepatocyte_perturbation_design_schematic.R"
source(fig4h_source)

fig4h_lipid_panel <- function(numbers) {
  # One applied lipid on either side of the hepatocytes.
  lipids <- data.frame(x = FIG3D_FLOW_X + c(-23, 19.5), y = c(54, 54), turn = c(-1, 1))
  fig3d_flow_panel("lipid treatment", "48 h",
    unlist(lapply(1:2, function(i) fig3d_lipid_layers(lipids[i, ])), recursive = FALSE), numbers)
}

## ---- run --------------------------------------------------------------------

fig4h_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_4h_lipid_treatment_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- fig4h_lipid_panel(fig3d_numbers())
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3H"), panel$width, panel$height,
    panel$bg)
  message(sprintf("Figure3H  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height,
    FIG3D_FLOW_PAGE[3L], FIG3D_FLOW_PAGE[4L]))
  invisible(panel)
}

if (sys.nframe() == 0L) fig4h_run()
