# Regression checks for the source joins and display-only transformations.
source("scripts/reports/render_saved_manuscript_panels.R")

index <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
sections <- stats::setNames(vapply(index$sections, `[[`, character(1L), "folder"),
  vapply(index$sections, `[[`, character(1L), "id"))
paths <- msp_file_paths(analysis_current(), sections)
io <- msp_readers()
expected <- unlist(saved_panel_groups, use.names = FALSE)
linked <- Filter(function(entry) identical(entry$producer, "saved_manuscript_panels"),
  c(index$entries, index$orphaned_panels))
stopifnot(length(expected) == 44L, !anyDuplicated(expected),
  all(names(saved_unplaced_panels) %in% expected),
  setequal(manuscript_panel_reference(setdiff(expected, names(saved_unplaced_panels))), unlist(lapply(linked, `[[`, "refs"))))

pca <- msp_lipids("1B", io, paths)$data
stopifnot(nrow(pca$points) == 43L, sum(pca$points$group == "Ovaries") == 21L,
  sum(pca$points$group == "Testes") == 22L, identical(round(pca$variance$percent, 2L), c(39.16, 15.69)))

# Figures 1B and 1C link at 100% in FCGL_Fig1.ai and keep figure_1.R's page in points. Figure 1D is
# drawn 1.085 x that page because the artwork holds it in a 183.36 x 534.89 pt frame; at its old
# 169 x 493 pt the link was 108.5% and the 9 pt x axis title printed at 9.765 pt, over the
# MSP_TEXT_PT ceiling. Shrink 1D back and the title leaves the 7-9 pt band again.
fig1 <- lapply(c("1B", "1C", "1D"), msp_lipids, io = io, paths = paths)
pages <- vapply(fig1, function(panel) floor(c(panel$width, panel$height) / 25.4 * 72), numeric(2L))
stopifnot(identical(pages, cbind(c(154, 147), c(197, 188), c(183, 535))))

lipids <- load_lipidomic_data(verbose = FALSE)
roster <- load_metadata(paths$overview, verbose = FALSE)
groups <- function(data, group, id) {
  stopifnot(sum(group == "XXT") > 1L, sum(group == "XXO") > 1L)
  rowMeans(data[, id[group == "XXT"], drop = FALSE]) - rowMeans(data[, id[group == "XXO"], drop = FALSE])
}
roster <- roster[roster$sample %in% colnames(lipids), ]
lipid_direction <- groups(lipids, roster$group, roster$sample)
s1c <- msp_lipids("S1D", io, paths)$data$points
stopifnot(all(abs(s1c$plot_effect - lipid_direction[s1c$ID]) < 1e-10), all(s1c$plot_effect == s1c$logFC))

rna <- load_rna_data(verbose = FALSE)
metadata <- load_metadata(paths$overview, paths$rna_meta, verbose = FALSE)
hep <- subset(metadata, cell_type == "Hepatocytes")
rna_direction <- groups(rna, hep$group, hep$sample)
s7b <- msp_expression("xx_testes_vs_ovaries_hepatocyte_genes", io, paths)$data$points
stopifnot(all(abs(s7b$plot_effect - rna_direction[s7b$ID]) < 1e-10), all(s7b$plot_effect == s7b$logFC))

# old Figures 2B-D are linked where the artwork was, so their pages keep its size in points. The PC1 axis of old 2B and
# old 2C stops at the drawn range and both axes of old 2D at the drawn caps; in_display_range marks what those cuts hide.
fig2 <- lapply(c("old_2B", "old_2C", "old_2D"), msp_expression, io = io, paths = paths)
pages <- vapply(fig2, function(panel) floor(c(panel$width, panel$height) / 25.4 * 72), numeric(2L))
stopifnot(identical(pages, cbind(c(156, 337), c(156, 337), c(197, 178))))
two_b <- fig2[[1L]]$data$PC1
# Figure 2B is the ridge half of old 2C on a page of its own: the same scores, with the sexes apart in hepatocytes only.
ridges <- msp_expression("2B", io, paths)
stopifnot(identical(ridges$data$PC1$PC1, two_b$PC1), identical(floor(c(ridges$width, ridges$height) / 25.4 * 72), c(137, 154)),
  with(ridges$data$separation, all(n_ovaries == 21L & n_testes == 22L) && identical(cell_type[wilcoxon_q < .05], "Hepatocytes")))
two_d <- fig2[[3L]]$data$points
stopifnot(identical(two_b$in_display_range, abs(two_b$PC1) <= 134.5), sum(!two_b$in_display_range) == 1L,
  identical(fig2[[2L]]$data$PC1$PC1, two_b$PC1), sum(!two_d$in_display_range) == 4L,
  setequal(two_d$ID[!two_d$in_display_range], c("Cyp2b9", "Cyp2b13", "Cyp2d9", "Mup20")),
  all(two_d$plot_x == pmax(-25, pmin(25, two_d$RNA))), all(two_d$plot_y == pmax(-10, pmin(10, two_d$reference))),
  all(two_d$in_display_range == (abs(two_d$RNA) <= 25)))

two_f <- msp_expression("2D", io, paths)$data$points
four_d <- msp_expression("xenium_sex_against_zonation", io, paths)$data$points
stopifnot(nrow(two_f) == 81L, nrow(four_d) == 81L, setequal(two_f$gene, four_d$gene),
  all(four_d$sex_logfc == -two_f$logfoldchanges[match(four_d$gene, two_f$gene)]))

s12a_panel <- msp_networks("S9A", io, paths)
s12a <- s12a_panel$data
stopifnot(nrow(s12a$nodes) == 98L, sum(s12a$nodes$type == "lipid") == 54L,
  sum(s12a$nodes$type == "TF") == 21L, nrow(s12a$edges) == 231L,
  !anyDuplicated(s12a$nodes[c("x", "y")]), all(is.finite(s12a$nodes$cytoscape_y)),
  all(s12a$edges$opacity[order(abs(s12a$edges$mor))] == sort(s12a$edges$opacity)))
# Nodes are twice as big, none on top of another, TFs with a border and genes without. The
# ellipses were 14.83 x 8.21 pt. At 368 pt high the panel leaves Figure S9 on one 297 mm sheet above S9B and S9C.
apart <- function(centre, size) abs(outer(centre, centre, `-`)) >= outer(size, size, `+`) / 2
ellipses <- subset(s12a$nodes, type != "lipid")
outline <- ifelse(ellipses$type == "TF", .9, 0)
clear <- with(s12a$nodes, apart(x, width) | apart(y, height))
stopifnot(all(clear[upper.tri(clear)]), identical(floor(c(s12a_panel$width, s12a_panel$height) / 25.4 * 72), c(510, 368)),
  all(abs(ellipses$width - outline - 2 * 2 * .103 * 72) < 1e-8), all(abs(ellipses$height - outline - 2 * 2 * .057 * 72) < 1e-8),
  identical(!is.na(s12a$nodes$border), s12a$nodes$type == "TF"))

# Figures 3A-C are linked at 100% where the artwork was, so their pages keep its size in points. Figure 3B
# carries the network of S9A with its title and the two connecting arrows, as that artwork draws it; the figure
# went back to that after a day on the network-only version, so the page is 199 pt wide.
fig3 <- lapply(c("3A", "3B", "3C"), msp_networks, io = io, paths = paths)
pages <- vapply(fig3, function(panel) floor(c(panel$width, panel$height) / 25.4 * 72), numeric(2L))
stopifnot(identical(pages, cbind(c(249, 192), c(199, 55), c(289, 148))))
network <- fig3[[2L]]$data
clear <- apart(network$nodes$x, network$nodes$width) | apart(network$nodes$y, network$nodes$height)
stopifnot(setequal(network$nodes$node, s12a$nodes$node), nrow(network$edges) == 231L, all(clear[upper.tri(clear)]),
  sum(network$nodes$position == "artwork") == 91L, nrow(fig3[[3L]]$data$edges) == 25L)

for (label in c("S9E", "S9C", "3F", "3G", "5F")) {
  panel <- msp_networks(label, io, paths)
  validation <- panel$data
  n <- switch(label, `S9E` = 210L, `S9C` = 210L, `3F` = 755L, `3G` = 755L, `5F` = 325L)
  # Figure S9E is the Cyp2c38 knockdown scatter, Figures 3F and 3G are the in vivo pair, female and male. The
  # Cyp2d9 scatter is Figure S9C, and the C22:0 ceramide chain panel is Figure 3J, not drawn here.
  if (label %in% c("S9E", "S9C")) stopifnot(all(validation$points$gene == c(`S9E` = "Cyp2c38", `S9C` = "Cyp2d9")[[label]]))
  stopifnot(nrow(validation$points) == n, !anyDuplicated(validation$points$lipid))
  if (label == "5F") stopifnot(validation$ULM$n_KD_background == 554L, all(validation$points$n_animals == 22L))
  # The two Figure 3 scatters are drawn at 170 x 218 pt and placed at
  # 100%, so their 7 and 8 pt are printed points. S9E keeps the 156 x 218 pt it had in the main figure. 5F is drawn at 200 x 199 pt, the height of the rows of Figure 5. S9C keeps the
  # 167 x 189 pt page it had on 18 December: supplementary figures never go through Illustrator.
  stopifnot(identical(floor(c(panel$width, panel$height) / 25.4 * 72),
    switch(label, `5F` = c(200, 199), `S9C` = c(167, 189), `S9E` = c(156, 218), c(170, 218))))
}
zone <- msp_zonation("old_4B", io, paths)$data$counts
stopifnot(zone$sex_biased == 4449L, zone$dual_bias == 2901L, zone$PC + zone$PP == zone$dual_bias,
  sum(msp_zonation("5B", io, paths)$data$points$n_genes) == 173L,
  nrow(msp_zonation("5C", io, paths)$data$species) == 1048L,
  nrow(msp_zonation("5D", io, paths)$data$pairs) == 24L,
  msp_zonation("S17B", io, paths)$data$selected$threshold == 4.4)

# Panels are PDF only; Figure 4E lost its SVG on 21 December 2026.
local({
  folder <- tempfile("panel_formats_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  plot <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2, label = c("one\nlabel", "single"))) +
    ggplot2::geom_text(ggplot2::aes(x, y, label = label)) + ggplot2::theme_void()
  for (name in c("Figure5D", "Figure5F")) manuscript_panel_graphics(plot, file.path(folder, name), 40, 40)
  stopifnot(setequal(list.files(folder), c("Figure5D.pdf", "Figure5F.pdf")))
})

args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
if (length(args)) {
  out <- args[1L]
  manifest <- io$csv(file.path(out, "panel_manifest.csv"))
  source <- io$csv(file.path(out, "panel_sources.csv"))
  inputs <- io$csv(file.path(out, "panel_inputs.csv"))
  hashes <- io$csv(file.path(out, "input_sha256.csv"))
  stopifnot(setequal(manifest$panel, expected), nrow(manifest) == length(expected) + sum(paste0("Figure", expected) %in% manuscript_svg_panels),
    setequal(source$panel, expected), setequal(inputs$panel, expected), setequal(inputs$path, hashes$path),
    all(file.exists(file.path(out, c(manifest$file, source$path)))), !anyDuplicated(manifest$file),
    all(expected %in% manifest$panel[manifest$format == "PDF"]),
    setequal(sprintf("Figure%s", manifest$panel[manifest$format != "PDF"]), intersect(paste0("Figure", expected), manuscript_svg_panels)),
    all(vapply(hashes$path, digest::digest, character(1L), algo = "sha256", file = TRUE, USE.NAMES = FALSE) == hashes$sha256))
}
cat("Saved manuscript panel source checks passed.\n")
