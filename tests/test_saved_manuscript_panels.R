# Regression checks for the source joins and display-only transformations.
source("scripts/reports/render_saved_manuscript_panels.R")

index <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
sections <- stats::setNames(vapply(index$sections, `[[`, character(1L), "folder"),
  vapply(index$sections, `[[`, character(1L), "id"))
paths <- msp_file_paths(analysis_current(), sections)
io <- msp_readers()
expected <- unlist(saved_panel_groups, use.names = FALSE)
linked <- Filter(function(entry) identical(entry$producer, "saved_manuscript_panels"), index$entries)
stopifnot(length(expected) == 47L, !anyDuplicated(expected),
  setequal(paste0("Fig", expected), unlist(lapply(linked, `[[`, "refs"))))

pca <- msp_lipids("1B", io, paths)$data
stopifnot(nrow(pca$points) == 43L, sum(pca$points$group == "Ovaries") == 21L,
  sum(pca$points$group == "Testes") == 22L, identical(round(pca$variance$percent, 2L), c(38.37, 15.84)))

lipids <- load_lipidomic_data(verbose = FALSE)
roster <- load_metadata(paths$overview, verbose = FALSE)
groups <- function(data, group, id) {
  stopifnot(sum(group == "XXT") > 1L, sum(group == "XXO") > 1L)
  rowMeans(data[, id[group == "XXT"], drop = FALSE]) - rowMeans(data[, id[group == "XXO"], drop = FALSE])
}
roster <- roster[roster$sample %in% colnames(lipids), ]
lipid_direction <- groups(lipids, roster$group, roster$sample)
s1d <- msp_lipids("S1D", io, paths)$data$points
stopifnot(all(abs(s1d$plot_effect - lipid_direction[s1d$ID]) < 1e-10), all(s1d$plot_effect == s1d$logFC))

rna <- load_rna_data(verbose = FALSE)
metadata <- load_metadata(paths$overview, paths$rna_meta, verbose = FALSE)
hep <- subset(metadata, cell_type == "Hepatocytes")
rna_direction <- groups(rna, hep$group, hep$sample)
s7b <- msp_expression("S6B", io, paths)$data$points
stopifnot(all(abs(s7b$plot_effect - rna_direction[s7b$ID]) < 1e-10), all(s7b$plot_effect == s7b$logFC))

two_f <- msp_expression("2F", io, paths)$data$points
four_d <- msp_expression("5D", io, paths)$data$points
stopifnot(nrow(two_f) == 81L, nrow(four_d) == 81L, setequal(two_f$gene, four_d$gene),
  all(four_d$sex_logfc == -two_f$logfoldchanges[match(four_d$gene, two_f$gene)]))

s12a <- msp_networks("S13A", io, paths)$data
stopifnot(nrow(s12a$nodes) == 112L, sum(s12a$nodes$type == "lipid") == 64L,
  sum(s12a$nodes$type == "TF") == 23L, nrow(s12a$edges) == 267L,
  !anyDuplicated(s12a$nodes[c("x", "y")]), all(is.finite(s12a$nodes$cytoscape_y)),
  all(s12a$edges$opacity[order(abs(s12a$edges$mor))] == sort(s12a$edges$opacity)))

for (label in c("4E", "4F", "4I", "4J", "6F")) {
  validation <- msp_networks(label, io, paths)$data
  n <- switch(label, `4E` = 210L, `4F` = 210L, `4I` = 856L, `4J` = 856L, `6F` = 345L)
  # 4E is the Cyp2d9 knockdown and 4F the Cyp2c38 knockdown, one letter down from 18-20 December 2026,
  # when the siRNA schematic left Figure 4 for Figure 3.
  if (label %in% c("4E", "4F")) stopifnot(all(validation$points$gene == c(`4E` = "Cyp2d9", `4F` = "Cyp2c38")[[label]]))
  stopifnot(nrow(validation$points) == n, !anyDuplicated(validation$points$lipid))
  if (label == "6F") stopifnot(validation$ULM$n_KD_background == 661L, all(validation$points$n_animals == 22L))
}
zone <- msp_zonation("5C", io, paths)$data$counts
stopifnot(zone$sex_biased == 4449L, zone$dual_bias == 2901L, zone$PC + zone$PP == zone$dual_bias,
  sum(msp_zonation("6B", io, paths)$data$points$n_genes) == 173L,
  nrow(msp_zonation("6C", io, paths)$data$species) == 1232L,
  nrow(msp_zonation("6D", io, paths)$data$pairs) == 23L,
  msp_zonation("S23A", io, paths)$data$selected$threshold == 4.4)

# Panels are PDF only, apart from the listed SVGs, whose multi-line labels must stay one text object.
local({
  folder <- tempfile("panel_formats_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  plot <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2, label = c("one\nlabel", "single"))) +
    ggplot2::geom_text(ggplot2::aes(x, y, label = label)) + ggplot2::theme_void()
  for (name in c("Figure6D", "Figure6F")) manuscript_panel_graphics(plot, file.path(folder, name), 40, 40)
  stopifnot(setequal(list.files(folder), c("Figure6D.pdf", "Figure6D.svg", "Figure6F.pdf")))
  svg <- readLines(file.path(folder, "Figure6D.svg"))
  stopifnot(sum(grepl("<text", svg)) == 2L, sum(grepl("one</tspan><tspan[^>]*>label</tspan></text>", svg)) == 1L)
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
    setequal(paste0("Figure", manifest$panel[manifest$format != "PDF"]), intersect(paste0("Figure", expected), manuscript_svg_panels)),
    all(vapply(hashes$path, digest::digest, character(1L), algo = "sha256", file = TRUE, USE.NAMES = FALSE) == hashes$sha256))
}
cat("Saved manuscript panel source checks passed.\n")
