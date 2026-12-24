### Figure 3 panels ###
#
# Sections in this file:
#   Fig. 3 - MOFA variance explained with gonadal enrichment (3A)
#   Fig. 3 - Full species-level gene-lipid network (3B)
#   Fig. 3 - CYP gene-lipid subnetwork (3C)
#   Fig. 3 - KD efficiency plot (Cyp2d9 + Cyp2c38)
#   Fig. 3 - In vitro knockdown concordance (3F Cyp2d9, 3G Cyp2c38)
#   Fig. 3 - Cyp2c38 KO proteomics: Cyp2c38 protein levels
#   Fig. 3 - Cyp2c38 KO in vivo concordance (3J female, 3K male)
#
# 3D/3H are schematics (not plotted in R).
#
# Supplementary panels are in figure_s*.R. Each section loads its own libraries
# and data, so every section can be run on its own. There is no shared preamble.


### Fig. 3 - MOFA variance explained with gonadal enrichment (3A) ###
#
# Left: variance explained (R², %) per MOFA factor (rows) and view (columns)
# from the selected model (mofa_res_12factor.hdf5; 10 active factors), read
# directly from the HDF5 file with rhdf5 because MOFA2 is not installed. Grey
# ramp as in workflow 04 (white at min, grey70 at median, black at max R²).
# Right: gonadal enrichment of each factor = |decoupleR ULM score| of the factor
# scores (Z) against gonadal type (Ovaries / Testes), as in workflow 04
# (scripts/workflows/04_mofa_integration.R, STEP 5b). The two bars of a factor
# are equal in length by construction (two-group ULM: Ovaries score = -Testes
# score). The correlation-matrix schematic and its arrows are drawn in
# Illustrator. Page geometry in inches, matching the assembled figure.

## ---- locate this script's own directory ------------------------------------
## Replaces the dead absolute path /home/j083d/scripts/fcgl_paper (2026-12-08).
## Works under `Rscript file.R` and under run_on_cluster.sh; override with
## FCGL_FIGDIR=/path when sourcing interactively.
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", "")
if (!nzchar(FCGL_FIGDIR)) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  FCGL_FIGDIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
}
source(file.path(FCGL_FIGDIR, "fcgl_paths.R"))  # repository paths (2026-12-12)
## ---------------------------------------------------------------------------

library(rhdf5)
library(readxl)
library(decoupleR)
library(ggplot2)

repo <- FCGL_REPO
model_file <- file.path(repo, "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/RNA/mofa_res_12factor.hdf5")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

# R² per factor (rows) x view (columns), in %
r2 <- h5read(model_file, "variance_explained/r2_per_factor/single_group")
views <- as.character(h5read(model_file, "views/views"))
dimnames(r2) <- list(paste0("Factor", seq_len(nrow(r2))), views)
stopifnot(nrow(r2) == 10, identical(views, c("Cholangiocytes", "Endothelial cells", "Hepatocytes", "Immune cells", "Stellate cells", "lipidomic")))
# paper column order (workflow 04: columns 3, 2, 4, 5, 1, 6)
r2 <- r2[, c("Hepatocytes", "Endothelial cells", "Immune cells", "Stellate cells", "Cholangiocytes", "lipidomic")]
col_labs <- c("Hep RNA", "End RNA", "Imm RNA", "Ste RNA", "Cho RNA", "Lipids")
# 29.96 and 8.91 before the 22 December 2026 lipid deduplication; the model was refitted then
# (docs/corrections/2026-12-23_variance_explained_pheatmap_no_page.md gives the same two values)
stopifnot(abs(r2["Factor1", "lipidomic"] - 30.11) < 0.01, abs(r2["Factor1", "Hepatocytes"] - 8.94) < 0.01)

# factor scores (samples x factors) and gonadal type per sample
Z <- h5read(model_file, "expectations/Z/single_group")
rownames(Z) <- as.character(h5read(model_file, "samples/single_group"))
colnames(Z) <- paste0("Factor", seq_len(ncol(Z)))
md <- as.data.frame(read_excel(file.path(repo, "data/Suppl_Table_1_OverviewData.xlsx")))
targets <- unique(data.frame(source = md$gonadal_type, target = md$sequencing_name, mor = 1))
stopifnot(all(rownames(Z) %in% targets$target))
ulm <- run_ulm(Z, targets)
enr <- ulm[ulm$source == "Testes", ]
enr <- abs(setNames(enr$score, enr$condition)[rownames(r2)])
stopifnot(abs(enr[["Factor1"]] - 33.80) < 0.01) # 36.31 before the deduplication

# ---- geometry (inches; y measured upwards) ----
W <- 3.12; H <- 2.22
cw <- 0.205; ch <- 0.164         # heatmap cell width / height
x0 <- 0.36; ytop <- 1.68         # heatmap left edge / top edge
row_y <- ytop - (seq_len(10) - 0.5) * ch
col_x <- x0 + (seq_len(6) - 0.5) * cw
bx <- 1.935; bw <- 0.13          # factor-number boxes (centre x, size)
gx0 <- 2.045; gscale <- 0.0266   # gonad bars: origin and inches per unit
bar_h <- 0.052

# grey ramp: white (min) - grey70 (median) - black (max), interpolated in Lab
# space like circlize::colorRamp2
ramp <- function(v) {
  br <- c(min(r2), median(r2), max(r2))
  f <- grDevices::colorRamp(c("white", "grey70", "black"), space = "Lab")
  # piecewise-linear position along the three anchor colours
  p <- ifelse(v <= br[2], 0.5 * (v - br[1]) / (br[2] - br[1]), 0.5 + 0.5 * (v - br[2]) / (br[3] - br[2]))
  p <- pmin(pmax(p, 0), 1)
  grDevices::rgb(f(p), maxColorValue = 255)
}

cells <- expand.grid(i = 1:10, j = 1:6)
cells$fill <- ramp(r2[cbind(cells$i, cells$j)])
cells$x <- col_x[cells$j]; cells$y <- row_y[cells$i]

leg_v <- seq(0, 30, length.out = 120)
leg <- data.frame(v = leg_v, fill = ramp(leg_v), x = 0.205,
  y = 0.04 + leg_v / 30 * 0.47)

bars <- rbind(
  data.frame(f = 1:10, y = row_y + 0.032, len = enr, fill = "#E54141"),
  data.frame(f = 1:10, y = row_y - 0.032, len = enr, fill = "#4173D8")
)
ticks <- c(0, 10, 20, 30)
axis_y <- 1.705

pA <- ggplot() +
  # heatmap
  geom_tile(data = cells, aes(x = x, y = y, fill = fill), width = cw, height = ch, colour = "grey35", linewidth = 0.15) +
  annotate("rect", xmin = x0, xmax = x0 + 6 * cw, ymin = ytop - 10 * ch, ymax = ytop, fill = NA, colour = "black", linewidth = 0.2) +
  annotate("text", x = col_x, y = ytop + 0.03, label = col_labs, angle = 90, hjust = 0, vjust = 0.5,
    size = 7 / .pt, family = "Arial", fontface = ifelse(col_labs %in% c("Hep RNA", "Lipids"), "bold", "plain")) +
  # R² colour bar
  geom_tile(data = leg, aes(x = x, y = y, fill = fill), width = 0.1, height = 0.47 / 119 * 1.05) +
  annotate("text", x = 0.205, y = 0.565, label = "R²", size = 7 / .pt, family = "Arial", vjust = 0) +
  annotate("text", x = 0.14, y = c(0.04, 0.51), label = c("0", "30"), hjust = 1, size = 7 / .pt, family = "Arial") +
  # arrows heatmap row -> factor number
  annotate("segment", x = 1.66, xend = 1.84, y = row_y, yend = row_y, linewidth = 0.12,
    arrow = arrow(length = unit(0.025, "in"), type = "open", angle = 25)) +
  # factor-number boxes
  annotate("tile", x = bx, y = row_y, width = bw, height = bw, fill = "white", colour = "black", linewidth = 0.3) +
  annotate("text", x = bx, y = row_y, label = 1:10, size = 7 / .pt, family = "Arial") +
  annotate("text", x = bx, y = ytop + 0.03, label = "Factor", angle = 90, hjust = 0, size = 7 / .pt, family = "Arial") +
  # gonad enrichment bars
  geom_rect(data = bars, aes(xmin = gx0, xmax = gx0 + len * gscale, ymin = y - bar_h / 2, ymax = y + bar_h / 2, fill = fill),
    colour = "black", linewidth = 0.15) +
  annotate("segment", x = gx0 - 0.015, xend = 3.08, y = axis_y, yend = axis_y, linewidth = 0.25) +
  annotate("segment", x = gx0 + ticks * gscale, xend = gx0 + ticks * gscale, y = axis_y, yend = axis_y + 0.025, linewidth = 0.25) +
  annotate("text", x = gx0 + ticks * gscale, y = axis_y + 0.045, label = ticks, vjust = 0, size = 7 / .pt, family = "Arial") +
  annotate("text", x = gx0 + 15 * gscale + 0.06, y = 1.925, label = "Gonad enrichment", vjust = 0, size = 7 / .pt, family = "Arial") +
  annotate("text", x = gx0 + 15 * gscale + 0.06 + c(-0.045, 0.045), y = 2.06, label = c("♀", "♂"),
    colour = c("#E54141", "#4173D8"), vjust = 0, size = 10 / .pt, family = "Arial", fontface = "bold") +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
  theme_void(base_family = "Arial")

ggsave(file.path(panel_dir, "Fig3A_MOFA_variance_explained_gonad_enrichment.pdf"), pA,
  width = W, height = H, units = "in", device = cairo_pdf
)


### Fig. 3 - Full species-level gene-lipid network (3B) ###
#
# The sparse TF-gene-lipid network (TableS8_sparse_gene_lipid_TF_edges.csv,
# identical to mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv;
# 98 nodes, 231 edges; 112 and 267 before the 22 December 2026 lipid
# deduplication) with the node attributes of
# hepatocyte_TF_gene_lipid_network_full_ATT.csv. Shapes and relative sizes as
# in the Cytoscape style of mofa_cytoscape_layout/cor_networks_MOFA.cys
# (genes and TFs: 75 x 35 ellipses, TFs with a grey (#999999) outline, genes
# without; lipids: 80 x 25 rectangles; edge opacity mapped continuously from r
# exactly as in the session style: r = -0.94 -> 133/255, 0 -> 194/255,
# 0.95 -> 255/255, so positive edges are darkest). Colour: lipids
# = sign of the FCG gonadal t (Testes vs Ovaries, TableS1; red = higher with
# ovaries); genes and TFs = sign of the MOFA Factor 1 weight / TF score
# (positive = testes-associated). Layout: the published 3B is a shrunken copy
# of the labelled network in Figure S12A, but none of the five node layouts saved
# in the Cytoscape session reproduces it, even after rotation, reflection and
# scaling (Procrustes fit on 25 labelled anchor nodes read off the S12A draft:
# relative RMS residual 0.97 for the 112-node view, 0.90 for the 107-node
# 'legacy' view; 1 = no fit). A force-directed layout (igraph graphopt, fixed
# seed) is therefore used. Page geometry in
# inches, matching the assembled figure.

library(dplyr)
library(ggplot2)
library(ggforce)
library(igraph)

f3_dir <- file.path(FCGL_REPO, "results/current/03_gonadal_sex_biased_regulatory_circuitry")
f1_dir <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

col_f <- "#E54141"; col_m <- "#4173D8"

sif <- read.csv(file.path(f3_dir, "supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv"))
att <- read.csv(file.path(f3_dir, "mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv"))
lip_t <- read.csv(file.path(f1_dir, "supplementary_tables/TableS1_FCG_lipids_as_run.csv"), check.names = FALSE)
stopifnot(nrow(sif) == 231, nrow(att) == 98, setequal(att$node, c(sif$node1, sif$node2)))

att$t <- lip_t[["Testes vs Ovaries_tval"]][match(att$node, lip_t$ID)]
stopifnot(!anyNA(att$t[att$type == "lipid"]), !anyNA(att$weight))
# for lipids, the t sign agrees with the MOFA Factor 1 weight sign
stopifnot(with(att[att$type == "lipid", ], all(sign(t) == sign(weight))))
att$fill <- ifelse(ifelse(att$type == "lipid", att$t, att$weight) > 0, col_m, col_f)

g <- graph_from_data_frame(sif[, c("node1", "node2")], directed = FALSE, vertices = att$node)
set.seed(3)
lay <- layout_with_graphopt(g, niter = 3000, charge = 0.02)

# fit the layout into the panel (inches)
W <- 1.15; H <- 0.78
sc <- 0.0011 # inches per Cytoscape unit for node sizes (lipid box 80 units wide)
pad_x <- 80 * sc / 2 + 0.01; pad_y <- 35 * sc / 2 + 0.01
rs <- function(v, lo, hi) lo + (v - min(v)) / diff(range(v)) * (hi - lo)
nodes <- att %>% mutate(x = rs(lay[, 1], pad_x, W - pad_x), y = rs(lay[, 2], pad_y, H - pad_y))
alpha_r <- approxfun(c(-0.9403, 0.0032, 0.9467), c(133, 194, 255), rule = 2)
edges <- sif %>%
  mutate(alpha = alpha_r(mor) / 255,
    x = nodes$x[match(node1, nodes$node)], y = nodes$y[match(node1, nodes$node)],
    xend = nodes$x[match(node2, nodes$node)], yend = nodes$y[match(node2, nodes$node)])

lip_nodes <- filter(nodes, type == "lipid")
gene_nodes <- filter(nodes, type != "lipid")

pB <- ggplot() +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, alpha = alpha), linewidth = 0.08, colour = "black") +
  scale_alpha_identity() +
  geom_tile(data = lip_nodes, aes(x = x, y = y, fill = fill), width = 80 * sc, height = 25 * sc, colour = NA) +
  geom_ellipse(data = gene_nodes, aes(x0 = x, y0 = y, a = 75 * sc / 2, b = 35 * sc / 2, angle = 0, fill = fill,
    colour = ifelse(type == "TF", "#999999", NA)), linewidth = 0.12) +
  scale_colour_identity() +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE) +
  theme_void(base_family = "Arial")

ggsave(file.path(panel_dir, "Fig3B_full_gene_lipid_network.pdf"), pB,
  width = W, height = H, units = "in", device = cairo_pdf
)


### Fig. 3 - CYP gene-lipid subnetwork (3C) ###
#
# The four Cyp genes and ten lipids of the Cytoscape CYP subnetwork view
# (mofa_cytoscape_layout/cor_networks_MOFA.cys, network
# "hepatocyte_TF_gene_lipid_network_full_SIF.csv(3)"). Edges = every gene-lipid
# edge of the sparse network (TableS8_sparse_gene_lipid_TF_edges.csv, identical
# to mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv: for each
# lipid, its top-3 hepatocyte genes by |Pearson r|) with the gene among the four
# and the lipid among the ten: 25 edges, the same set as in the Cytoscape view.
# Edge opacity follows the session's style (mapped from r: positive edges near
# opaque, negative edges about half transparent). Lipid colour = sign of the FCG
# gonadal t (Testes vs Ovaries, TableS1; red = higher with ovaries); gene colour
# = sign of the gene's MOFA Factor 1 weight (positive = testes-associated, as
# Factor 1 scores are higher in testes-bearing mice). Box layout (lipid grid,
# side labels) as in the assembled figure; the outer frame and title are drawn
# in Illustrator. Page geometry in inches, matching the assembled figure.

library(dplyr)
library(ggplot2)
library(ggforce)

f3_dir <- file.path(FCGL_REPO, "results/current/03_gonadal_sex_biased_regulatory_circuitry")
f1_dir <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

col_f <- "#E54141"; col_m <- "#4173D8"

sif <- read.csv(file.path(f3_dir, "supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv"))
att <- read.csv(file.path(f3_dir, "mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv"))
lip_t <- read.csv(file.path(f1_dir, "supplementary_tables/TableS1_FCG_lipids_as_run.csv"), check.names = FALSE)

# genes (left to right) and lipids with grid slot (column, row) and wrapped label
genes <- data.frame(node = c("Cyp2d9", "Cyp2c38", "Cyp2b13", "Cyp2b9"), x = c(0.739, 1.328, 1.944, 2.522), y = 1.217)
lips <- data.frame(
  node = c("PS(20:0_22:6)", "FA(15:2)", "Cer(18:0;O2/24:4)", "ST(29:2;O;S)",
    "TG(16:0_15:2_22:6)", "PG(18:1_15:2)", "DG(22:0_22:6)", "HexCer(18:1;O2/18:0)",
    "FA(15:2;O)", "SHexCer(34:2;O2)"),
  label = c("PS(20:0_22:6)", "FA(15:2)", "Cer(18:0;O2/\n24:4)", "ST(29:2;O;S)",
    "TG(16:0_15:2_\n22:6)", "PG(18:1_15:2)", "DG(22:0_22:6)", "HexCer(18:1;\nO2/18:0)",
    "FA(15:2;O)", "SHexCer(34:2;\nO2)"),
  col = c(1, 2, 3, 4, 1, 2, 3, 4, 2, 3),
  row = c(1, 1, 1, 1, 2, 2, 2, 2, 3, 3)
)
bw <- 0.785; bh <- 0.285; gap <- 0.02
col_x <- c(0.449, 1.241, 2.023, 2.809)
row_y <- c(0.754, 0.466, 0.182)
lips$x <- col_x[lips$col]; lips$y <- row_y[lips$row]

# colours: lipid = sign of FCG gonadal t (Testes vs Ovaries); gene = sign of MOFA Factor 1 weight
lips$t <- lip_t[["Testes vs Ovaries_tval"]][match(lips$node, lip_t$ID)]
genes$w <- att$weight[match(genes$node, att$node)]
stopifnot(!anyNA(lips$t), !anyNA(genes$w))
# the lipid t sign agrees with the lipid's MOFA Factor 1 weight sign (all lipids of the network)
att_l <- att[att$type == "lipid", ]
stopifnot(all(sign(att_l$weight) == sign(lip_t[["Testes vs Ovaries_tval"]][match(att_l$node, lip_t$ID)])))
lips$fill <- ifelse(lips$t > 0, col_m, col_f)
genes$fill <- ifelse(genes$w > 0, col_m, col_f)

# edges: all gene-lipid edges of the sparse network within the 4 genes x 10 lipids
edges <- sif %>%
  filter(node2 %in% genes$node, node1 %in% lips$node) %>%
  transmute(gene = node2, lipid = node1, r = mor)
stopifnot(nrow(edges) == 25)
# Cytoscape style: edge transparency mapped continuously from r (0-255)
alpha_r <- approxfun(c(-0.9403, 0.0032, 0.9467), c(133, 194, 255), rule = 2)
edges <- edges %>%
  mutate(x = genes$x[match(gene, genes$node)], y = genes$y[match(gene, genes$node)],
    xend = lips$x[match(lipid, lips$node)], yend = lips$y[match(lipid, lips$node)],
    alpha = alpha_r(r) / 255)

# rounded boxes as polygons
box_poly <- do.call(rbind, lapply(seq_len(nrow(lips)), function(i) {
  data.frame(id = i, fill = lips$fill[i],
    x = lips$x[i] + c(-1, 1, 1, -1) * (bw - gap) / 2,
    y = lips$y[i] + c(-1, -1, 1, 1) * (bh - gap) / 2)
}))

W <- 3.46; H <- 1.44
pC <- ggplot() +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, alpha = alpha), linewidth = 0.3, colour = "black") +
  scale_alpha_identity() +
  geom_shape(data = box_poly, aes(x = x, y = y, group = id, fill = fill), radius = unit(0.5, "mm"), colour = "grey10", linewidth = 0.15) +
  geom_text(data = lips, aes(x = x, y = y, label = label), colour = "white", size = 6.5 / .pt, family = "Arial", lineheight = 0.9) +
  geom_ellipse(data = genes, aes(x0 = x, y0 = y, a = 0.282, b = 0.117, angle = 0, fill = fill), colour = NA) +
  geom_text(data = genes, aes(x = x, y = y, label = node), colour = "white", size = 7.5 / .pt, family = "Arial", fontface = "italic") +
  # sex-bias keys
  annotate("text", x = c(0.205, 2.6), y = row_y[3], label = c("♂", "♀"), colour = c(col_m, col_f),
    size = 7.5 / .pt, family = "Arial") +
  annotate("text", x = c(0.205, 2.6) + 0.04, y = row_y[3], label = "-biased", hjust = 0,
    size = 7.5 / .pt, family = "Arial") +
  # side labels
  annotate("segment", x = 3.293, xend = 3.293, y = c(1.06, 0.044), yend = c(1.37, 0.88), linewidth = 0.4) +
  annotate("text", x = 3.37, y = c(1.212, 0.41), label = c("Genes", "Lipids"), angle = 270, size = 7.5 / .pt, family = "Arial") +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
  theme_void(base_family = "Arial")

ggsave(file.path(panel_dir, "Fig3C_CYP_subnetwork.pdf"), pC,
  width = W, height = H, units = "in", device = cairo_pdf
)


### Fig. 3 - KD efficiency plot (Cyp2d9 + Cyp2c38) ###

library(ggplot2)
library(dplyr)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

# Final page size of this panel in the assembled figure (mm). It was
# 140 x 127 mm with 17.6-22 pt type, placed at 0.31 scale.
W3E <- 44; H3E <- 40

data <- read.csv(
  fcgl_path("fcgl_paper/primary_heps_rnaseq/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = FALSE
)

groups <- as.character(unlist(data[1, -1]))
samples <- as.character(unlist(data[2, -1]))

counts <- data[-c(1, 2), -1]
rownames(counts) <- as.character(unlist(data[-c(1, 2), 1]))
colnames(counts) <- samples

# read.csv with header = FALSE gives character columns: convert to numeric
counts_mat <- as.matrix(counts)
mode(counts_mat) <- "numeric"
stopifnot(!anyNA(counts_mat), all(counts_mat == round(counts_mat))) # raw counts

coldata <- data.frame(
  sample = samples,
  condition = trimws(groups),
  row.names = samples,
  stringsAsFactors = FALSE
)

genes <- c("Cyp2d9", "Cyp2c38")

missing_genes <- setdiff(genes, rownames(counts_mat))
if (length(missing_genes) > 0) {
  stop(
    "These genes were not found in rownames(counts_mat): ",
    paste(missing_genes, collapse = ", ")
  )
}

plot_df <- lapply(genes, function(gene) {
  gene_lc <- tolower(gene)
  keep_levels <- c("neg2", gene_lc)

  df <- data.frame(
    sample = colnames(counts_mat),
    condition = tolower(coldata[colnames(counts_mat), "condition"]),
    expression = as.numeric(counts_mat[gene, , drop = TRUE]), # raw counts, as in the published panel
    gene = gene,
    stringsAsFactors = FALSE
  ) %>%
    filter(condition %in% keep_levels) %>%
    mutate(
      # unify x-axis across facets: neg2 vs KD
      condition = ifelse(condition == "neg2", "neg2", "KD"),
      condition = factor(condition, levels = c("neg2", "KD")),
      norm_expr = expression / max(expression, na.rm = TRUE) # relative to the highest sample
    )

  wt <- wilcox.test(norm_expr ~ condition, data = df, exact = FALSE)
  df$pval <- signif(wt$p.value, 3)

  df
}) %>% bind_rows()

# facet order
plot_df$gene <- factor(plot_df$gene, levels = c("Cyp2d9", "Cyp2c38"))

ann_df <- plot_df %>%
  group_by(gene) %>%
  summarise(pval = unique(pval)[1], .groups = "drop") %>%
  mutate(
    # plotmath label so that "p" is italic
    label = sprintf("italic(p)~'='~'%.2f'", pval),
    x1 = 1, x2 = 2,
    x = 1.5,
    y_tip = 1.08,
    y_line = 1.13,
    y_text = 1.17
  )
ann_df$gene <- factor(ann_df$gene, levels = c("Cyp2d9", "Cyp2c38"))

fill_cols <- c(
  "Cyp2d9"  = "#526FB1", # blue
  "Cyp2c38" = "#D54D48" # red
)

# Gene labels drawn under each panel, coloured like the boxes
gene_lab <- data.frame(
  gene = factor(c("Cyp2d9", "Cyp2c38"), levels = c("Cyp2d9", "Cyp2c38")),
  x = 1.5, y = -0.3
)

p_kd <- ggplot(plot_df, aes(x = condition, y = norm_expr)) +
  geom_boxplot(
    aes(fill = gene),
    width = 0.55,
    outlier.shape = NA,
    color = "black",
    linewidth = 0.25
  ) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0, seed = 1),
    size = 0.95,
    shape = 16
  ) +
  # significance brackets
  geom_segment(
    data = ann_df,
    aes(x = x1, xend = x2, y = y_line, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25
  ) +
  geom_segment(
    data = rbind(transform(ann_df, xb = x1), transform(ann_df, xb = x2)),
    aes(x = xb, xend = xb, y = y_tip, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25
  ) +
  geom_text(
    data = ann_df,
    aes(x = x, y = y_text, label = label),
    inherit.aes = FALSE, parse = TRUE,
    size = pt(FCG$annot), vjust = 0,
    family = "Arial"
  ) +
  geom_text(
    data = gene_lab,
    aes(x = x, y = y, label = gene, colour = gene),
    inherit.aes = FALSE,
    size = pt(FCG$annot), fontface = "bold.italic",
    family = "Arial"
  ) +
  facet_wrap(~gene, nrow = 1) +
  scale_fill_manual(values = fill_cols) +
  scale_colour_manual(values = fill_cols) +
  scale_x_discrete(labels = c(neg2 = "Ctrl", KD = "KD")) +
  scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0.03, 0.03))) +
  # limits set on the coordinates so brackets/labels outside 0-1 are not dropped
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(y = "Gene expression\n(max-normalised)", x = NULL) +
  fcgl_theme() +
  theme(
    legend.position = "none",
    strip.text = element_blank(),
    panel.spacing.x = unit(0.8, "lines"),
    # margins were points on a 140 mm canvas; scaled to this one
    plot.margin = margin(t = 19, r = 3, b = 16, l = 3)
  )

fcgl_save(p_kd, "Fig3E_KD_efficiency_Cyp2d9_Cyp2c38.pdf", W3E, H3E)


### Fig. 3 - In vitro knockdown concordance (3F Cyp2d9, 3G Cyp2c38) ###
#
# Matched-lipid version, following the repo's scripts/core/validation_fig3fg.R
# (commit 1ae1ecc, "Use 210 matched lipids per gene in Figure 3F-G"), which
# supersedes the edge-based panels used up to 23 Nov 2026:
#   - siRNA knockdown lipidomics in primary hepatocytes (4 replicates per
#     condition), lipid names cleaned with clean_lipid_data() (copied below)
#   - limma on the supplied intensities (no log, as in the original), one model
#     with all six conditions; each knockdown vs neg2
#   - the knockdown t table is matched to the hepatocyte gene-lipid network by
#     lipid ID, keeping only the knocked-down gene's OWN edges: 210 lipids per
#     gene. One point per matched lipid.
#   - decoupleR ULM (minsize = 2) over those 210 edges only
#   - fit and ULM use the raw t; points beyond +/-10 are DRAWN at +/-10
#     (17 such lipids for Cyp2d9, 1 for Cyp2c38)
# The old panels plotted one point per network edge across all genes, with
# other genes' weights set to 0 (the column at x = 0), and ran ULM against the
# whole network. That gave Cyp2d9 -0.46 and Cyp2c38 -4.00.
# Reproduces results/validation/knockdown_t_table.csv to < 1e-13 and the repo's
# Fig3FG_matched_ULM.csv (Cyp2d9 0.719, p 0.473; Cyp2c38 -3.390, p 8.3e-4;
# before the 22 December 2026 lipid deduplication Cyp2d9 -0.366, p 0.715 and
# Cyp2c38 -4.271, p 2.96e-5). Both are asserted below.

library(dplyr)
library(ggplot2)
library(ggtext)
library(limma)
library(decoupleR)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

kd_dir <- "fcgl_paper/primary_heps_lipidomics"  # old-path key; files resolved by fcgl_path()

# Final page size of these panels in the assembled figure (mm). The panels are
# drawn at this size, so the point sizes in fcgl_theme.R are the printed sizes.
# They were 165 x 198 mm with 16-20 pt type, placed at 0.31 scale.
W3FG <- 50; H3FG <- 58

## ---- clean_lipid_data(), a copy of scripts/config/support_functions.R ----
clean_lipid_data <- function(df, exclude_classes = c(
                               "BA", "DGGA", "HBMP", "LPE-N", "NATau", "PEtOH", "PMeOH", "SL", "CAR", "SPB", "VAE"
                             )) {
  colnames(df)[1] <- "Lipid"
  df <- df %>%
    dplyr::mutate(Lipid = ifelse(grepl("\\|", Lipid), sub(".*\\|(.*)", "\\1", Lipid), Lipid))
  # a name already in the Class(...) format may keep an inner space ("(FA 18:0)")
  df <- df %>%
    dplyr::mutate(Lipid = ifelse(grepl(" ", Lipid) & !grepl("^[^ (]+\\(", Lipid),
      gsub(" ", "(", Lipid) %>% paste0(")"),
      Lipid
    ))
  if (length(exclude_classes) > 0) {
    df <- df %>%
      dplyr::filter(!grepl(paste(exclude_classes, collapse = "|"), Lipid))
  }
  return(df)
}

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, the fit band, the ULM box, another label/leader or the
# panel edge. Works in inches at the final page size with real Arial metrics.
# p: the finished plot without labels; pts: all plotted points (x, y);
# lab: points to label (x, y, label); box: the ULM score box as drawn by
# annotate("label", hjust = 0.5, vjust = 1), given as list(x, y, label,
# lineheight, pad_pt). Several placement orders are tried (fixed seed) and the
# arrangement with the shortest total leader length is kept. Stops if no
# overlap-free arrangement exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         box = NULL, r_in = 0.055, pad_in = 0.06, seg_pad_in = 0.015,
                         n_orders = 40) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- cbind(X(pts$x), Y(pts$y))

  # fit band (from geom_smooth), in inches
  sm <- b$data[[which(sapply(p$layers, function(l) inherits(l$geom, "GeomSmooth")))]]
  band <- data.frame(x = X(sm$x), lo = Y(sm$ymin) - pad_in, hi = Y(sm$ymax) + pad_in)
  band_hits_rect <- function(r) {
    if (r[2] < min(band$x) || r[1] > max(band$x)) return(FALSE)
    sx <- seq(max(r[1], min(band$x)), min(r[2], max(band$x)), length.out = 30)
    any(approx(band$x, band$hi, sx)$y >= r[3] & approx(band$x, band$lo, sx)$y <= r[4])
  }
  band_hits_seg <- function(a, c) {
    s <- seq(0, 1, length.out = 60)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    i <- sx >= min(band$x) & sx <= max(band$x)
    any(i) && any(sy[i] >= approx(band$x, band$lo, sx[i])$y & sy[i] <= approx(band$x, band$hi, sx[i])$y)
  }
  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }
  boxr <- NULL
  if (!is.null(box)) {
    bg <- grid::textGrob(box$label, gp = grid::gpar(fontfamily = family, fontsize = fontsize, lineheight = box$lineheight))
    bw <- grid::convertWidth(grid::grobWidth(bg), "in", TRUE) + 2 * box$pad_pt / 72
    bh <- grid::convertHeight(grid::grobHeight(bg), "in", TRUE) + 2 * box$pad_pt / 72
    boxr <- c(X(box$x) - bw / 2, X(box$x) + bw / 2, Y(box$y) - bh, Y(box$y)) + c(-1, 1, -1, 1) * pad_in
  }

  # all overlap-free candidate positions for one label, nearest first, ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((P[, 1] - a[1])^2 + (P[, 2] - a[2])^2) < 2.2 * r_in # own marker and markers touching it
    others <- P[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.18, 3.5, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u # leader starts outside the marker cluster
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        if (band_hits_rect(rp) || band_hits_seg(s0, c0)) next
        if (!is.null(boxr) && (rects_overlap(rp, boxr) || seg_hits_rect(s0, c0, boxr))) next
        out[[length(out) + 1]] <- list(a = a, s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  # The greedy pass above takes the nearest fitting position for each label in
  # turn and never backtracks, so it fails on dense panels where each label has
  # only a handful of candidates (3J-K: 856 points leave 6-11 positions each).
  # Fall back to an exhaustive depth-first search, most-constrained label first.
  # Candidates are generated in increasing distance, so the running total of the
  # best arrangement so far prunes the rest of each list.
  if (is.null(best)) {
    ord <- order(lengths(cand))
    bsol <- NULL; bd <- Inf
    rec <- function(j, placed, dsum) {
      if (dsum >= bd) return(invisible(NULL))
      if (j > length(ord)) {
        bsol <<- placed; bd <<- dsum
        return(invisible(NULL))
      }
      k <- ord[j]
      for (cd in cand[[k]]) {
        if (dsum + cd$d >= bd) break
        if (fits(cd, placed)) {
          pl <- placed
          pl[[as.character(k)]] <- cd
          rec(j + 1, pl, dsum + cd$d)
        }
      }
      invisible(NULL)
    }
    rec(1, list(), 0)
    if (!is.null(bsol)) best <- list(placed = bsol, total = bd)
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  # back to data units; the leader runs from the marker edge to just short of the text
  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}


## ---- knockdown t-values ----
# 22 Dec 2026 (task 28/30): Workflow 49 table via the Workflow 50 crosswalk, historical column
# order, instead of the facility merge lipidomics_20250423transfections.csv
source(file.path(FCGL_REPO, "scripts/core/lipid_crosswalk.R"))
kd_lip <- clean_lipid_data(lipid_crosswalk_wide("transfections_hepatocytes_20250423",
  root = file.path(FCGL_REPO, "data/lipidomics"),
  cw = lipid_crosswalk_table(file.path(FCGL_REPO, "data/lipidomics/lipid_crosswalk.csv"))))
kd_mat <- as.matrix(kd_lip[, -1])
rownames(kd_mat) <- kd_lip$Lipid
stopifnot(!any(duplicated(rownames(kd_mat))))

kd_cond <- sub("_.*", "", colnames(kd_mat))
kd_levels <- unique(kd_cond)
kd_design <- model.matrix(~ 0 + factor(kd_cond, levels = kd_levels))
colnames(kd_design) <- kd_levels
kd_genes <- setdiff(kd_levels, "neg2")
kd_contr <- makeContrasts(contrasts = paste0(kd_genes, " - neg2"), levels = kd_design)
colnames(kd_contr) <- kd_genes
kd_t <- eBayes(contrasts.fit(lmFit(kd_mat, kd_design), kd_contr))$t

# check against the saved workflow output
kd_saved <- read.csv(fcgl_path(kd_dir, "results/validation/knockdown_t_table.csv"), check.names = FALSE)
stopifnot(max(abs(kd_t[kd_saved$ID, kd_genes] - as.matrix(kd_saved[, kd_genes]))) < 1e-10)

## ---- network ----
kd_net <- read.csv(fcgl_path(kd_dir, "hepatocyte_gene_lipid_network_full_SIF.csv"))
names(kd_net) <- c("source", "target", "mor")
kd_net <- kd_net[grepl("[(]", kd_net$target), ]

# Repo values to check against, read from the table that Workflow 07 writes. They were typed
# here until 24 December 2026 and still held the scores from before the lipid deduplication.
kd_ref <- read.csv(file.path(FCGL_REPO, "results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv"))
kd_ref <- data.frame(gene = kd_ref$gene, n = kd_ref$n_matched_lipids,
  score = kd_ref$ULM_score, p = kd_ref$nominal_ULM_p)
stopifnot(setequal(kd_ref$gene, c("Cyp2d9", "Cyp2c38")), !anyNA(kd_ref))

## ---- scatter plots ----
fg_panels <- list(
  Cyp2d9 = list(code = "3F", col = "#526FB1", labels = character(0)),
  Cyp2c38 = list(
    code = "3G", col = "#D54D48",
    # the six labels of the published panel (saved_panels_networks.R). PS(16:0_20:3) and
    # PI(38:3) were labelled until 22 December 2026, but in the transfection run those names
    # belong to other peaks than in FCG (docs/corrections/2026-12-21_duplicate_lipid_features.md)
    labels = c(
      "PI(36:3)", "PC(16:0_16:1)", "PE(16:0_16:1)",
      "HexCer(18:0;O2/24:1)", "SM(18:1;O2/16:0)", "SM(18:0;O2/16:0)"
    )
  )
)
fg_ylim <- c(-10, 10)

for (gene in names(fg_panels)) {
  pn <- fg_panels[[gene]]
  kd <- tolower(gene)

  # one row per lipid matched between the knockdown t table and this gene's own
  # network edges (210 per gene); no column at x = 0 any more
  edges <- kd_net[kd_net$source == gene, c("source", "target", "mor")]
  stopifnot(!anyDuplicated(edges$target))
  i <- match(rownames(kd_t), edges$target)
  keep <- !is.na(i)
  pts <- data.frame(
    ID = rownames(kd_t)[keep],
    x  = edges$mor[i[keep]],      # in vivo Pearson r
    t  = kd_t[keep, kd]           # raw limma t: used for the fit and the ULM
  )
  # drawn position only; the fit and the ULM use the raw t
  pts$y <- pmax(pmin(pts$t, fg_ylim[2]), fg_ylim[1])

  ulm <- run_ulm(
    mat = matrix(pts$t, ncol = 1, dimnames = list(pts$ID, kd)),
    network = data.frame(source = gene, target = pts$ID, mor = pts$x),
    .source = "source", .target = "target", .mor = "mor", minsize = 2
  )
  stopifnot(nrow(ulm) == 1)
  score <- ulm$score

  # must reproduce the repo's matched analysis exactly
  ref <- kd_ref[kd_ref$gene == gene, ]
  stopifnot(
    nrow(pts) == ref$n,
    abs(score - ref$score) < 1e-8,
    abs(ulm$p_value - ref$p) < 1e-10
  )

  lab <- pts %>% filter(ID %in% pn$labels)
  stopifnot(nrow(lab) == length(pn$labels))

  gene_md <- sprintf("<i style='color:%s'>%s</i>", pn$col, gene)
  box_lab <- sprintf("ULM score\n%s", signif(score, 2))

  # y aes is the RAW t so the fit and its band are computed on it; the markers
  # are drawn at the clamped y
  p <- ggplot(pts, aes(x = x, y = t)) +
    geom_smooth(
      method = "lm", formula = y ~ x,
      colour = "grey35", fill = "grey55", alpha = 0.55, linewidth = 0.3
    ) +
    geom_point(aes(y = y), colour = pn$col, size = 0.8, shape = 16) +
    annotate(
      "label",
      x = 0.7, y = 10.4, label = box_lab,
      hjust = 0.5, vjust = 1, size = pt(FCG$annot_small), family = "Arial", lineheight = 0.95,
      label.r = unit(0, "pt"), label.padding = unit(2, "pt")
    ) +
    scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1", "", "0", "", "1")) +
    scale_y_continuous(breaks = c(-10, -5, 0, 5, 10), labels = c("−10", "", "0", "", "10")) +
    coord_cartesian(xlim = c(-1, 1), ylim = c(-10.6, 10.6), clip = "off") +
    labs(
      x = paste0(gene_md, " in vivo association<br>(correlation coefficient)"),
      y = paste0(gene_md, " in vitro<br>knockdown effect (t-value)")
    ) +
    fcgl_theme() +
    theme(
      # axis titles 20% below the house size: these four scatters carry
      # two-line italic titles on a 50 mm panel, which crowd the tick labels
      axis.title.x = element_markdown(lineheight = 1.1, size = FCG$axis_title * 0.8),
      axis.title.y = element_markdown(lineheight = 1.1, size = FCG$axis_title * 0.8)
    )

  # overlap-free labels and leader lines (see place_labels above)
  if (nrow(lab) > 0) {
    lp <- place_labels(
      p, pts[, c("x", "y")], data.frame(x = lab$x, y = lab$y, label = lab$ID),
      width = W3FG / 25.4, height = H3FG / 25.4, fontsize = FCG$annot_small,
      # clearances are absolute (inches), so they scale with the panel
      r_in = 0.010, pad_in = 0.010, seg_pad_in = 0.003, n_orders = 150,
      box = list(x = 0.7, y = 10.4, label = box_lab, lineheight = 0.95, pad_pt = 2)
    )
    p <- p +
      geom_segment(data = lp, aes(x = x, y = y, xend = sx, yend = ly), colour = pn$col, linewidth = 0.25) +
      geom_text(
        data = lp, aes(x = lx, y = ly, label = label, hjust = hjust),
        colour = pn$col, size = pt(FCG$annot_small), family = "Arial", vjust = 0.5
      )
  }

  fcgl_save(p, sprintf("Fig%s_%s_KD_concordance.pdf", pn$code, gene), W3FG, H3FG)
}


### Fig. 3 - Cyp2c38 KO proteomics: Cyp2c38 protein levels ###
#
# Heterozygous Cyp2c38 KO livers, so ~50% of WT protein is the expected result.
# DIA-NN maxLFQ (gene level), quantile-normalised intensities from the
# core-facility pipeline (P4562). Only measured values are plotted (imputed
# values excluded). Values are scaled to the single maximum across all livers
# (one scale for the experiment), so the female-male difference stays visible.
# Statistics are the
# pipeline's weighted limma results (KO vs WT within each sex); the nominal
# p-value is shown because Cyp2c38 is a single pre-specified target.

library(ggplot2)
library(dplyr)
library(tidyr)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

# Final page size of this panel in the assembled figure (mm). It was
# 140 x 127 mm with 15.4-22 pt type, placed at 0.30 scale.
W3I <- 44; H3I <- 40

prot_dir <- "fcgl_paper/cyp2c38_ko_phenotyping/proteomics"  # old-path key; files resolved by fcgl_path()
res_dir <- file.path(prot_dir, "JamesCleland_P4562_QuantUMS_PGlevel1_V1/data_analysis_results_V1")

prot <- read.csv(fcgl_path(res_dir, "Full_dataset_V1.csv"), check.names = FALSE)
cyp <- prot[prot$Gene == "Cyp2c38", ]
stopifnot(nrow(cyp) == 1)

cyp_df <- cyp %>%
  select(starts_with("norm_Intensity_")) %>%
  pivot_longer(everything(), names_to = "sample", values_to = "intensity") %>%
  filter(!is.na(intensity)) %>%
  mutate(
    sex      = sub("^norm_Intensity_(Female|Male)_.*", "\\1", sample),
    genotype = sub("^norm_Intensity_(Female|Male)_(KO|WT)_.*", "\\2", sample)
  ) %>%
  mutate(norm_expr = intensity / max(intensity)) %>% # one max across both sexes
  mutate(
    genotype = factor(genotype, levels = c("WT", "KO")),
    sex      = factor(sex, levels = c("Female", "Male"))
  )

limma_res <- read.csv(fcgl_path(res_dir, "Limma_results_V1.csv"), check.names = FALSE)
cyp_ann <- limma_res %>%
  filter(
    Gene == "Cyp2c38",
    comparison %in% c("Female_KO - Female_WT", "Male_KO - Male_WT")
  ) %>%
  mutate(sex = factor(sub("_.*", "", comparison), levels = c("Female", "Male")))
stopifnot(nrow(cyp_ann) == 2)

cyp_ann <- cyp_ann %>%
  mutate(
    # plotmath label: italic p, value as "a x 10^b" (e.g. p = 9.2 x 10^-6)
    label = sprintf(
      "italic(p)~'='~%s%%*%%10^%d",
      formatC(pvalue / 10^floor(log10(pvalue)), format = "f", digits = 1),
      as.integer(floor(log10(pvalue)))
    ),
    x1 = 1, x2 = 2,
    x = 1.5,
    y_tip = 1.08,
    y_line = 1.13,
    y_text = 1.17
  )

sex_cols <- c(
  "Female" = "#D54D48", # red
  "Male"   = "#526FB1" # blue
)

# Sex labels drawn under each panel, coloured like the boxes
sex_lab <- data.frame(
  sex = factor(c("Female", "Male"), levels = c("Female", "Male")),
  x = 1.5, y = -0.3
)

p_cyp <- ggplot(cyp_df, aes(x = genotype, y = norm_expr)) +
  geom_boxplot(
    aes(fill = sex),
    width = 0.55,
    outlier.shape = NA,
    color = "black",
    linewidth = 0.25
  ) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0, seed = 1),
    size = 0.95,
    shape = 16
  ) +
  # significance brackets
  geom_segment(
    data = cyp_ann,
    aes(x = x1, xend = x2, y = y_line, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25
  ) +
  geom_segment(
    data = rbind(transform(cyp_ann, xb = x1), transform(cyp_ann, xb = x2)),
    aes(x = xb, xend = xb, y = y_tip, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25
  ) +
  geom_text(
    data = cyp_ann,
    aes(x = x, y = y_text, label = label),
    inherit.aes = FALSE, parse = TRUE,
    size = pt(FCG$annot), vjust = 0,
    family = "Arial"
  ) +
  geom_text(
    data = sex_lab,
    aes(x = x, y = y, label = sex, colour = sex),
    inherit.aes = FALSE,
    size = pt(FCG$annot), fontface = "bold",
    family = "Arial"
  ) +
  facet_wrap(~sex, nrow = 1) +
  scale_fill_manual(values = sex_cols) +
  scale_colour_manual(values = sex_cols) +
  scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0.03, 0.03))) +
  # limits set on the coordinates so brackets/labels outside 0-1 are not dropped
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  # protein in capitals; genotype as +/+ (WT) and +/- (heterozygous KO)
  scale_x_discrete(labels = c(WT = "+/+", KO = "+/-")) +
  labs(y = "CYP2C38 protein\n(max-normalised)", x = NULL) +
  fcgl_theme() +
  theme(
    legend.position = "none",
    strip.text = element_blank(),
    panel.spacing.x = unit(0.8, "lines"),
    # margins were points on a 140 mm canvas; scaled to this one
    plot.margin = margin(t = 19, r = 3, b = 16, l = 3)
  )

fcgl_save(p_cyp, "Fig3I_Cyp2c38_KO_proteomics.pdf", W3I, H3I)


### Fig. 3 - Cyp2c38 KO in vivo concordance (3J female, 3K male) ###
#
# Redraws panels 3J/3K (first made by plot_panels.py for the 2026-11-20 PI
# meeting) from the saved result tables of the Cyp2c38 in vivo ULM follow-up
# (workflow 11_cyp2c38_in_vivo_validation.R, run 2026-11-20; that script is in
# the manuscript Dropbox repository, not on the cluster).
#   x: Cyp2c38-lipid Pearson r within each gonadal sex in FCG hepatocytes
#      (21 ovary / 22 testis mice), full 1,069-feature lipid reference
#      (1,254 before the 22 December 2026 lipid deduplication)
#   y: KO - WT moderated lipid t (joint four-group limma, log2 intensities,
#      sex precision weights, robust/trend eBayes)
#   755 exactly matched lipids per panel (856 before). Grey line/band: descriptive OLS fit
#   and pointwise 95% CI. Inference: whole-mouse wild bootstrap of the KO
#   cohort (4,999 draws); the ULM p treats lipids as independent and is
#   descriptive only.
# Until the deduplication the two input tables matched the SHA-256 recorded in
# pi_meeting_panels_20261120/source/numerical_sources_sha256.csv.

library(dplyr)
library(ggplot2)
library(ggtext)
library(decoupleR)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

# Final page size of these panels in the assembled figure (mm), as for 3F-G.
W3JK <- 50; H3JK <- 58

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, the fit band, the ULM box, another label/leader or the
# panel edge. Works in inches at the final page size with real Arial metrics.
# p: the finished plot without labels; pts: all plotted points (x, y);
# lab: points to label (x, y, label); box: the ULM score box as drawn by
# annotate("label", hjust = 0.5, vjust = 1), given as list(x, y, label,
# lineheight, pad_pt). Several placement orders are tried (fixed seed) and the
# arrangement with the shortest total leader length is kept. Stops if no
# overlap-free arrangement exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         box = NULL, r_in = 0.055, pad_in = 0.06, seg_pad_in = 0.015,
                         n_orders = 40) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- cbind(X(pts$x), Y(pts$y))

  # fit band (from geom_smooth), in inches
  sm <- b$data[[which(sapply(p$layers, function(l) inherits(l$geom, "GeomSmooth")))]]
  band <- data.frame(x = X(sm$x), lo = Y(sm$ymin) - pad_in, hi = Y(sm$ymax) + pad_in)
  band_hits_rect <- function(r) {
    if (r[2] < min(band$x) || r[1] > max(band$x)) return(FALSE)
    sx <- seq(max(r[1], min(band$x)), min(r[2], max(band$x)), length.out = 30)
    any(approx(band$x, band$hi, sx)$y >= r[3] & approx(band$x, band$lo, sx)$y <= r[4])
  }
  band_hits_seg <- function(a, c) {
    s <- seq(0, 1, length.out = 60)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    i <- sx >= min(band$x) & sx <= max(band$x)
    any(i) && any(sy[i] >= approx(band$x, band$lo, sx[i])$y & sy[i] <= approx(band$x, band$hi, sx[i])$y)
  }
  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }
  boxr <- NULL
  if (!is.null(box)) {
    bg <- grid::textGrob(box$label, gp = grid::gpar(fontfamily = family, fontsize = fontsize, lineheight = box$lineheight))
    bw <- grid::convertWidth(grid::grobWidth(bg), "in", TRUE) + 2 * box$pad_pt / 72
    bh <- grid::convertHeight(grid::grobHeight(bg), "in", TRUE) + 2 * box$pad_pt / 72
    boxr <- c(X(box$x) - bw / 2, X(box$x) + bw / 2, Y(box$y) - bh, Y(box$y)) + c(-1, 1, -1, 1) * pad_in
  }

  # all overlap-free candidate positions for one label, nearest first, ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((P[, 1] - a[1])^2 + (P[, 2] - a[2])^2) < 2.2 * r_in # own marker and markers touching it
    others <- P[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.18, 3.5, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u # leader starts outside the marker cluster
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        if (band_hits_rect(rp) || band_hits_seg(s0, c0)) next
        if (!is.null(boxr) && (rects_overlap(rp, boxr) || seg_hits_rect(s0, c0, boxr))) next
        out[[length(out) + 1]] <- list(a = a, s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  # The greedy pass above takes the nearest fitting position for each label in
  # turn and never backtracks, so it fails on dense panels where each label has
  # only a handful of candidates (3J-K: 856 points leave 6-11 positions each).
  # Fall back to an exhaustive depth-first search, most-constrained label first.
  # Candidates are generated in increasing distance, so the running total of the
  # best arrangement so far prunes the rest of each list.
  if (is.null(best)) {
    ord <- order(lengths(cand))
    bsol <- NULL; bd <- Inf
    rec <- function(j, placed, dsum) {
      if (dsum >= bd) return(invisible(NULL))
      if (j > length(ord)) {
        bsol <<- placed; bd <<- dsum
        return(invisible(NULL))
      }
      k <- ord[j]
      for (cd in cand[[k]]) {
        if (dsum + cd$d >= bd) break
        if (fits(cd, placed)) {
          pl <- placed
          pl[[as.character(k)]] <- cd
          rec(j + 1, pl, dsum + cd$d)
        }
      }
      invisible(NULL)
    }
    rec(1, list(), 0)
    if (!is.null(bsol)) best <- list(placed = bsol, total = bd)
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  # back to data units; the leader runs from the marker edge to just short of the text
  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}

ulm_dir <- file.path(FCGL_REPO, "results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/ulm_followup")

jk_edges <- read.csv(file.path(ulm_dir, "ULM_matched_lipid_edges.csv"))
jk_summary <- read.csv(file.path(ulm_dir, "ULM_summary.csv"))

jk_panels <- list(
  female = list(
    code = "3J", title = "Female", col = "#D54D48",
    labels = c("Cer(18:0;O2/19:0)", "Cer(18:0;O2/16:0)", "PS(20:4_22:6)")
  ),
  # 3K: the KO run calls the SM 39:1;O2 peak SM 18:1;O2/21:0, a name the
  # 22 December deduplication (Workflow 49) removed from the FCG lipidome. The
  # RT-checked crosswalk (Workflow 50, docs/corrections/2026-12-21_duplicate_
  # lipid_features.md) gives that peak its FCG name, SM 17:1;O2/22:0, which is
  # what the saved edge table now carries and what the canonical renderer
  # (scripts/reports/saved_panels_networks.R) labels.
  male = list(
    code = "3K", title = "Male", col = "#526FB1",
    labels = c("Cer(18:1;O2/26:4)", "SM(17:1;O2/22:0)", "TG(16:0_18:1_24:5)")
  )
)

# "a x 10^b" as plotmath, for small p values
fmt_p <- function(p) {
  if (p >= 0.001) {
    return(sprintf("'%s'", formatC(p, format = "f", digits = 3)))
  }
  e <- floor(log10(p))
  sprintf("%s %%*%% 10^%d", formatC(p / 10^e, format = "f", digits = 2), as.integer(e))
}

for (sx in names(jk_panels)) {
  pn <- jk_panels[[sx]]
  contrast <- paste0(sx, "_KO_vs_WT")

  pts <- jk_edges %>%
    filter(reference_universe == "full", contrast == !!contrast, reference_set == sx)
  st <- jk_summary %>%
    filter(
      reference_universe == "full", contrast == !!contrast, reference_set == sx,
      primary_comparison
    )
  stopifnot(nrow(st) == 1, nrow(pts) == st$n_matched_lipids, nrow(pts) == 755)

  # check: ULM recomputed from the plotted points equals the saved score
  ulm_check <- run_ulm(
    matrix(pts$t, dimnames = list(pts$canonical_lipid, sx)),
    data.frame(source = "Cyp2c38", target = pts$canonical_lipid, mor = pts$reference_r),
    minsize = 2
  )
  stopifnot(abs(ulm_check$score - st$ULM_score) < 1e-8)

  lab <- pts %>% filter(canonical_lipid %in% pn$labels)
  stopifnot(nrow(lab) == length(pn$labels))

  # score only, as in 3F-G; report the wild-bootstrap p (st$bootstrap_p_KO_only)
  # in the figure legend
  box_lab <- sprintf("ULM score\n%s", signif(st$ULM_score, 2))
  # gene name in black: red/blue in 3J-K mean the sex of the mice, whereas in
  # 3C-G they mark each gene's sex bias (Cyp2c38 = red there)
  gene_md <- "<i>Cyp2c38</i>"

  p <- ggplot(pts, aes(x = reference_r, y = t)) +
    geom_point(colour = pn$col, size = 0.8, shape = 16) +
    geom_smooth(
      method = "lm", formula = y ~ x,
      colour = "grey35", fill = "grey55", alpha = 0.55, linewidth = 0.3
    ) +
    annotate(
      "label",
      x = 0.7, y = 4.3, label = box_lab, hjust = 0.5, vjust = 1,
      size = pt(FCG$annot_small), family = "Arial", lineheight = 0.95,
      label.r = unit(0, "pt"), label.padding = unit(2, "pt")
    ) +
    scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1", "", "0", "", "1")) +
    scale_y_continuous(breaks = c(-4, -2, 0, 2, 4), labels = c("\u22124", "", "0", "", "4")) +
    coord_cartesian(xlim = c(-1, 1), ylim = c(-4.4, 4.4), clip = "off") +
    labs(
      x = paste0(gene_md, " in vivo association<br>(correlation coefficient)"),
      y = paste0(gene_md, " in vivo ", tolower(pn$title), "<br>knockout effect (t-value)")
    ) +
    fcgl_theme() +
    theme(
      # axis titles 20% below the house size: these four scatters carry
      # two-line italic titles on a 50 mm panel, which crowd the tick labels
      axis.title.x = element_markdown(lineheight = 1.1, size = FCG$axis_title * 0.8),
      axis.title.y = element_markdown(lineheight = 1.1, size = FCG$axis_title * 0.8)
    )

  # overlap-free labels and leader lines (see place_labels above)
  lp <- place_labels(
    p, data.frame(x = pts$reference_r, y = pts$t),
    data.frame(x = lab$reference_r, y = lab$t, label = lab$canonical_lipid),
    width = W3JK / 25.4, height = H3JK / 25.4, fontsize = FCG$annot_small,
    # clearances are absolute (inches), so they scale with the panel. More
    # placement orders than 3F-G: 856 points leave few gaps, and shrinking the
    # axis titles enlarged the panel enough that the old 150 orders failed.
    r_in = 0.010, pad_in = 0.010, seg_pad_in = 0.003, n_orders = 600,
    box = list(x = 0.7, y = 4.3, label = box_lab, lineheight = 0.95, pad_pt = 2)
  )
  p <- p +
    geom_segment(data = lp, aes(x = x, y = y, xend = sx, yend = ly), colour = pn$col, linewidth = 0.25) +
    geom_text(
      data = lp, aes(x = lx, y = ly, label = label, hjust = hjust),
      colour = pn$col, size = pt(FCG$annot_small), family = "Arial", vjust = 0.5
    )

  fcgl_save(p, sprintf("Fig%s_Cyp2c38_KO_concordance_%s.pdf", pn$code, sx), W3JK, H3JK)
}
