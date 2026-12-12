### Figure S12 panels ###
#
# COSMOS+ TF-to-lipid route network.
#
# Sections in this file:
#   S12B
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S12A.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS12*.pdf, assembled into
# supp_figures/FigureS12.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S12 - COSMOS+ TF-to-lipid route network with knockdown tests (S12B) ###
#
# Subnetwork of the signed, directed COSMOS+/MOON Factor 1 TF-to-lipid network
# (expanded-species PKN, currency policy v2, cutoffs 0.75/0.75; four scoring
# layers: 138 edges / 94 nodes; six-layer sensitivity: 177 edges / 117 nodes)
# containing the routes behind the five prespecified knockdown designs
# (docs/cosmos_factor1_ko_validation_targets.md):
#   best-supported route  (Nr2f1 | Nr4a2) -> Rxra -> Pld1 -> PA(16:0_18:2),
#                         PA(16:1_18:2), PA(18:1_18:2)   (MOON layers 4-3-2-0)
#   Pld2 alternative      Hoxa10 -> (Ednra | Ptger3) -> Gnai1 -| Pld2 -> PA3
#                         (six-layer sensitivity only; the only inhibitory edge)
#   Cebpb -> Pld1         source-corrected literature extension that replaces the
#                         fitted Cebpa -> Pld1 edge; unscored (no MOON score/layer)
#   Mapk1 -> Pla2g4a -> LPC(18:0), LPC(18:0/0:0)  (the Gata6 -> Mapk1 prefix is
#                         excluded by the source audit and not drawn)
# The catalyst-specific reaction instances (MOON layer 1) are collapsed into the
# enzyme -> lipid edges. Columns = MOON scoring layer. Node shapes as Fig. 3B
# (TF: ellipse with grey outline; gene: ellipse; lipid: rectangle). Colour: genes
# and TFs = sign of the inferred MOON score (Factor 1 is oriented testes-positive,
# so positive = testes-associated, blue); lipids = sign of the FCG gonadal t
# (Testes vs Ovaries, Table S1; agrees with the Factor 1 weight sign); Cebpb is
# grey (not scored). Knockdown designs (orange ring = knocked-down gene; orange
# edge = segment tested): Pld1, Pld1 + Pld2, Rxra, Cebpb, Pla2g4a. The Rxra and
# Cebpb designs failed their prespecified check (Pld1 log2FC +0.10 and +0.42 in
# the knockdown; values as reported in the manuscript Results, no source data
# file in the analysis repository), so Rxra -> Pld1 and Cebpb -> Pld1 are drawn
# as tested, not supported (grey dashed, cross). The lipid outcomes of the
# enzyme knockdowns are not available, so those edges are marked only as tested.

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
## ---------------------------------------------------------------------------

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggforce)

cm_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/causal_modelling/factor1_tf_to_lipid_expanded_species"
f1_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis"
panel_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels"

col_f <- "#E54141"; col_m <- "#4173D8"; col_na <- "#9a9a9a"
col_kd <- "#E8890C"; col_six <- "#a8a8a8"; col_no <- "#8c8c8c"

read_net <- function(layers) {
  a <- file.path(cm_dir, sprintf("currency_v2_expanded_layers%d_lower_thresholds/expanded_network_audit", layers))
  s <- read.csv(file.path(a, "network_labeled_SIF.csv"))
  at <- read.csv(file.path(a, "network_labeled_ATT.csv"))
  at$label[at$chemical_id %in% "CHEBI:73858"] <- "LPC(18:0/0:0)" # frozen ChEBI alias of LPC(18:0/0:0)
  s$src <- at$label[match(s$source, at$node_id)]
  s$tgt <- at$label[match(s$target, at$node_id)]
  # collapse catalyst-specific reaction instances (layer 1) into enzyme -> lipid edges
  inst <- at$node_type == "enzyme_reaction_instance"
  cat_of <- setNames(sub("^Gene__", "", at$catalysts[inst]), at$node_id[inst])
  s$src[s$source %in% names(cat_of)] <- cat_of[s$source[s$source %in% names(cat_of)]]
  s <- s[!s$target %in% names(cat_of), ]
  list(sif = unique(s[, c("src", "interaction", "tgt")]), att = at)
}
n4 <- read_net(4); n6 <- read_net(6)
stopifnot(nrow(read.csv(file.path(cm_dir, "currency_v2_expanded_layers4_lower_thresholds/network_SIF.csv"))) == 138)

pa3 <- c("PA(16:0_18:2)", "PA(16:1_18:2)", "PA(18:1_18:2)")
lpc18 <- c("LPC(18:0)", "LPC(18:0/0:0)")
# drawn edges; fitted = present in the four-layer network; six = six-layer only
edges <- bind_rows(
  data.frame(src = c("Nr2f1", "Nr4a2"), tgt = "Rxra"),
  data.frame(src = "Rxra", tgt = "Pld1"),
  data.frame(src = "Pld1", tgt = pa3),
  data.frame(src = "Hoxa10", tgt = c("Ednra", "Ptger3")),
  data.frame(src = c("Ednra", "Ptger3"), tgt = "Gnai1"),
  data.frame(src = "Gnai1", tgt = "Pld2"),
  data.frame(src = "Pld2", tgt = pa3),
  data.frame(src = "Mapk1", tgt = "Pla2g4a"),
  data.frame(src = "Pla2g4a", tgt = lpc18)
)
k4 <- paste(n4$sif$src, n4$sif$tgt); k6 <- paste(n6$sif$src, n6$sif$tgt)
edges$key <- paste(edges$src, edges$tgt)
stopifnot(all(edges$key %in% k6)) # every drawn fitted edge is in the six-layer network
edges$in4 <- edges$key %in% k4
edges$sign <- n6$sif$interaction[match(edges$key, k6)]
stopifnot(all(edges$in4[!edges$src %in% c("Hoxa10", "Ednra", "Ptger3", "Gnai1", "Pld2")]),
  !any(edges$in4[edges$src %in% c("Hoxa10", "Ednra", "Ptger3", "Gnai1", "Pld2")]),
  edges$sign[edges$key == "Gnai1 Pld2"] == -1, sum(edges$sign == -1) == 1,
  "Cebpa Pld1" %in% k4) # fitted Cebpa edge that the corrected Cebpb extension replaces
edges <- bind_rows(edges, data.frame(src = "Cebpb", tgt = "Pld1", key = "Cebpb Pld1", in4 = FALSE, sign = 1))
edges$kind <- case_when(
  edges$src %in% c("Rxra", "Cebpb") & edges$tgt == "Pld1" ~ "unsupported",
  edges$src %in% c("Pld1", "Pld2", "Pla2g4a") ~ "tested",
  !edges$in4 ~ "six",
  TRUE ~ "fitted"
)

# nodes: x = MOON layer column, y = row (inches)
xc <- c(`5` = 0.45, `4` = 1.40, `3` = 2.35, `2` = 3.30, `0` = 4.55)
nodes <- tribble(
  ~node, ~type, ~col, ~y,
  "Nr2f1", "TF", "4", 3.55,
  "Nr4a2", "TF", "4", 3.05,
  "Rxra", "TF", "3", 3.30,
  "Cebpb", "TF", "3", 2.62,
  "Pld1", "gene", "2", 3.05,
  "Hoxa10", "TF", "5", 1.80,
  "Ednra", "gene", "4", 2.05,
  "Ptger3", "gene", "4", 1.55,
  "Gnai1", "gene", "3", 1.80,
  "Pld2", "gene", "2", 2.05,
  "Mapk1", "gene", "3", 0.75,
  "Pla2g4a", "gene", "2", 0.75,
  "PA(16:0_18:2)", "lipid", "0", 3.15,
  "PA(16:1_18:2)", "lipid", "0", 2.65,
  "PA(18:1_18:2)", "lipid", "0", 2.15,
  "LPC(18:0)", "lipid", "0", 1.00,
  "LPC(18:0/0:0)", "lipid", "0", 0.50
)
nodes$x <- xc[nodes$col]
nodes$kd <- nodes$node %in% c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a")
stopifnot(setequal(nodes$node, c(edges$src, edges$tgt)))
att6 <- n6$att[n6$att$node_type != "enzyme_reaction_instance", ]
nodes$moon <- att6$moon_score[match(nodes$node, att6$label)]
nodes$level <- att6$level[match(nodes$node, att6$label)]
# MOON layer of every fitted gene/TF matches its column
stopifnot(with(nodes[nodes$type != "lipid" & nodes$node != "Cebpb", ], all(level == as.numeric(col))),
  is.na(nodes$moon[nodes$node == "Cebpb"]), !"Cebpb" %in% att6$label)
lip_t <- read.csv(file.path(f1_dir, "supplementary_tables/TableS1_FCG_lipids_as_run.csv"), check.names = FALSE)
nodes$t <- lip_t[["Testes vs Ovaries_tval"]][match(nodes$node, lip_t$ID)]
lw <- att6$factor1_weight[match(nodes$node, att6$label)]
stopifnot(with(nodes[nodes$type == "lipid", ], !anyNA(t) & all(sign(t) == sign(lw[nodes$type == "lipid"]))))
nodes$fill <- ifelse(nodes$type == "lipid", ifelse(nodes$t > 0, col_m, col_f),
  ifelse(is.na(nodes$moon), col_na, ifelse(nodes$moon > 0, col_m, col_f)))

ea <- 0.30; eb <- 0.105 # ellipse half-axes (in)
ra <- 0.43; rb <- 0.10 # lipid box half-sizes (in)
half <- function(n) if (nodes$type[nodes$node == n] == "lipid") c(ra, rb) else c(ea, eb)
trim <- function(n, dx, dy, gap = 0.02) { # distance from node centre to its border along (dx, dy)
  h <- half(n); u <- sqrt(dx^2 + dy^2)
  d <- if (nodes$type[nodes$node == n] == "lipid") min(h[1] / abs(dx / u), h[2] / abs(dy / u)) else 1 / sqrt((dx / u / h[1])^2 + (dy / u / h[2])^2)
  d + gap
}
seg <- do.call(rbind, lapply(seq_len(nrow(edges)), function(i) {
  a <- nodes[nodes$node == edges$src[i], ]; b <- nodes[nodes$node == edges$tgt[i], ]
  dx <- b$x - a$x; dy <- b$y - a$y; u <- sqrt(dx^2 + dy^2)
  s0 <- trim(a$node, dx, dy); s1 <- trim(b$node, -dx, -dy, gap = (if (edges$sign[i] < 0) 0.035 else 0.03) + if (b$kd) 0.045 else 0)
  data.frame(edges[i, ], x = a$x + dx / u * s0, y = a$y + dy / u * s0,
    xend = b$x - dx / u * s1, yend = b$y - dy / u * s1, ux = dx / u, uy = dy / u)
}))
seg$colour <- c(fitted = "black", six = col_six, tested = col_kd, unsupported = col_no)[seg$kind]
seg$lty <- ifelse(seg$kind == "unsupported", "22", "solid")
seg$lwd <- ifelse(seg$kind == "tested", 0.75, 0.45)
act <- filter(seg, sign > 0); inh <- filter(seg, sign < 0)
# inhibition bar perpendicular to the edge at its end
bar <- inh %>% mutate(bx = xend - uy * 0.06, by = yend + ux * 0.06, bxe = xend + uy * 0.06, bye = yend - ux * 0.06)
# crosses and knockdown readouts on the unsupported edges
uns <- seg %>% filter(kind == "unsupported") %>%
  mutate(mx = (x + xend) / 2, my = (y + yend) / 2,
    lab = c("Rxra Pld1" = "Rxra KD: Pld1 log2FC +0.10", "Cebpb Pld1" = "Cebpb KD: Pld1 log2FC +0.42")[key])

lips <- filter(nodes, type == "lipid"); genes <- filter(nodes, type != "lipid")
W <- 5.15; H <- 4.95
fs <- 7 # pt
pS6B <- ggplot() +
  annotate("text", x = xc, y = 3.98, label = c("Layer 5", "Layer 4", "Layer 3", "Layer 2", "Layer 0 (measured)"), size = fs / .pt, family = "Arial", colour = "grey35") +
  annotate("text", x = mean(xc[c("5", "2")]), y = 1.25, label = "six-layer sensitivity only", size = (fs - 0.5) / .pt,
    family = "Arial", colour = "grey45", fontface = "plain") +
  geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend, colour = colour, linetype = lty, linewidth = lwd)) +
  geom_segment(data = act, aes(x = xend - ux * 0.07, y = yend - uy * 0.07, xend = xend, yend = yend, colour = colour),
    linewidth = 0.3, arrow = arrow(length = unit(0.06, "in"), type = "closed", angle = 22)) +
  geom_segment(data = bar, aes(x = bx, y = by, xend = bxe, yend = bye, colour = colour), linewidth = 0.6) +
  geom_point(data = uns, aes(x = mx, y = my), shape = 21, size = 3.2, fill = "white", colour = col_no, stroke = 0.4) +
  geom_text(data = uns, aes(x = mx, y = my), label = "×", size = pt(FCG$annot_small), family = "Arial", fontface = "bold", colour = "black") +
  geom_text(data = uns, aes(x = ifelse(key == "Rxra Pld1", mx + 0.05, xc[["3"]]), y = ifelse(key == "Rxra Pld1", my + 0.16, 2.40),
    label = lab, hjust = ifelse(key == "Rxra Pld1", 0, 0.5)), size = (fs - 0.5) / .pt, family = "Arial", colour = "grey20") +
  # knockdown rings
  geom_ellipse(data = filter(genes, kd), aes(x0 = x, y0 = y, a = ea + 0.035, b = eb + 0.035, angle = 0),
    fill = NA, colour = col_kd, linewidth = 0.7) +
  geom_tile(data = lips, aes(x = x, y = y, fill = fill), width = 2 * ra, height = 2 * rb, colour = NA) +
  geom_text(data = lips, aes(x = x, y = y, label = node), colour = "white", size = fs / .pt, family = "Arial") +
  geom_ellipse(data = genes, aes(x0 = x, y0 = y, a = ea, b = eb, angle = 0, fill = fill,
    colour = ifelse(type == "TF", "#999999", NA)), linewidth = 0.5) +
  geom_text(data = genes, aes(x = x, y = y, label = node), colour = "white", size = fs / .pt, family = "Arial", fontface = "italic") +
  scale_colour_identity() + scale_fill_identity() + scale_linetype_identity() + scale_linewidth_identity() +
  coord_fixed(xlim = c(0, W), ylim = c(-0.95, 4.1), expand = FALSE, clip = "off") +
  theme_void(base_family = "Arial")

# legend (drawn in data coordinates below the network)
ly <- c(-0.05, -0.33, -0.61, -0.89)
lx1 <- 0.12; lx2 <- 1.55; lx3 <- 3.30
leg_seg <- data.frame(
  x = c(lx2, lx2, lx2, lx3, lx3), xend = c(lx2, lx2, lx2, lx3, lx3) + 0.32, y = c(ly[1], ly[2], ly[3], ly[1], ly[2]),
  colour = c("black", "black", col_six, col_kd, col_no), lty = c("solid", "solid", "solid", "solid", "22"),
  lwd = c(0.45, 0.45, 0.45, 0.75, 0.45), sign = c(1, -1, 1, 1, 1),
  label = c("Activation", "Inhibition", "Six-layer network only", "Tested by knockdown", "Tested, not supported")
)
pS6B <- pS6B +
  geom_ellipse(data = data.frame(x = lx1 + 0.15, y = ly[1:2], tf = c(TRUE, FALSE)),
    aes(x0 = x, y0 = y, a = 0.14, b = 0.07, angle = 0, colour = ifelse(tf, "#999999", NA)), fill = "grey55", linewidth = 0.5) +
  annotate("tile", x = lx1 + 0.15, y = ly[3], width = 0.28, height = 0.13, fill = "grey55") +
  geom_ellipse(data = data.frame(x = lx1 + 0.15, y = ly[4]), aes(x0 = x, y0 = y, a = 0.14, b = 0.07, angle = 0),
    fill = "white", colour = col_kd, linewidth = 0.7) +
  annotate("text", x = lx1 + 0.36, y = ly, hjust = 0, size = fs / .pt, family = "Arial",
    label = c("TF", "Gene", "Lipid", "Knocked down")) +
  geom_segment(data = leg_seg[leg_seg$sign > 0, ], aes(x = x, y = y, xend = xend, yend = y, colour = colour, linetype = lty, linewidth = lwd)) +
  geom_segment(data = leg_seg[leg_seg$sign > 0, ], aes(x = xend - 0.07, y = y, xend = xend, yend = y, colour = colour),
    linewidth = 0.3, arrow = arrow(length = unit(0.06, "in"), type = "closed", angle = 22)) +
  geom_segment(data = leg_seg[leg_seg$sign < 0, ], aes(x = x, y = y, xend = xend, yend = y), linewidth = 0.45) +
  annotate("segment", x = lx2 + 0.32, xend = lx2 + 0.32, y = ly[2] - 0.06, yend = ly[2] + 0.06, linewidth = 0.6) +
  annotate("point", x = lx3 + 0.16, y = ly[2], shape = 21, size = 3.2, fill = "white", colour = col_no, stroke = 0.4) +
  annotate("text", x = lx3 + 0.16, y = ly[2], label = "×", size = pt(FCG$annot_small), family = "Arial", fontface = "bold") +
  geom_text(data = leg_seg, aes(x = xend + 0.08, y = y, label = label), hjust = 0, size = fs / .pt, family = "Arial") +
  annotate("text", x = lx2, y = ly[4], hjust = 0, size = fs / .pt, family = "Arial", label = "Literature extension (unscored):") +
  annotate("text", x = lx2 + 1.62, y = ly[4], hjust = 0, size = fs / .pt, family = "Arial", fontface = "italic", label = "Cebpb") +
  annotate("text", x = lx3, y = ly[3], hjust = 0, size = fs / .pt, family = "Arial", label = "♂-biased", colour = col_m) +
  annotate("text", x = lx3 + 0.7, y = ly[3], hjust = 0, size = fs / .pt, family = "Arial", label = "♀-biased", colour = col_f) +
  annotate("text", x = lx3 + 1.4, y = ly[3], hjust = 0, size = fs / .pt, family = "Arial", label = "unscored", colour = col_na)

ggsave(file.path(panel_dir, "FigS12B_cosmos_TF_lipid_route_network.pdf"), pS6B,
  width = 5.8369, height = 5.7296, units = "in", device = cairo_pdf
)


### Fig. S12 - Assemble full figure (supp_figures/FigureS12.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S12"))
