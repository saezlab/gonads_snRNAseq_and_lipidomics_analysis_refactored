### Figure 4 panels ###
#
# Sections in this file:
#   Fig. 4 - PC PP hepatocyte nuclei proportions
#   Fig. 4 - RNA FISH zonation proportions (4B)
#   Fig. 4 - Gonadal sex bias vs zonation bias (snRNA-seq hepatocytes)
#   Fig. 4 - Xenium sex bias vs zonation bias plot
#   Fig. 4 - MALDI sex bias vs zonation bias (4H)
#
# 4E-G and 4I-J are images/schematics (not plotted in R). 4B pairs the FISH
# images with the quantification plotted below.
#
# Supplementary panels are in figure_s*.R. Each section loads its own libraries
# and data, so every section can be run on its own. There is no shared preamble.


### Fig. 4 - PC PP hepatocyte nuclei proportions ###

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

library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci"

fcg_heps <- readRDS(file.path(dir, "pcppheps_score.rds"))

stopifnot("zonation_type_score" %in% colnames(fcg_heps[[]]))
stopifnot(all(c("sample_name", "gonadal_type") %in% colnames(fcg_heps[[]])))

sex_zone_cols <- c(
  "FPP" = "#ff6969", # light red
  "FPC" = "#bf2e2e", # dark red
  "MPC" = "#205cbc", # dark blue
  "MPP" = "#7ba7ff" # light blue
)
# Bottom-to-top order of the rows, matching the published panel.
zone_levels <- c("MPP", "MPC", "FPC", "FPP")
zone_labels <- c(
  MPP = "Periportal \u2642", MPC = "Pericentral \u2642",
  FPC = "Pericentral \u2640", FPP = "Periportal \u2640"
)

# Unassigned nuclei are NA under the score, where the two-marker rule used the
# string "Unassigned". Comparing NA with == yields NA, which would silently
# propagate into mean() and return NA for every sample, so test explicitly.
md <- fcg_heps[[]]
md$zonation_type <- ifelse(is.na(md$zonation_type_score),
  "Unassigned", as.character(md$zonation_type_score)
)

props <- md %>%
  group_by(sample_name, gonadal_type) %>%
  summarise(
    n_nuclei = n(),
    prop_pc = mean(zonation_type == "Pericentral"),
    prop_pp = mean(zonation_type == "Periportal"),
    prop_unassig = mean(zonation_type == "Unassigned"),
    .groups = "drop"
  )

heps_long <- props %>%
  mutate(
    FPP = ifelse(gonadal_type == "Ovaries", prop_pp, NA),
    FPC = ifelse(gonadal_type == "Ovaries", prop_pc, NA),
    MPC = ifelse(gonadal_type == "Testes", prop_pc, NA),
    MPP = ifelse(gonadal_type == "Testes", prop_pp, NA)
  ) %>%
  pivot_longer(c(FPP, FPC, MPC, MPP), names_to = "sex_zone", values_to = "proportion") %>%
  filter(!is.na(proportion)) %>%
  mutate(sex_zone = factor(sex_zone, levels = zone_levels))

# Expected (43 animals, medians): FPP 0.411  FPC 0.479  MPC 0.397  MPP 0.409
stopifnot(nrow(distinct(heps_long, sample_name)) == 43)

## ---- between-sex tests (as in the Results text) ----------------------------
# Females vs males for each zone: pericentral (FPC vs MPC) and periportal
# (FPP vs MPP); two-sided unpaired Wilcoxon, 21 vs 22 animals.
# Score-based assignment: PC p = 1.1e-06 (females higher; medians 0.48 vs 0.40),
# PP p = 0.62 (medians 0.41 vs 0.41).
# (Previous panel showed within-sex PP vs PC tests: ovaries 1.6e-07, testes 0.57.)
p_zone_for <- function(col) {
  stats::wilcox.test(props[[col]][props$gonadal_type == "Ovaries"],
                     props[[col]][props$gonadal_type == "Testes"])$p.value
}
p_pc <- p_zone_for("prop_pc")
p_pp <- p_zone_for("prop_pp")
# plotmath labels so small p-values print as "1.1 x 10^-6" (as in the Results text)
fmt_p <- function(p) {
  if (p >= 0.01) return(sprintf("italic(p)~'='~'%.2f'", p))
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("italic(p)~'='~'%.1f'%%*%%10^%d", m, e)
}
message("PC female vs male ", fmt_p(p_pc), " | PP female vs male ", fmt_p(p_pp))

## ---- panel ------------------------------------------------------------------
# Styled to match the published Fig. 4A (the part right of the cartoon): no row
# labels (the cartoon carries them), proportion axis on top with ticks at 0.2-0.6
# (0.1 steps), rotated p-values to the right of each bracket, and a plot area of
# ~1.0 x 1.85 in (aspect ratio 1.85), measured from the manuscript page.
# Brackets are drawn with annotate() in data coordinates: x is the discrete row
# index (MPP = 1 ... FPP = 4), y the proportion. clip = "off" lets the p-value
# labels sit outside the panel.
x_limits <- c(0.26, 0.68) # cropped to the data (min 0.28) and brackets
bracket_x <- 0.585   # inner bracket (PC: rows 2-3)
bracket_x2 <- 0.650  # outer bracket (PP: rows 1-4)
tick <- 0.012
stopifnot(max(heps_long$proportion) < bracket_x - tick)

add_bracket <- function(lo, hi, label, bracket_x) {
  list(
    annotate("segment", x = lo, xend = hi, y = bracket_x, yend = bracket_x, linewidth = 0.3),
    annotate("segment", x = lo, xend = lo, y = bracket_x, yend = bracket_x - tick, linewidth = 0.3),
    annotate("segment", x = hi, xend = hi, y = bracket_x, yend = bracket_x - tick, linewidth = 0.3),
    # angle = -90 reads top to bottom; vjust = 0 puts the text baseline on the
    # anchor so the label sits right of the bracket instead of on it.
    annotate("text",
      x = (lo + hi) / 2, y = bracket_x + 0.008, label = label,
      angle = -90, size = 6 / .pt, family = "Arial", hjust = 0.5, vjust = 0, parse = TRUE
    )
  )
}

p_combined <- ggplot(heps_long, aes(x = sex_zone, y = proportion, fill = sex_zone)) +
  geom_boxplot(outlier.shape = NA, color = "black", width = 0.55, linewidth = 0.3) +
  geom_point(
    color = "black", size = 0.8,
    position = position_jitter(width = 0.12, height = 0, seed = 1)
  ) +
  add_bracket(2, 3, fmt_p(p_pc), bracket_x) + # pericentral: MPC (2) to FPC (3)
  add_bracket(1, 4, fmt_p(p_pp), bracket_x2) + # periportal:  MPP (1) to FPP (4)
  scale_fill_manual(values = sex_zone_cols) +
  scale_y_continuous(
    position = "right", breaks = c(0.3, 0.4, 0.5, 0.6),
    limits = x_limits, expand = c(0, 0)
  ) +
  coord_flip(clip = "off") +
  labs(y = "Proportion of hepatocyte\nnuclei per sample", x = NULL) +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    legend.position  = "none",
    aspect.ratio     = 1.85,
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    axis.text.x.top  = element_text(size = 7, colour = "black"),
    axis.title.x.top = element_text(size = 7, margin = margin(b = 3)),
    axis.line        = element_line(linewidth = 0.3),
    axis.ticks.x     = element_line(linewidth = 0.3),
    plot.margin      = margin(4, 16, 4, 4)
  )

ggsave(
  filename = file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels", "Fig4A_PC_PP_nuclei_proportions.pdf"),
  plot = p_combined,
  width = 1.35, height = 2.4, units = "in",
  device = cairo_pdf
)

# Per-animal table behind the panel, for the source-data file.
write.csv(
  heps_long %>%
    select(sample_name, gonadal_type, n_nuclei, sex_zone, proportion) %>%
    arrange(gonadal_type, sample_name, sex_zone),
  file.path(dir, "zonation_proportions_score_per_animal.csv"),
  row.names = FALSE
)


### Fig. 4 - RNA FISH zonation proportions (4B) ###
#
# Quantification of the same-section Cyp2e1 / Cyp2f2 RNA FISH segmentation:
# periportal and pericentral share of tissue area per core (6 cores, 3 per sex).
# The intermediate band is excluded, so the two zones do not sum to 100%.
# Points are individual cores; the vertical tick is the median.
#
# Colours are those of the segmented core images shown alongside (hue = sex,
# lightness = zone). NOTE: these are not the sex_zone_cols used by 4A above and
# by Figures 5 and 6 for the same four categories.

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

panel_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels"
src_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data"

# Final page size of this panel in the assembled figure (mm). The panel is drawn
# at this size, so the point sizes in fcgl_theme.R are the sizes that print.
W4B <- 42; H4B <- 50

fish4b <- read.csv(file.path(src_dir, "section2_zonation_long.csv")) %>%
  filter(zone != "intermediate")
stopifnot(
  nrow(fish4b) == 12, length(unique(fish4b$core)) == 6,
  all(table(fish4b$sex_zone) == 3),
  setequal(fish4b$sex_zone, c("MPP", "MPC", "FPP", "FPC"))
)

seg_cols4b <- c(
  "MPP" = "#9ecae1", # male periportal   - light blue
  "MPC" = "#08519c", # male pericentral  - dark blue
  "FPP" = "#fca8a0", # female periportal - light red
  "FPC" = "#a50f15" # female pericentral - dark red
)
# Bottom-to-top row order, matching 4A.
lv4b <- c("MPP", "MPC", "FPC", "FPP")
fish4b$sex_zone <- factor(fish4b$sex_zone, levels = lv4b)

med4b <- fish4b %>%
  group_by(sex_zone) %>%
  summarise(m = median(proportion_pct), .groups = "drop") %>%
  mutate(yi = as.numeric(sex_zone))

p4b <- ggplot(fish4b, aes(proportion_pct, sex_zone, colour = sex_zone)) +
  geom_point(size = 1.5) +
  # Median as a short vertical tick. Drawn as a line, not shape 124: a plotting
  # character is rendered as a text glyph in the device default font, which
  # pulls a non-Arial fallback into the panel.
  geom_linerange(
    data = med4b, aes(x = m, ymin = yi - 0.25, ymax = yi + 0.25, colour = sex_zone),
    linewidth = 0.5, inherit.aes = FALSE
  ) +
  scale_colour_manual(values = seg_cols4b) +
  scale_y_discrete(labels = c(MPP = "PP", MPC = "PC", FPC = "PC", FPP = "PP")) +
  scale_x_continuous(breaks = c(40, 45, 50), limits = c(36, 54)) +
  labs(x = "% tissue area", y = NULL) +
  fcgl_theme() +
  theme(
    legend.position = "none",
    # each row label takes the colour of its sex and zone
    axis.text.y = element_text(size = FCG$axis_text, colour = unname(seg_cols4b[lv4b])),
    axis.ticks.length = unit(1, "pt")
  )

fcgl_save(p4b, "Fig4B_fish_zonation_proportions.pdf", W4B, H4B, dir = panel_dir)


### Fig. 4 - Gonadal sex bias vs zonation bias (snRNA-seq hepatocytes) ###
#
# Regenerates 4C from the saved hepatocyte limma results (all 20,123 genes):
#   x: zonation bias, t for periportal vs pericentral (positive = periportal)
#   y: gonadal sex bias, t for ovaries vs testes (the saved testes_vs_ova t is
#      sign-reversed; positive = female/ovary-biased)
# Significance: BH FDR <= 0.05 within each contrast. Dashed lines sit midway
# between the largest non-significant and smallest significant |t|.
# t beyond +/-20 is drawn at +/-20.
# Content as in the 2026-11-20 PI-meeting redraw (plot_panels.py figure_4c):
# colour marks the 2,901 genes significant in BOTH contrasts (red/blue =
# ovary/testis bias, dark/light = pericentral/periportal); all other genes are
# grey. Layout and labelled genes (three per quadrant) as the current
# published panel.

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

ttop_file <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/ttop_full_long.csv"
counts_file <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/04_pericentral_and_periportal_hepatocyte_bias/fcg_zonation/Figure4C_gene_counts.csv"

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL) {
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
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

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

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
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
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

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

## ---- data ----
ttop <- read.csv(ttop_file)
zon <- ttop %>% filter(contrast == "portal_vs_Central") %>% select(gene, x = t, q_x = adj.P.Val)
sexb <- ttop %>% filter(contrast == "testes_vs_ova") %>% transmute(gene, y = -t, q_y = adj.P.Val)
d4c <- inner_join(zon, sexb, by = "gene")
stopifnot(nrow(d4c) == 20123, !any(duplicated(d4c$gene)))

d4c <- d4c %>%
  mutate(
    sig_x = q_x <= 0.05,
    sig_y = q_y <= 0.05,
    category = case_when(
      sig_y & sig_x & y > 0 & x < 0 ~ "Ovaries PC",
      sig_y & sig_x & y > 0 & x > 0 ~ "Ovaries PP",
      sig_y & sig_x & y < 0 & x < 0 ~ "Testes PC",
      sig_y & sig_x & y < 0 & x > 0 ~ "Testes PP",
      TRUE ~ "Other"
    ),
    xc = pmax(pmin(x, 20), -20),
    yc = pmax(pmin(y, 20), -20)
  )

# check against the saved gene counts (4,449 sex-biased; 2,901 dual: 1,539 PC, 1,362 PP)
cnt <- read.csv(counts_file)
stopifnot(
  sum(d4c$sig_y) == cnt$sex_biased,
  sum(d4c$sig_x & d4c$sig_y) == cnt$dual_bias,
  sum(d4c$sig_x & d4c$sig_y & d4c$x < 0) == cnt$PC,
  sum(d4c$sig_x & d4c$sig_y & d4c$x > 0) == cnt$PP
)

# FDR 0.05 boundaries (midway between largest non-significant and smallest significant |t|)
cut_x <- mean(c(max(abs(d4c$x[!d4c$sig_x])), min(abs(d4c$x[d4c$sig_x]))))
cut_y <- mean(c(max(abs(d4c$y[!d4c$sig_y])), min(abs(d4c$y[d4c$sig_y]))))

cols_4c <- c(
  "Ovaries PC" = "#bf2e2e", "Ovaries PP" = "#ff6969",
  "Testes PC" = "#205cbc", "Testes PP" = "#7ba7ff",
  "Other" = "#c8c8c8"
)
# grey points underneath the coloured ones
d4c <- d4c %>%
  mutate(category = factor(category, levels = c("Other", "Ovaries PP", "Testes PP", "Ovaries PC", "Testes PC"))) %>%
  arrange(category)

# three labelled genes per quadrant, as in the published panel
genes_4c <- c(
  "Tox" = "Ovaries PC", "Tafa2" = "Ovaries PC", "Cyp2c38" = "Ovaries PC",
  "Stambpl1" = "Ovaries PP", "Nipal1" = "Ovaries PP", "Setbp1" = "Ovaries PP",
  "Unc13b" = "Testes PC", "Snhg11" = "Testes PC", "Ces3a" = "Testes PC",
  "Ppp1r9a" = "Testes PP", "Trhde" = "Testes PP", "C9" = "Testes PP"
)
lab4c <- d4c %>% filter(gene %in% names(genes_4c))
stopifnot(
  nrow(lab4c) == length(genes_4c),
  all(as.character(lab4c$category) == genes_4c[lab4c$gene]) # each in its stated quadrant
)

# Final page size of this panel in the assembled figure (in). It was 165 x 165 mm
# with 16-20 pt type, placed at about 0.5 scale.
w4c <- 64 / 25.4
h4c <- 64 / 25.4

p4c <- ggplot(d4c, aes(x = xc, y = yc)) +
  geom_point(aes(colour = category), size = 0.55, shape = 16) +
  geom_vline(xintercept = c(-cut_x, cut_x), linetype = "dashed", linewidth = 0.25, colour = "grey20") +
  geom_hline(yintercept = c(-cut_y, cut_y), linetype = "dashed", linewidth = 0.25, colour = "grey20") +
  scale_colour_manual(values = cols_4c, guide = "none") +
  scale_x_continuous(breaks = c(-20, -10, 0, 10, 20), labels = c("−20", "", "0", "", "20")) +
  scale_y_continuous(breaks = c(-20, -10, 0, 10, 20), labels = c("−20", "", "0", "", "20")) +
  coord_cartesian(xlim = c(-20.5, 20.5), ylim = c(-20.5, 20.5), clip = "off") +
  labs(x = "Zonation bias (t-value)", y = "Gonadal sex bias (t-value)") +
  fcgl_theme() +
  theme(axis.title = element_text(size = FCG$axis_title, face = "bold"))

# italic gene labels, coloured by category. With 20,123 points there is no
# fully clear space near inner genes (e.g. Kitl), so: text never touches a
# coloured (significant) point, another label or another leader; leader lines
# may cross points but not labels; grey background points may lie under text.
hits4c <- d4c %>% filter(category != "Other")
lp4c <- place_labels(
  p4c, data.frame(x = hits4c$xc, y = hits4c$yc),
  data.frame(x = lab4c$xc, y = lab4c$yc, label = lab4c$gene),
  width = w4c, height = h4c, fontsize = FCG$annot_small, fontface = "italic",
  # clearances are absolute (inches), so they scale with the panel
  r_in = 0.010, pad_in = 0.012, seg_pad_in = 0.004, n_orders = 120,
  seg_pts = data.frame(x = 1e6, y = 1e6) # no point obstacles for leaders
)
lp4c$category <- lab4c$category[match(lp4c$label, lab4c$gene)]
p4c <- p4c +
  geom_segment(data = lp4c, aes(x = x, y = y, xend = sx, yend = ly, colour = category), linewidth = 0.25) +
  geom_text(
    data = lp4c, aes(x = lx, y = ly, label = label, hjust = hjust, colour = category),
    size = pt(FCG$annot_small), family = "Arial", fontface = "italic", vjust = 0.5
  )

fcgl_save(p4c, "Fig4C_gonadal_sex_vs_zonation_bias.pdf", w4c * 25.4, h4c * 25.4)


### Fig. 4 - Xenium sex bias vs zonation bias plot ###
#
# 4D: Xenium hepatocyte DE results for the gonadal-sex (gdg) panel genes.
#   x: zonation bias, logFC Portal_vs_Central (> 0 = periportal; PC on the left)
#   y: sex bias, -logFC All_Hepatocytes_Sex (> 0 = female/ovaries)
# Sheets are named explicitly: without sheet=, read_excel takes the first
# sheet (Central_vs_MidLobular / Central_Doublets), which are different tests.
# Signs checked on markers: Cyp2f2/Sds/Hal > 0 and Glul/Cyp2e1 < 0 on x;
# Xist/Cyp2b9 > 0 and Slco1a1 < 0 on y.
# Thresholds |logFC| > 0.5 (log2, ~1.4-fold) on both axes (dashed). Colour:
# dark/light red/blue = sex- and zonation-biased (PC/PP x ovaries/testes);
# mid red/blue = sex-biased only; dark/light grey = PC-/PP-biased only; grey =
# neither. Axes cover all 81 panel genes, none capped. Same format as 4H.

library(readxl)
library(readr)
library(dplyr)
library(ggplot2)
library(ggtext)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

xen_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/xenium"

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL) {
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
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)
  # label heights, allowing multi-line labels (lineheight 0.9)
  th <- sapply(lab$label, function(s) th1 * (1 + 0.9 * (lengths(strsplit(s, "\n")) - 1)))

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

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

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th[k] / 2, c0[2] + th[k] / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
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
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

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

## ---- data ----
dge <- read_excel(file.path(xen_dir, "DGE_hepatocytes_results.xlsx"), sheet = "Portal_vs_Central")
sex <- read_excel(file.path(xen_dir, "Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx"), sheet = "All_Hepatocytes_Sex")
panel <- read_csv(file.path(xen_dir, "FCGL_Xenium_Panel.csv"), show_col_types = FALSE)
gdg_genes <- unique(panel$Gene[panel$Reason == "gdg"])

thr <- 0.5
d4d <- inner_join(
  dge %>% transmute(gene = names, x = logfoldchanges),
  sex %>% transmute(gene = names, y = -logfoldchanges),
  by = "gene"
) %>%
  filter(gene %in% gdg_genes) %>%
  mutate(
    sig_x = abs(x) > thr,
    sig_y = abs(y) > thr,
    category = case_when(
      sig_x & sig_y & y > 0 & x < 0 ~ "Ovaries PC",
      sig_x & sig_y & y > 0 & x > 0 ~ "Ovaries PP",
      sig_x & sig_y & y < 0 & x < 0 ~ "Testes PC",
      sig_x & sig_y & y < 0 & x > 0 ~ "Testes PP",
      sig_y & y > 0 ~ "Ovaries only",
      sig_y & y < 0 ~ "Testes only",
      sig_x & x < 0 ~ "PC only",
      sig_x & x > 0 ~ "PP only",
      TRUE ~ "Other"
    )
  )
stopifnot(nrow(d4d) == 81, !any(duplicated(d4d$gene)))

xlim4d <- c(-5, 4)
ylim4d <- c(-4, 8.5)
stopifnot(all(d4d$x > xlim4d[1] & d4d$x < xlim4d[2]), all(d4d$y > ylim4d[1] & d4d$y < ylim4d[2]))

# colours as in 4H (MALDI)
cols_4d <- c(
  "Ovaries PC" = "#b7352f", "Ovaries PP" = "#ef6f66",
  "Testes PC" = "#2f5fb8", "Testes PP" = "#7fa6ff",
  "Ovaries only" = "#f5d0cc", "Testes only" = "#d3ddf7",
  "PC only" = "#dcdcdc", "PP only" = "#e8e8e8",
  "Other" = "#e8e8e8"
)
d4d <- d4d %>%
  mutate(category = factor(category, levels = c("Other", "PP only", "PC only", "Ovaries only", "Testes only", "Ovaries PP", "Testes PP", "Ovaries PC", "Testes PC"))) %>%
  arrange(category)

# three labelled genes per quadrant: the strongest (|x| + |y|) dual-biased genes
lab4d <- d4d %>%
  filter(category %in% c("Ovaries PC", "Ovaries PP", "Testes PC", "Testes PP")) %>%
  group_by(category) %>%
  slice_max(abs(x) + abs(y), n = 3, with_ties = FALSE) %>%
  ungroup()
bold4d <- c("Cyp2c38") # gene followed up in Fig. 3

# Final page size of this panel in the assembled figure (in).
w4d <- 56 / 25.4
h4d <- 59 / 25.4

minus <- function(v) sub("^-", "\u2212", format(v, trim = TRUE))
p4d <- ggplot(d4d, aes(x = x, y = y)) +
  geom_vline(xintercept = c(-thr, thr), linetype = "dashed", linewidth = 0.25, colour = "grey10") +
  geom_hline(yintercept = c(-thr, thr), linetype = "dashed", linewidth = 0.25, colour = "grey10") +
  geom_point(aes(colour = category), size = 1.1, shape = 16) +
  scale_colour_manual(values = cols_4d, guide = "none") +
  # labelled ends and zero, unlabelled intermediate ticks (as 4H)
  scale_x_continuous(breaks = seq(-4, 4, 2), labels = c("\u22124", "", "0", "", "4")) +
  scale_y_continuous(breaks = seq(-4, 8, 2), labels = c("\u22124", "", "0", "", "4", "", "8")) +
  coord_cartesian(xlim = xlim4d, ylim = ylim4d, expand = FALSE, clip = "off") +
  labs(x = "**Zonation** bias (logFC)", y = "**Sex** bias (logFC)") +
  fcgl_theme() +
  theme(
    axis.title.x = element_markdown(size = FCG$axis_title),
    axis.title.y = element_markdown(size = FCG$axis_title),
    aspect.ratio = 1
  )

# labels avoid every point and each other (label size as in 4H)
lp4d <- place_labels(
  p4d, data.frame(x = d4d$x, y = d4d$y),
  data.frame(x = lab4d$x, y = lab4d$y, label = lab4d$gene),
  width = w4d, height = h4d, fontsize = FCG$annot_small, fontface = "italic",
  # clearances are absolute (inches), so they scale with the panel
  r_in = 0.010, pad_in = 0.012, seg_pad_in = 0.004, n_orders = 120
)
lp4d$category <- lab4d$category[match(lp4d$label, lab4d$gene)]
lp4d$face <- ifelse(lp4d$label %in% bold4d, "bold.italic", "italic")
p4d <- p4d +
  geom_segment(data = lp4d, aes(x = x, y = y, xend = sx, yend = ly, colour = category), linewidth = 0.25) +
  geom_text(
    data = lp4d, aes(x = lx, y = ly, label = label, hjust = hjust, colour = category, fontface = face),
    size = pt(FCG$annot_small), family = "Arial", vjust = 0.5
  )

fcgl_save(p4d, "Fig4D_Xenium_sex_vs_zonation_bias.pdf", w4d * 25.4, h4d * 25.4)


### Fig. 4 - MALDI sex bias vs zonation bias (4H) ###
#
# x: zonation bias, logFC periportal vs pericentral (= -logfc_pericentral_vs_
#    periportal_combined; PC on the left), y: sex bias, logFC female vs male.
# Thresholds |x| > 0.05, |y| > 0.20 (dashed). Values beyond +/-0.5 (x) and
# +/-1.5 (y) are drawn at the limit. Colours as 4D: dark/light red/blue = sex-
# and zonation-biased; pale = sex-biased only; grey = rest. Named lipids bold,
# unannotated features as m/z (2 decimals). Same format as 4D.

library(dplyr)
library(ggplot2)
library(ggtext)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

# ----------------------------
# Input / output
# ----------------------------

input_file <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/maldimsi/expt2_analysed_extra_plot_var_20260518-1.csv"

output_dir <- dirname(input_file)
input_stem <- tools::file_path_sans_ext(basename(input_file))

maldi <- read.csv(
  input_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# ----------------------------
# Convert columns to numeric
# ----------------------------

maldi$logfc_F_vs_M_combined <- suppressWarnings(as.numeric(maldi$logfc_F_vs_M_combined))

maldi$logfc_pericentral_vs_periportal_combined <- suppressWarnings(
  as.numeric(maldi$logfc_pericentral_vs_periportal_combined)
)

maldi$mz_low <- suppressWarnings(as.numeric(maldi$mz_low))
maldi$mz_high <- suppressWarnings(as.numeric(maldi$mz_high))

# ----------------------------
# Parameters
# ----------------------------

x_threshold <- 0.05
y_threshold <- 0.20

plot_x_limit <- 0.5
plot_y_limit <- 1.5

mz_tol <- 0.01

# ----------------------------
# Lipids / m/z values to label manually
# ----------------------------

lipids_to_label <- c(
  "PE-Cer 42:1;O2",
  "CerP 40:1;O2",
  "PI 40:6",
  "PS 42:6"
)

mz_to_label <- c(
  933.60,
  615.17,
  271.0,
  1483.9
)

# ----------------------------
# Build bias table
# ----------------------------

bias_data <- maldi %>%
  mutate(
    gene = case_when(
      !is.na(name) & trimws(name) != "" ~ trimws(name),
      !is.na(feature_name) & trimws(feature_name) != "" ~ trimws(feature_name),
      TRUE ~ NA_character_
    ),
    m.z = case_when(
      !is.na(mz_low) & !is.na(mz_high) ~ (mz_low + mz_high) / 2,
      !is.na(mz_low) ~ mz_low,
      !is.na(mz_high) ~ mz_high,
      TRUE ~ NA_real_
    ),
    sex_bias = logfc_F_vs_M_combined,
    zonation_bias = logfc_pericentral_vs_periportal_combined
  ) %>%
  filter(
    !is.na(m.z),
    !is.na(sex_bias),
    !is.na(zonation_bias)
  ) %>%
  select(gene, m.z, zonation_bias, sex_bias)

# ----------------------------
# Classify + cap for plotting
# ----------------------------

bias_data <- bias_data %>%
  mutate(
    zon_sig = abs(zonation_bias) > x_threshold,
    sex_sig = abs(sex_bias) > y_threshold,
    category = case_when(
      zon_sig & sex_sig & zonation_bias > 0 & sex_bias > 0 ~ "Female Pericentral",
      zon_sig & sex_sig & zonation_bias <= 0 & sex_bias > 0 ~ "Female Periportal",
      zon_sig & sex_sig & zonation_bias > 0 & sex_bias <= 0 ~ "Male Pericentral",
      zon_sig & sex_sig & zonation_bias <= 0 & sex_bias <= 0 ~ "Male Periportal",
      sex_sig & !zon_sig & sex_bias > 0 ~ "Female",
      sex_sig & !zon_sig & sex_bias <= 0 ~ "Male",
      zon_sig & !sex_sig & zonation_bias > 0 ~ "Pericentral only",
      zon_sig & !sex_sig & zonation_bias <= 0 ~ "Periportal only",
      TRUE ~ "None"
    ),
    category = factor(
      category,
      levels = c(
        "Female Pericentral", "Female Periportal", "Female",
        "Male Pericentral", "Male Periportal", "Male",
        "Pericentral only", "Periportal only", "None"
      )
    ),
    zonation_cap = pmax(pmin(zonation_bias, plot_x_limit), -plot_x_limit),
    sex_cap = pmax(pmin(sex_bias, plot_y_limit), -plot_y_limit)
  )

# ----------------------------
# Count + % of all features
# ----------------------------

total_features <- nrow(bias_data)

quadrant_counts <- bias_data %>%
  filter(
    abs(zonation_bias) > x_threshold,
    abs(sex_bias) > y_threshold
  ) %>%
  mutate(
    quadrant = case_when(
      zonation_bias > 0 & sex_bias > 0 ~ "Top left",
      zonation_bias <= 0 & sex_bias > 0 ~ "Top right",
      zonation_bias > 0 & sex_bias <= 0 ~ "Bottom left",
      zonation_bias <= 0 & sex_bias <= 0 ~ "Bottom right"
    )
  ) %>%
  count(quadrant) %>%
  mutate(
    percent_of_all_features = round(100 * n / total_features, 1)
  )

# ----------------------------
# Top points in each quadrant for choosing labels
# ----------------------------

top_points_by_quadrant <- bias_data %>%
  mutate(
    display_name = case_when(
      !is.na(gene) & gene != "" ~ gene,
      TRUE ~ sprintf("m/z %.4f", m.z)
    ),
    quadrant = case_when(
      zonation_bias > 0 & sex_bias > 0 ~ "Female Pericentral",
      zonation_bias < 0 & sex_bias > 0 ~ "Female Periportal",
      zonation_bias > 0 & sex_bias < 0 ~ "Male Pericentral",
      zonation_bias < 0 & sex_bias < 0 ~ "Male Periportal",
      TRUE ~ "Axis"
    ),
    zon_norm = zonation_bias / plot_x_limit,
    sex_norm = sex_bias / plot_y_limit,
    strength = sqrt(zon_norm^2 + sex_norm^2)
  ) %>%
  filter(quadrant != "Axis") %>%
  group_by(quadrant) %>%
  slice_max(order_by = strength, n = 5) %>%
  ungroup() %>%
  select(
    quadrant,
    display_name,
    gene,
    m.z,
    zonation_bias,
    sex_bias,
    strength,
    category
  )

write.csv(
  top_points_by_quadrant,
  file.path(output_dir, paste0(input_stem, "_top_points_by_quadrant_for_labeling.csv")),
  row.names = FALSE
)

# ----------------------------
# Label selected lipid species / m/z values only
# ----------------------------

features_to_label_df <- bias_data %>%
  filter(
    gene %in% lipids_to_label |
      sapply(m.z, function(x) any(abs(x - mz_to_label) <= mz_tol))
  ) %>%
  mutate(
    label = case_when(
      gene %in% lipids_to_label ~ gene,
      !is.na(gene) & gene != "" ~ gene,
      TRUE ~ sprintf("%.4f", m.z)
    )
  )

# ----------------------------
# Optional: print labels not found
# ----------------------------

missing_lipids <- setdiff(lipids_to_label, bias_data$gene)

missing_mz <- mz_to_label[
  !sapply(mz_to_label, function(target_mz) {
    any(abs(bias_data$m.z - target_mz) <= mz_tol, na.rm = TRUE)
  })
]

if (length(missing_lipids) > 0) {
  message("Lipids not found in bias_data:")
  print(missing_lipids)
}

if (length(missing_mz) > 0) {
  message("m/z values not found in bias_data within tolerance:")
  print(missing_mz)
}

# ----------------------------
# Plot
# ----------------------------

## ---- place_labels() (as 4C/4D): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL) {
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
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)
  # label heights, allowing multi-line labels (lineheight 0.9)
  th <- sapply(lab$label, function(s) th1 * (1 + 0.9 * (lengths(strsplit(s, "\n")) - 1)))

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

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

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th[k] / 2, c0[2] + th[k] / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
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
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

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

# display: PP positive (PC on the left); colours as 4D
bias_data <- bias_data %>% mutate(x = -zonation_cap, y = sex_cap)
cols_4h <- c(
  "Female Pericentral" = "#b7352f", "Female Periportal" = "#ef6f66",
  "Male Pericentral"   = "#2f5fb8", "Male Periportal"   = "#7fa6ff",
  "Female" = "#f5d0cc", "Male" = "#d3ddf7",
  "Pericentral only" = "#dcdcdc", "Periportal only" = "#e8e8e8", "None" = "#e8e8e8"
)
bias_data <- bias_data %>%
  arrange(factor(category, levels = c("None", "Periportal only", "Pericentral only", "Female", "Male",
                                      "Female Periportal", "Male Periportal", "Female Pericentral", "Male Pericentral")))

# label text: named lipids bold (CerPE for PE-Cer), m/z features as "m/z" + 2 decimals;
# labels longer than 8 characters are split onto two lines at the space
lab4h <- features_to_label_df %>%
  mutate(
    named = !grepl("^m/z", gene),
    text = ifelse(named, sub("^PE-Cer ", "CerPE ", gene), sprintf("m/z %.2f", m.z)),
    text = ifelse(nchar(text) > 8, sub(" ", "\n", text), text),
    x = -zonation_cap, y = sex_cap
  )
stopifnot(nrow(lab4h) == length(lipids_to_label) + length(mz_to_label))

# Final page size of this panel in the assembled figure (in).
w4h <- 56 / 25.4
h4h <- 59 / 25.4
bias_scatter <- ggplot(bias_data, aes(x = x, y = y)) +
  geom_vline(xintercept = c(-x_threshold, x_threshold), linetype = "dashed", linewidth = 0.25, colour = "grey10") +
  geom_hline(yintercept = c(-y_threshold, y_threshold), linetype = "dashed", linewidth = 0.25, colour = "grey10") +
  geom_point(aes(colour = category), size = 1.1, shape = 16) +
  scale_colour_manual(values = cols_4h, guide = "none") +
  scale_x_continuous(breaks = c(-0.5, -0.25, 0, 0.25, 0.5), labels = c("\u22120.5", "", "0", "", "0.5")) +
  scale_y_continuous(breaks = c(-1.5, -0.75, 0, 0.75, 1.5), labels = c("\u22121.5", "", "0", "", "1.5")) +
  coord_cartesian(xlim = c(-plot_x_limit, plot_x_limit), ylim = c(-plot_y_limit, plot_y_limit), clip = "off") +
  labs(x = "**Zonation** bias (logFC)", y = "**Sex** bias (logFC)") +
  fcgl_theme() +
  theme(
    axis.title.x = element_markdown(size = FCG$axis_title),
    axis.title.y = element_markdown(size = FCG$axis_title),
    aspect.ratio = 1
  )

# labels avoid the coloured (sex- and zonation-biased) points, each other and
# the panel edge; they may sit over pale/grey points (as 4C)
hits4h <- bias_data %>% filter(category %in% c("Female Pericentral", "Female Periportal", "Male Pericentral", "Male Periportal"))
lp4h <- place_labels(
  bias_scatter, data.frame(x = hits4h$x, y = hits4h$y),
  data.frame(x = lab4h$x, y = lab4h$y, label = lab4h$text),
  width = w4h, height = h4h, fontsize = FCG$annot_small, fontface = "bold",
  # clearances are absolute (inches), so they scale with the panel
  r_in = 0.010, pad_in = 0.012, seg_pad_in = 0.004, n_orders = 120
)
lp4h <- cbind(lp4h, lab4h[match(lp4h$label, lab4h$text), c("category", "named")])
lp4h$face <- ifelse(lp4h$named, "bold", "plain")
bias_scatter <- bias_scatter +
  geom_segment(data = lp4h, aes(x = x, y = y, xend = sx, yend = ly, colour = category), linewidth = 0.25) +
  geom_text(
    data = lp4h, aes(x = lx, y = ly, label = label, hjust = hjust, colour = category, fontface = face),
    size = pt(FCG$annot_small), family = "Arial", vjust = 0.5, lineheight = 0.9
  )

fcgl_save(bias_scatter, "Fig4H_MALDI_sex_vs_zonation_bias.pdf", w4h * 25.4, h4h * 25.4)
