### Figure S13 panels ###
#
# COSMOS+ network stability across thresholds and depth.
#
# Sections in this file:
#   S13A
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS13*.pdf, assembled into
# supp_figures/FigureS13.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S13 - Network stability across extraction thresholds and layer depth (S13A) ###
#
# The COSMOS+/MOON Factor 1 network (S12B) is extracted from fixed MOON scores by
# two absolute-score cutoffs (primary: at least one edge endpoint above it;
# secondary: every inferred node above it) and depends on the number of scoring
# layers. The saved re-extraction grids (threshold_grid_results.csv; 15 primary x
# 14 secondary cutoffs, 165 valid pairs with primary >= secondary) give network
# size per cutoff pair for 4 and 6 layers. Node identities per cutoff pair are
# not saved, so each grid cell is re-extracted here with the repository's guarded
# extractor (scripts/moon/moon_safe_helpers.R, moon_extract_paths; read-only, no
# rescoring) from the frozen completed fits; every cell is checked to reproduce
# the saved edge, node, TF and lipid counts exactly. This figure deliberately does
# not need cosmosR: its meta_network_cleanup() (de-duplication/self-loop removal)
# is replaced by an assertion that the layer-consistent extraction graph already
# has no duplicated pairs or self-loops, which makes the two identical. (The
# comment used to say cosmosR was not installed; since 25 December 2026 it can be,
# with the recipe in docs/workflow_plans/moon_factor1_manuscript_panels.md. The
# assertion stays, because it is the stronger statement.)
# Panels: nodes, retained upstream TFs, observed lipids, and Jaccard index of node
# membership versus the selected network (4 layers, 0.75/0.75; black outline).
# Small dot (cell corner): the best-supported route (Nr2f1 or Nr4a2 -> Rxra ->
# Pld1 -> all three PA) is retained. Grey cells: empty network. Every cell with
# primary > 1 or secondary > 0.75 is empty at both depths, so only primary
# 0.25-1.25 x secondary 0-1 is drawn.
# NOT shown: no output in the analysis repository gives the validation statistics
# across thresholds; and the feature-selection thresholds / edge degrees of the
# permissive 33%-tail correlation network (Table S21) have no saved sensitivity
# output either.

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

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

repo <- FCGL_REPO
cm_dir <- file.path(repo, "results/causal_modelling/factor1_tf_to_lipid_expanded_species")
panel_dir <- fcgl_path("fcgl_paper/supp_figures/.build/panels")

source(file.path(repo, "scripts/moon/moon_safe_helpers.R"), local = TRUE)
moon_check_pkn <- function(pkn) { # stand-in for the cosmosR cleanup step (see header)
  pkn <- as.data.frame(pkn[, c("source", "target", "interaction"), drop = FALSE])
  stopifnot(!anyNA(pkn), all(pkn$interaction %in% c(-1, 1)), !anyDuplicated(pkn[, c("source", "target")]),
    all(pkn$source != pkn$target))
  pkn <- pkn[order(pkn$source, pkn$target, pkn$interaction), , drop = FALSE]
  rownames(pkn) <- NULL
  pkn
}

route_nodes <- c("Gene__Rxra", "Gene__Pld1", paste0("Metab__MeasuredLipid:", c("PA(16:0_18:2)", "PA(16:1_18:2)", "PA(18:1_18:2)"), "_unknown"))
grid_all <- lapply(c(4, 6), function(L) {
  fp <- file.path(cm_dir, sprintf("currency_v2_expanded_layers%d", L))
  fit <- readRDS(file.path(fp, "run_state.rds"))
  dat <- readRDS(file.path(fp, "analysis_inputs.rds"))
  stopifnot(isTRUE(fit$converged))
  lev <- setNames(fit$scores$level, fit$scores$source)
  en <- fit$pkn_final
  a <- unname(lev[en$source]); b <- unname(lev[en$target])
  en <- en[which(!is.na(a) & !is.na(b) & a == b + 1), , drop = FALSE] # layer-consistent extraction
  gr <- read.csv(paste0(fp, "_lower_thresholds/threshold_grid_results.csv"))
  stopifnot(nrow(gr) == 210, sum(gr$valid_pair) == 165)
  gr$layers <- L
  gr$node_set <- vector("list", nrow(gr))
  for (i in which(gr$valid_pair)) {
    ans <- moon_extract_paths(fit$scores, en, fit$prepared$upstream, gr$primary[i], gr$secondary[i], dat$rna)
    stopifnot(nrow(ans$SIF) == gr$edges[i], nrow(ans$ATT) == gr$nodes[i],
      ans$audit$retained_upstream == gr$upstream_tfs[i], ans$audit$retained_observed == gr$observed_lipids[i])
    gr$node_set[[i]] <- ans$ATT$source
  }
  gr
})
grid <- bind_rows(grid_all) %>% filter(valid_pair)
ref <- grid$node_set[[which(grid$layers == 4 & grid$primary == 0.75 & grid$secondary == 0.75)]]
ref_att <- read.csv(file.path(cm_dir, "currency_v2_expanded_layers4_lower_thresholds/network_ATT.csv"))
stopifnot(setequal(ref, ref_att$source), length(ref) == 94)
grid$jaccard <- sapply(grid$node_set, function(s) if (length(s)) length(intersect(s, ref)) / length(union(s, ref)) else NA)
grid$route <- sapply(grid$node_set, function(s) all(route_nodes %in% s) && any(c("Gene__Nr2f1", "Gene__Nr4a2") %in% s))
grid <- grid %>% mutate(
  P = factor(primary, levels = sort(unique(primary))), S = factor(secondary, levels = sort(unique(secondary))),
  facet = factor(paste(layers, "layers"), levels = c("4 layers", "6 layers")),
  sel = primary == 0.75 & secondary == 0.75
)
stopifnot(grid$route[grid$layers == 4 & grid$sel], grid$route[grid$layers == 6 & grid$sel])

# every cell with primary > 1 or secondary > 0.75 is empty (4 and 6 layers):
# show the non-empty corner plus the first all-empty row/column
stopifnot(all(grid$nodes[grid$primary > 1 | grid$secondary > 0.75] == 0))
grid <- grid %>% filter(primary <= 1.25, secondary <= 1) %>% droplevels()

fs <- 7
heat <- function(var, title, fmt, trans = "identity", limits = NULL) {
  d <- grid %>% mutate(v = .data[[var]], v = ifelse(nodes == 0, NA, v),
    lab = ifelse(is.na(v), "", fmt(v)))
  rng <- if (is.null(limits)) range(d$v, na.rm = TRUE) else limits
  tr <- if (trans == "log10") log10 else identity
  d$ink <- ifelse(!is.na(d$v) & (tr(d$v) - tr(rng[1])) / diff(tr(rng)) > 0.55, "white", "black")
  ggplot(d, aes(x = S, y = P)) +
    geom_tile(aes(fill = v), colour = "white", linewidth = 0.4) +
    geom_tile(data = filter(d, sel), fill = NA, colour = "black", linewidth = 0.6) +
    geom_text(aes(label = lab, colour = ink), size = (fs - 1.5) / .pt, family = "Arial") +
    geom_point(data = filter(d, route), aes(colour = ink), position = position_nudge(x = 0.36, y = 0.32), size = 0.3) +
    scale_colour_identity() +
    scale_fill_gradient(low = "#e3e9f3", high = "#1d3557", na.value = "grey90", trans = trans, limits = limits, guide = "none") +
    facet_wrap(~facet, ncol = 1) +
    labs(title = title, x = "Secondary cutoff", y = "Primary cutoff") +
    theme_minimal(base_size = fs, base_family = "Arial") +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "black", size = fs - 1),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      plot.title = element_text(size = fs, hjust = 0.5), strip.text = element_text(size = fs))
}
pS6C <- heat("nodes", "Nodes", fmt = function(v) sprintf("%d", v), trans = "log10") +
  heat("upstream_tfs", "Upstream TFs", fmt = function(v) sprintf("%d", v)) +
  heat("observed_lipids", "Observed lipids", fmt = function(v) sprintf("%d", v)) +
  heat("jaccard", "Node Jaccard vs selected", fmt = function(v) sub("^0", "", sprintf("%.2f", v)), limits = c(0, 1)) +
  # Unequal widths: Nodes carries 3-digit counts and merged into
  # "107107107102" at an equal quarter share; the 1-2 digit panels can give
  # the width back.
  plot_layout(nrow = 1, axis_titles = "collect", widths = c(1.5, 0.8, 0.8, 1.1)) &
  theme(plot.margin = margin(2, 4, 2, 2))

ggsave(file.path(panel_dir, "FigS13A_cosmos_network_threshold_stability.pdf"), pS6C,
  width = 5.8369, height = 2.5015, units = "in", device = cairo_pdf
)


### Fig. S13 - Assemble full figure (supp_figures/FigureS13.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S13"))
