# Panels J and K of main Figure 4. Run from the repository root:
#
#   Rscript scripts/reports/figure_4_jk_panels.R [--output=DIR]
#
# J: the level of each lipid in the zone in which it is higher (ZONE below), log2, about the mean of all mice of
# that method and lipid. K: log2 pericentral / periportal. Boxes by sex, sorted hepatocytes (filled points)
# beside MALDI-MSI (open points). Writes <output>/Figure4J.pdf, <output>/Figure4K.pdf and their geometry, and
# the tests and points into the sorted-fraction source_data folder of the current release.
#
# Reads Figure4E_lipid_search.csv (figure_4_lipid_search.R) for the BH family of the sorted J tests, so run that
# first. Every statistic is recomputed here and checked against the published tests before anything is drawn.
arg <- commandArgs(TRUE)
OUTPUT <- sub("^--output=", "", grep("^--output=", arg, value = TRUE))
GEOMETRY <- c(sub("^--geometry=", "", grep("^--geometry=", arg, value = TRUE)), "")[1L]
if (!length(OUTPUT)) OUTPUT <- "results/figure_panels/Figure4"
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R"); source("scripts/config/plotting_themes.R")
suppressPackageStartupMessages(source("scripts/core/data_loading.R")); source("scripts/core/lipid_classes.R"); source("scripts/reports/manuscript_panel_io.R")
for (f in c("common", "lipids", "expression", "networks")) source(sprintf("scripts/reports/saved_panels_%s.R", f))
for (f in list.files("scripts/reports", "^cohort_panels_(assay_reference|sorted).*R$", full.names = TRUE)) source(f)
source("scripts/core/maldi_msi/maldi_msi_analysis.R")
SOURCE_DATA <- file.path(analysis_current(), "04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data")
dir.create(OUTPUT, showWarnings = FALSE, recursive = TRUE)

## Data ------------------------------------------------------------------------------------------------------------
LIP <- FIG4_LIPIDS[1:4, ]      # SM 40:1;O2, PE 38:6, PI 36:2, PI 34:2, with their sorted species, ion and m/z
prof <- sorted_fraction_profiles(SORTED_DELIVERIES[["lipids"]], "neg", "Normalized_TIC/Normalized-TIC_curated_TIC.txt", experiment = SORTED_LIPID_EXPERIMENT)
s <- prof$samples; mice <- c(sort(unique(s$mouse[s$sex == "Female"])), sort(unique(s$mouse[s$sex == "Male"]))); stopifnot(length(mice) == 10L, all(mice[1:5] >= 6L))
so_ratio <- sorted_pc_minus_pp(prof)[LIP$sorted, mice]   # columns are mice 1 to 10
ZONE <- c("PC", "PP")      # J: SM 40:1;O2 pericentral, PE 38:6 periportal
so_level <- do.call(rbind, lapply(1:2, function(i) prof$values[LIP$sorted[i], match(paste(mice, ZONE[i]), paste(s$mouse, s$zone))])); rownames(so_level) <- LIP$sorted[1:2]
means <- maldi_read("expt4/core_zone_means.csv"); samples <- maldi_read("expt4/samples.csv")
d <- expt4_statistics(means, samples, maldi_read("expt4/notebook_results_fish.csv"), "fish_zone"); at <- match(LIP$maldi, d$id)
stopifnot("An ion has another m/z" = all(abs(d$mz[at] - LIP$mz) < .003), "A drawn ion is flagged" = !any(d$flagged[at]))
cores <- c(samples$core[samples$sex == "Female"], samples$core[samples$sex == "Male"]); means <- means[means$zone_method == "fish_zone", ]
level_all <- lapply(c(PC = "pericentral", PP = "periportal")[ZONE], function(z) log2(maldi_zone_matrix(means, d$id, cores, z) + MALDI_EPS)); ratio_all <- as.matrix(d[paste0("log2_pc_vs_pp_core", cores)])

## Tests: pooled t test between the sexes on log2 values. MALDI-MSI: BH over all unflagged ions. Sorted, J: BH over the 124 lipids of the search that chose PE 38:6 (lipid_search.R), a family a zone. Sorted, K: over PI 36:2, PI 34:2 and SM 40:1;O2, as before.
pooled <- function(v, n) stats::t.test(v[1:n], v[-(1:n)], var.equal = TRUE)$p.value
keep <- !d$flagged; bh <- function(m) { p <- rep(NA_real_, nrow(m)); p[keep] <- apply(m[keep, ], 1L, pooled, n = 3L); list(p = p[at], q = stats::p.adjust(p, "BH")[at]) }
exact <- function(v) { g <- utils::combn(10L, 5L); f <- function(i) abs(mean(v[i]) - mean(v[-i])); mean(apply(g, 2L, f) >= f(1:5) - 1e-12) }
row <- function(panel, method, i, m, p, q) data.frame(panel = panel, method = method, lipid = LIP$lipid[i], n_per_sex = ncol(m) / 2, female = rowMeans(m[i, 1:(ncol(m) / 2)]), male = rowMeans(m[i, -(1:(ncol(m) / 2))]), p = p, q = q, row.names = NULL)
p_lev <- apply(so_level[1:2, ], 1L, pooled, n = 5L); p_rat <- apply(so_ratio[c(1, 3, 4), ], 1L, pooled, n = 5L); mj <- lapply(level_all, bh); found <- utils::read.csv(file.path(SOURCE_DATA, "Figure4E_lipid_search.csv")); f <- match(LIP$lipid[1:2], found$sum); stopifnot(identical(as.character(found$id[f]), LIP$maldi[1:2])); mk <- bh(ratio_all)
centred <- function(m) m - rowMeans(m); a <- centred(so_level); b <- centred(rbind(level_all[[1L]][at[1L], ], level_all[[2L]][at[2L], ]))
tests <- rbind(row("J", "sorted", 1:2, a, p_lev, c(found$s_q_PC[f[1L]], found$s_q_PP[f[2L]])), row("J", "MALDI-MSI", 1:2, b, c(mj[[1L]]$p[1L], mj[[2L]]$p[2L]), c(mj[[1L]]$q[1L], mj[[2L]]$q[2L])),
  row("K", "sorted", 3:4, so_ratio, p_rat[2:3], stats::p.adjust(p_rat, "BH")[2:3]), row("K", "MALDI-MSI", 3:4, ratio_all[at, ], mk$p[3:4], mk$q[3:4]))
tests$female_minus_male <- tests$female - tests$male
tests$exact_p <- NA; for (k in which(tests$method == "sorted")) tests$exact_p[k] <- exact((if (tests$panel[k] == "J") so_level else so_ratio)[match(tests$lipid[k], LIP$lipid), ])
one <- function(f) { p <- file.path(SOURCE_DATA, f); stopifnot(file.exists(p)); utils::read.csv(p) }
ions <- one("FigureS15F_sorted_maldi_ions.csv"); ions <- ions[match(LIP$sorted, ions$sorted_feature), ]; old <- one("Figure4J_zonation_stats.csv")
stopifnot("J differs from the search" = max(abs(tests$female_minus_male[1:4] - c(found$s_FM_PC[f[1L]], found$s_FM_PP[f[2L]], found$m_FM_PC[f[1L]], found$m_FM_PP[f[2L]]))) < 1e-8 & max(abs(tests$q[3:4] - c(found$m_q_PC[f[1L]], found$m_q_PP[f[2L]]))) < 1e-8,
  "K differs from the published tests" = max(abs(tests$p[5:6] - ions$sorted_interaction_p[3:4]), abs(tests$q[7:8] - ions$maldi_padj_interaction[3:4])) < 1e-8,
  "The sex test of pericentral SM differs from the published one" = abs(tests$p[1L] / old$PC_sex_p[old$lipid == "SM 40:1;O2"] - 1) < 1e-6)
print(tests, digits = 3); cat("unflagged ions", sum(keep), "\n"); utils::write.csv(tests, file.path(SOURCE_DATA, "Figure4JK_tests.csv"), row.names = FALSE)

## Drawing ---------------------------------------------------------------------------------------------------------
HEAD <- 29; HEIGHT <- 92; base <- HEAD + HEIGHT; PAGE_H <- base + 27; WIDE <- 48; BOX <- 9.6; RADIUS <- 1.3
at_x <- list(c(6, 17.6), c(30.4, 42)); off <- list(c(0, -3.5, 3.5, -1.75, 1.75), c(0, -3, 3))      # points spread by rank along x only, neighbors in value far apart
symbol <- function(sx, x, y) msp_sex_symbol(sx, msp_x(x - if (sx == "male") .5 * .72 * 72 / 25.4 else 0), msp_y(y) + grid::unit((if (sx == "female") .95 else -.5) * .72, "mm"), MSP_SEX_COLORS[[sx]])$geom_params$grob
q_text <- function(q) { if (q >= .001) return(formatC(q, digits = 2, format = "fg", flag = "#")); z <- strsplit(formatC(q, digits = 0, format = "e"), "e")[[1L]]; bquote(.(z[1L]) %*% 10^.(sub("-", "\u2212", as.character(as.integer(z[2L]))))) }
say <- function(label, x, y, hjust = .5) grid::textGrob(label, msp_x(x), msp_y(y), hjust = hjust, vjust = 0, gp = grid::gpar(fontsize = 7, fontfamily = manuscript_panel_font))
points <- NULL
# title: one for the panel, or one a lipid; the second plot then has its own axis line and ticks, on the same scale
draw <- function(panel, rows, data, lim, ticks, labelled, title, left) { GAP <- if (length(title) == 2L) 19.5 else 6
  y <- function(v) HEAD + (lim[2L] - v) / diff(lim) * HEIGHT; g <- list(say(quote(italic(q) == ""), left - 2.5, 22.8, 1))      # the q reaches below the line
  for (i in 1:2) { l <- left + (i - 1) * (WIDE + GAP); name <- LIP$lipid[rows[i]]
    g <- c(g, list(grid::linesGrob(msp_x(l + c(0, WIDE)), msp_y(rep(y(0), 2L)), gp = grid::gpar(col = "grey32", lwd = msp_lwd(.5), lty = "44", lineend = "butt")),
      msp_page_line(l + c(0, WIDE), rep(base, 2L), .2), msp_page_text(name, l + WIDE / 2, 7, 7, face = "bold", hjust = .5)))
    for (k in 1:2) { v <- data[[k]][rows[i], ]; n <- length(v) / 2; x <- l + at_x[[k]]; method <- c("sorted", "MALDI-MSI")[k]; t <- tests[tests$panel == panel & tests$method == method & tests$lipid == name, ]; stopifnot(nrow(t) == 1L, n == t$n_per_sex)
      g <- c(g, list(msp_page_line(x[c(1L, 1L, 2L, 2L)], 23 + c(3, 0, 0, 3), .43), say(q_text(t$q), mean(x), 21.2), msp_page_text(c("Sorted", "MSI")[k], mean(x), base + 24, 7, hjust = .5)))
      for (sx in 1:2) { w <- unname(v[seq_len(n) + n * (sx - 1L)]); stopifnot("A mouse lies outside the axis" = all(w > lim[1L] & w < lim[2L])); sex <- c("female", "male")[sx]
        qu <- stats::quantile(w, c(.25, .5, .75), names = FALSE); iqr <- qu[3L] - qu[1L]; ends <- range(w[w >= qu[1L] - 1.5 * iqr & w <= qu[3L] + 1.5 * iqr])      # as geom_boxplot()
        px <- x[sx] + off[[k]][rank(w, ties.method = "first")]
        g <- c(g, list(msp_page_line(rep(x[sx], 2L), y(c(ends[2L], qu[3L])), .43), msp_page_line(rep(x[sx], 2L), y(c(qu[1L], ends[1L])), .43),
          grid::rectGrob(msp_x(x[sx]), msp_y(y(qu[1L])), grid::unit(BOX, "bigpts"), grid::unit(y(qu[1L]) - y(qu[3L]), "bigpts"), vjust = 0, gp = grid::gpar(fill = MSP_SEX_COLORS[[sex]], col = "black", lwd = msp_lwd(.43), linejoin = "mitre")),
          msp_page_line(x[sx] + c(-1, 1) * BOX / 2, rep(y(qu[2L]), 2L), .43), symbol(sex, x[sx], base + 9)),
          lapply(seq_len(n), function(j) grid::circleGrob(msp_x(px[j]), msp_y(y(w[j])), grid::unit(RADIUS - c(0, .2)[k], "bigpts"), gp = grid::gpar(fill = c("black", "white")[k], col = c(NA, "black")[k], lwd = msp_lwd(.5)))))
        points <<- rbind(points, data.frame(panel, method, lipid = name, sex, mouse = colnames(data[[k]])[seq_len(n) + n * (sx - 1L)], value = w)) } } }
  axes <- left + (seq_along(title) - 1) * (WIDE + GAP)
  g <- c(g, lapply(axes, function(z) msp_page_line(rep(z, 2L), c(HEAD, base), .2)), unlist(lapply(axes, function(z) lapply(ticks, function(v) msp_page_line(z - c(0, 2.27), rep(y(v), 2L), .2))), recursive = FALSE),
    lapply(labelled, function(v) msp_page_text(sub("-", "\u2212", format(v)), left - 4, y(v) + 2.5, 7, hjust = 1)), lapply(seq_along(title), function(i) msp_page_text(title[i], c(9, axes[2L] - 7)[i], HEAD + HEIGHT / 2, 8, hjust = .5, rot = 90)))
  w <- left + 2 * WIDE + GAP + 2
  manuscript_panel_graphics(msp_page(w, PAGE_H, g), file.path(OUTPUT, paste0("Figure4", panel)), msp_page_mm(w), msp_page_mm(PAGE_H), "transparent"); fig4_write_geometry(GEOMETRY, panel, list(axis_pt = base))
}
colnames(a) <- colnames(so_ratio) <- paste0("M", mice); colnames(b) <- paste0("core", cores); r <- ratio_all[at, ]; colnames(r) <- colnames(b); cat("range J", range(a[1:2, ], b[1:2, ]), "K", range(so_ratio[3:4, ], r[3:4, ]), "\n")
draw("J", 1:2, list(a, b), c(-1, 1), seq(-1, 1, .5), c(-1, 0, 1), paste(c(PC = "Pericentral", PP = "Periportal")[ZONE], "level (log2)"), 23)
draw("K", 3:4, list(so_ratio, r), c(-.6, .6), seq(-.6, .6, .3), c(-.6, 0, .6), "Pericentral / periportal (log2)", 32)
utils::write.csv(points, file.path(SOURCE_DATA, "Figure4JK_points.csv"), row.names = FALSE)
