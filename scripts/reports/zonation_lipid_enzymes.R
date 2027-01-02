#!/usr/bin/env Rscript
# Figure S15H: four lipid enzymes in the hepatocytes of the FCG cohort, by gonadal sex, beside the sorted lipids of old Figure 4J
# and on their axes. Elovl3 (elongates to C22) and Cers6 (makes the C16 ceramides) stand in the row of SM 40:1;O2, Mtmr11
# (a myotubularin-related protein) and Fads2 (delta-6 desaturase) in the row of PI 36:2.
#
# Points: 43 mice, a pericentral and a periportal pseudobulk profile each (data/RNA/pseudobulk_csv/current_fcg_zonation/),
#   in counts per million, plus one. First row: the pericentral profile, log2, in SD about the mean of all mice. Second row:
#   log2(PC / PP).
# Statistics: the tests of old Figure 4J, two-sided t tests with equal variance between the gonadal sexes, on the log2
#   pericentral expression and on log2(PC / PP), for every gene with a mean of at least 2 counts per million,
#   BH-adjusted over those genes.
# The ratio is relative, so it differs from the zonation of Table S24, which is a difference in SD of the scaled
#   expression and grows with the level of the gene in each sex.
#
# Usage: Rscript scripts/reports/zonation_lipid_enzymes.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

F5K_GENES <- list("SM 40:1;O2" = c("Elovl3", "Cers6"), "PI 36:2" = c("Mtmr11", "Fads2"))
F5K_MIN_CPM <- 2
F5K_PAGE_WIDTH <- 141
F5K_PLOT_WIDTH <- 52                                         # as wide as a p value in 7 pt
F5K_LEFT <- c(31, 88)                                       # the two plots of a row, 5 pt apart

f5k_paths <- function() c(
  counts = "data/RNA/pseudobulk_csv/current_fcg_zonation/counts_part001.csv",
  metadata = "data/RNA/pseudobulk_csv/current_fcg_zonation/metadata_part001.csv")

f5k_analysis <- function(paths) {
  counts <- as.matrix(utils::read.csv(paths[["counts"]], row.names = 1, check.names = FALSE))
  profiles <- utils::read.csv(paths[["metadata"]])
  stopifnot(identical(colnames(counts), profiles$.profile_id))
  mice <- unique(profiles[c("sample_name", "gonadal_type")])
  stopifnot("Figure S15H expects 21 ovary-bearing and 22 testis-bearing mice with two profiles each" =
    nrow(mice) == 43L && !anyDuplicated(mice$sample_name) && sum(mice$gonadal_type == "Ovaries") == 21L &&
    all(table(profiles$sample_name, profiles$zonation_type) == 1L))
  cpm <- sweep(counts, 2L, colSums(counts), "/") * 1e6
  zone <- function(name) {
    p <- profiles[profiles$zonation_type == name, ]
    log2(cpm[, p$.profile_id[match(mice$sample_name, p$sample_name)]] + 1)
  }
  kept <- rowMeans(cpm) >= F5K_MIN_CPM
  pericentral <- zone("Pericentral")[kept, ]
  ratio <- pericentral - zone("Periportal")[kept, ]
  male <- mice$gonadal_type == "Testes"
  n <- c(female = sum(!male), male = sum(male))
  compare <- function(x, measure) {
    mean_f <- rowMeans(x[, !male]); mean_m <- rowMeans(x[, male])
    pooled <- (rowSums((x[, !male] - mean_f)^2) + rowSums((x[, male] - mean_m)^2)) / (sum(n) - 2)
    t <- (mean_m - mean_f) / sqrt(pooled * sum(1 / n))
    p <- 2 * stats::pt(-abs(t), sum(n) - 2)
    data.frame(gene = rownames(x), measure = measure, mean_cpm = rowMeans(cpm)[rownames(x)], female_mean = mean_f,
      male_mean = mean_m, male_minus_female = mean_m - mean_f, t = t, p = p, FDR = stats::p.adjust(p, "BH"),
      n_female = n[["female"]], n_male = n[["male"]], genes_tested = nrow(x))
  }
  genes <- unlist(F5K_GENES, use.names = FALSE)
  row_of <- rep(names(F5K_GENES), lengths(F5K_GENES))
  both <- list(log2_CPM_PC = pericentral, log2_PC_PP = ratio)
  stats <- do.call(rbind, lapply(names(both), function(m) {
    x <- compare(both[[m]], m)[genes, ]
    direct <- vapply(genes, function(g) stats::t.test(both[[m]][g, male], both[[m]][g, !male], var.equal = TRUE)$p.value, 0)
    stopifnot("The vectorised t test does not reproduce t.test()" = max(abs(direct / x$p - 1)) < 1e-8)
    cbind(lipid = row_of, x)
  }))
  stats$drawn <- stats$measure == ifelse(stats$lipid == "SM 40:1;O2", "log2_CPM_PC", "log2_PC_PP")
  rownames(stats) <- NULL
  shown <- stats[stats$drawn, ]
  stopifnot("A comparison drawn in Figure S15H is no longer significant at FDR 5%" = all(shown$FDR < .05),
    "A sex difference of Figure S15H changed its direction" =
      identical(sign(shown$male_minus_female[match(c("Elovl3", "Cers6", "Mtmr11", "Fads2"), shown$gene)]), c(1, -1, -1, -1)))
  points <- do.call(rbind, lapply(seq_along(genes), function(i) {
    g <- genes[i]
    data.frame(gene = g, mouse = mice$sample_name, sex = ifelse(male, "male", "female"),
      log2_CPM_PC = unname(pericentral[g, ]), log2_PC_PP = unname(ratio[g, ]),
      drawn = unname(if (row_of[i] == "SM 40:1;O2") as.numeric(scale(pericentral[g, ])) else ratio[g, ]))
  }))
  list(lipid_enzyme_zonation_stats = stats, lipid_enzyme_zonation_points = points)
}

f5k_panel <- function(result) {
  points <- result$lipid_enzyme_zonation_points; stats <- result$lipid_enzyme_zonation_stats
  stopifnot(identical(names(F5K_GENES), names(MSP_PC_PP_ROWS)))
  plots <- unlist(lapply(names(F5K_GENES), function(lipid) unlist(lapply(1:2, function(i) {
    gene <- F5K_GENES[[lipid]][[i]]
    d <- points[points$gene == gene, ]
    msp_pc_pp_plot(d$drawn, d$sex, lipid, F5K_LEFT[[i]], name = gene,
      p = stats$p[stats$gene == gene & stats$drawn], p_size = 7, axis = i == 1L, width = F5K_PLOT_WIDTH)
  }), recursive = FALSE)), recursive = FALSE)
  # The y axis of each row, which Figure 4J drew for both panels while they stood side by side.
  titles <- lapply(seq_along(MSP_PC_PP_ROWS), function(i) msp_page_text(MSP_PC_PP_ROWS[[i]]$title, F5K_LEFT[[1L]] - 17,
    MSP_PC_PP_TOP[[i]] + MSP_PC_PP_ZERO[[i]], 7, hjust = .5, rot = 90))
  middle <- (F5K_LEFT[[1L]] + F5K_LEFT[[2L]] + F5K_PLOT_WIDTH) / 2
  msp_page(F5K_PAGE_WIDTH, MSP_PC_PP_PAGE_HEIGHT, c(
    list(msp_page_text("FCG", middle, 11.92, 7, face = "bold", hjust = .5),
      msp_page_text("hepatocytes", middle, 19.92, 7, face = "bold", hjust = .5)), titles, plots))
}

f5k_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- f5k_paths()
  stopifnot(all(file.exists(paths)))
  result <- f5k_analysis(paths)
  print(result$lipid_enzyme_zonation_stats, row.names = FALSE, digits = 3)
  if (validate) return(invisible(result))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  dir.create(file.path(output, "panels"))
  for (name in names(result)) utils::write.csv(result[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  manuscript_panel_graphics(f5k_panel(result), file.path(output, "panels/FigureS15H"),
    msp_page_mm(F5K_PAGE_WIDTH), msp_page_mm(MSP_PC_PP_PAGE_HEIGHT), "transparent")
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figure S15H and its tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) f5k_run()
