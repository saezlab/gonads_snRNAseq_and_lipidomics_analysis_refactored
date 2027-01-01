# Figure 2F: sex bias of the eight enzyme classes in hepatocyte RNA (Four Core Genotypes, 43 mice) and in the
# liver TMT proteome (12 mice), and the two tables the panel is drawn from.
#
#   Rscript scripts/reports/figure_2_enzyme_class_tests.R                  # beside the enzyme-panel results
#   Rscript scripts/reports/figure_2_enzyme_class_tests.R --output=DIR     # to a scratch directory
#
# Two questions, two tests, because they are not the same question:
#   roast  (self-contained): is the mean t of the class different from zero; rotation keeps the correlation between genes
#   camera (competitive):    is it different from the other expressed or measured genes; the correlation is estimated
#                            per class, and repeated with the preset 0.01 so that the estimate is not the whole answer
# The RNA t values are refit here from the hepatocyte pseudobulks and required to equal the ones the enzyme panel
# already saved; the protein t values are the ones Workflow 02 saved. Nothing is typed in.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/workflows/26_enzyme_panel.R")
suppressPackageStartupMessages({ library(limma); library(vsn) })

FEC_OUTPUT <- analysis_current("03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data")
FEC_POINTS <- "Figure2F_enzyme_class_points.csv"      # one row per enzyme per layer: the value the panel draws
FEC_TESTS <- "Figure2F_enzyme_class_tests.csv"        # one row per class per layer per set: roast and camera

fec_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_2_enzyme_class_tests.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else FEC_OUTPUT
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  fits <- ep_fits(); panel <- ep_table(fits, "expanded")
  # RNA: the voom fit of ep_fits(), kept as an EList so that roast and camera can rotate it
  fcg <- ctc_read("fcg_cell_types"); hep <- fcg$profiles$cell_type == "Hepatocytes"
  gonad <- factor(fcg$profiles$gonadal_type[hep], levels = c("Ovaries", "Testes")); design_r <- model.matrix(~gonad)
  y <- edgeR::DGEList(fcg$counts[, hep])
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, group = gonad), , keep.lib.sizes = FALSE])
  vargs <- list(y, design_r, span = 0.5); if ("adaptive.span" %in% names(formals(voom))) vargs$adaptive.span <- FALSE
  rna <- do.call(voom, vargs)
  fit_r <- eBayes(lmFit(rna, design_r)); t_r <- fit_r$t[, 2]
  stopifnot("the refit hepatocyte t values are not the ones the enzyme panel saved" =
              identical(names(t_r), rownames(fits$sex)) && max(abs(t_r - fits$sex$t)) < 1e-9)
  # protein: prepared as Workflow 02 prepares it
  p <- as.data.frame(read.csv("data/proteomics/wt_liver_proteomics.csv")); p <- p[!grepl("contam", p[, 1]), ]
  p <- p[, c("gene", grep("^(male|female)_rep|^no_sample_", names(p), value = TRUE))]
  saved <- read.csv(analysis_current(
    "02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv"))
  p <- p[!p$gene %in% p$gene[duplicated(p$gene)], ]; rownames(p) <- p$gene; p <- as.matrix(p[-1]); p[p == 0] <- NA
  p <- vsn::predict(vsnMatrix(p), p); p <- p[, grep("^(male|female)_rep", colnames(p))]
  sex <- factor(sub("_rep.*", "", colnames(p)), levels = c("female", "male")); design_p <- model.matrix(~sex)
  fit_p <- eBayes(lmFit(p, design_p)); t_p <- fit_p$t[, 2]
  j <- match(saved$ID, names(t_p))
  cat(sprintf("TMT refit against the saved t: %d proteins, max difference %.2g\n", nrow(saved),
              max(abs(t_p[j] - saved$t), na.rm = TRUE)))
  # rotation needs a complete matrix, so the tests run on the proteins with no missing value
  p <- p[names(t_p) %in% saved$ID & rowSums(is.na(p)) == 0, ]
  cat("TMT proteins without a missing value:", nrow(p), "of", nrow(saved), "\n")
  fit_p <- eBayes(lmFit(p, design_p)); t_pc <- fit_p$t[, 2]
  drawn <- read.csv(analysis_current(
    "02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv"))
  layers <- rbind(
    data.frame(layer = "RNA", panel[c("gene", "group")], t = t_r[panel$gene],
               q = fits$sex$adj.P.Val[match(panel$gene, rownames(fits$sex))]),
    data.frame(layer = "Protein", panel[c("gene", "group")], t = drawn$proteo[match(panel$gene, drawn$ID)],
               q = saved$adj.P.Val[match(panel$gene, saved$ID)]))
  layers <- layers[!is.na(layers$t), ]
  both <- intersect(layers$gene[layers$layer == "RNA"], layers$gene[layers$layer == "Protein"])
  layers$in_both <- layers$gene %in% both
  write.csv(layers, file.path(output, FEC_POINTS), row.names = FALSE)
  test <- function(E, design, tt, layer, only = NULL) {
    use <- layers[layers$layer == layer & (is.null(only) | layers$gene %in% only), ]
    idx <- lapply(split(use$gene, factor(use$group, EP_GROUPS_EXPANDED)), function(g) which(rownames(E) %in% g))
    c1 <- camera(E, idx, design, 2, inter.gene.cor = NA, sort = FALSE)
    c2 <- camera(E, idx, design, 2, inter.gene.cor = .01, sort = FALSE)
    set.seed(1); r <- mroast(E, idx, design, 2, set.statistic = "mean", nrot = 99999, sort = "none")
    data.frame(layer = layer, set = if (is.null(only)) "all measured" else "in both", class = names(idx), n = lengths(idx),
      mean_t = vapply(idx, function(i) mean(tt[i]), 0), background_mean_t = mean(tt),
      down_fraction = vapply(idx, function(i) mean(tt[i] < 0), 0),
      sex_biased = vapply(split(use$q < .05, factor(use$group, EP_GROUPS_EXPANDED)), sum, 0L),
      p_zero_roast = r$PValue, q_zero_roast = p.adjust(r$PValue, "BH"), correlation = c1$Correlation,
      p_camera = c1$PValue, q_camera = p.adjust(c1$PValue, "BH"),
      p_camera_preset = c2$PValue, q_camera_preset = p.adjust(c2$PValue, "BH"))
  }
  res <- rbind(test(rna, design_r, t_r, "RNA"), test(p, design_p, t_pc, "Protein"),
               test(rna, design_r, t_r, "RNA", both), test(p, design_p, t_pc, "Protein", both))
  write.csv(res, file.path(output, FEC_TESTS), row.names = FALSE)
  options(width = 250); shown <- res; shown[] <- lapply(shown, function(v) if (is.numeric(v)) signif(v, 3) else v)
  print(shown[-1], row.names = FALSE)
  # the whole panel, without direction: the share of enzymes at BH q < 0.05 against the rest, per layer
  for (l in c("RNA", "Protein")) {
    all_q <- if (l == "RNA") stats::setNames(fits$sex$adj.P.Val, rownames(fits$sex)) else stats::setNames(saved$adj.P.Val, saved$ID)
    m <- names(all_q) %in% layers$gene[layers$layer == l]; f <- fisher.test(m, all_q < .05)
    cat(sprintf("%s: %d of %d enzymes sex-biased (%.0f%%), rest %.0f%%, OR %.2f, p %.2g; female %d, male %d\n", l,
      sum(m & all_q < .05), sum(m), 100 * mean(all_q[m] < .05), 100 * mean(all_q[!m] < .05), f$estimate, f$p.value,
      sum(layers$q[layers$layer == l] < .05 & layers$t[layers$layer == l] < 0),
      sum(layers$q[layers$layer == l] < .05 & layers$t[layers$layer == l] > 0)))
  }
  invisible(list(points = layers, tests = res))
}

if (sys.nframe() == 0L) fec_run()
