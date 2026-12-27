### Cell death and stress in every in vitro experiment (Figure S17E) ###
#
# Every in vitro experiment is checked for an apoptotic/cell-death signature, as a key
# supplementary panel beside the zonation markers: how healthy the hepatocytes are after
# 2.5 days in culture is a standard question about these experiments.
#
# The manuscript already says of one arm, the C22:0 ceramide of CSB335, that it
# remodels the transcriptome "without inducing an apoptotic signature". That rests on
# a single hallmark GSEA (Figure S11B, HALLMARK_APOPTOSIS NES -1.19, BH 0.20). This
# script asks the same question of every arm of every primary-hepatocyte experiment in
# the paper, against that experiment's own control, and then asks the absolute question
# the claim really needs: how do the cultured cells compare with hepatocytes that never
# went into culture.
#
# Two questions, two contrasts, one panel:
#
#   (1) Did the perturbation stress the cells? Each arm against its own control
#       (Neg2 for the siRNA rounds, vehicle VO for the lipid treatments), replicate
#       set blocked, limma-voom, then fgsea on the moderated t statistic. This is the
#       scoring the repository already uses: msigdbr Mus musculus hallmark collection
#       "H" and fgsea, exactly as scripts/reports/c22_ceramide_chain_specificity.R
#       computes chain_specificity/tables/c22_hallmark_gsea.csv for Figure S11B.
#       Hallmark has no necroptosis set, so one Reactome set is added from the same
#       msigdbr release for that one programme; it is named in the legend.
#
#   (2) How do cultured cells compare with liver? The control wells of the three
#       salmon-quantified experiments against freshly isolated, magnetically sorted
#       hepatocytes (TFN29, data/RNA/sorted_hepatocytes/tfn29/). That comparison is
#       sound in assay and annotation and in nothing else: TFN29 and CSB334/335/336
#       come off the same nf-core/rnaseq (star_salmon) pipeline with a byte-identical
#       gene annotation -- the gene_id and gene_name columns of all four files have
#       the same MD5, a55d7c6fd161d08e7dddf855663d6546, over the same 56,941 rows --
#       but from different animals in a different batch, so it is read as direction
#       and order of magnitude and never as a calibrated effect size. Only the five
#       female TFN29 donors (M6-M10) are used, because every cultured well is female.
#
#       The March and April transfection rounds are deliberately NOT in contrast (2).
#       Their matrices come from a different annotation build (55,973-55,985 gene
#       symbols against the salmon trio's 56,941 Ensembl ids) and a different counting
#       route, so a culture-versus-liver fold change across that join would measure the
#       pipeline as much as the biology. They are in contrast (1), where every arm is
#       compared only with a control counted the same way.
#
# What this panel can and cannot claim. A transcriptome is not a viability assay. It
# cannot count dead cells, because cells that have already lysed contribute no RNA, and
# it cannot measure caspase activity, membrane integrity or ATP. What it can say is
# whether the transcriptional programmes of apoptosis, p53, necroptosis, ER stress and
# oxidative stress are induced -- which is what "an apoptotic signature" means in the
# sentence the manuscript already prints.
#
# Inputs (all tracked):
#   data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb33{4,5,6}.tsv
#   data/RNA/primary_hepatocytes/20250319transfections/merged_counts_matrix_*_with_gene_symbols.csv
#   data/RNA/primary_hepatocytes/20250325transfections/merged_counts_matrix_*_with_gene_symbols.csv
#   data/RNA/primary_hepatocytes/20250423transfections/merged_counts_matrix_*_with_gene_symbols_and_groups.csv
#   data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv
#
# Run:
#   Rscript scripts/reports/invitro_cell_health.R
#
# Writes results/figure_panels/FigureS17/FigureS17E.pdf and tables to
# results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cell_health/tables/.

## ---- locate this script's own directory ------------------------------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
SCRIPT_DIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", file.path(SCRIPT_DIR, "..", "figures"))
FCGL_FIGDIR <- normalizePath(FCGL_FIGDIR, mustWork = TRUE)
Sys.setenv(FCGL_FIGDIR = FCGL_FIGDIR)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))   # sources fcgl_paths.R, defines FCGL_REPO
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(limma)
  library(edgeR)
})

repo <- function(...) file.path(FCGL_REPO, ...)
out_tab <- repo("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                "in_vitro_validation/cell_health/tables")
panel_dir <- repo("results/figure_panels/FigureS17")
for (d in c(out_tab, panel_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
source(repo("scripts/reports/manuscript_panel_io.R"))   # msp_theme, manuscript_panel_graphics

set.seed(1)

## ---- the programmes scored -------------------------------------------------
##
## Five rows of the panel. The first four are the cell-death programmes the panel is for;
## oxidative stress is the fifth because it is the other programme a reader expects a
## two-day primary culture to have turned on. The full hallmark collection is scored
## for every arm and written to the table, so the five shown are a display choice and
## not a search: nothing was picked after seeing the answer.
PROGRAMMES <- c(
  "Apoptosis"        = "HALLMARK_APOPTOSIS",
  "p53"              = "HALLMARK_P53_PATHWAY",
  "Necroptosis"      = "REACTOME_REGULATED_NECROSIS",
  "ER stress"        = "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "Oxidative stress" = "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY")

## ---- reading the three count-matrix formats --------------------------------

## nf-core/rnaseq salmon output with a condition row above the header.
read_salmon_counts <- function(path, batch, conditions) {
  header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  input <- utils::read.delim(path, skip = 1L, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(identical(names(input)[1:2], c("gene_id", "gene_name")))
  counts <- as.matrix(input[, -(1:2), drop = FALSE])
  rownames(counts) <- input$gene_id
  condition <- trimws(header[-(1:2)])
  stopifnot(identical(condition, rep(conditions, 4L)),
    identical(colnames(counts), sprintf("%s_%02d", batch, seq_along(condition))),
    all(is.finite(counts) & counts >= 0), all(colSums(counts) > 0))
  ## The four replicate sets run as four consecutive blocks of one well per condition.
  block <- rep(seq_len(4L), each = length(conditions))
  list(counts = counts, gene = input$gene_name, condition = condition, block = block,
    batch = batch)
}

## The April round: a gene-symbol matrix with a group row above the sample row.
read_april_counts <- function(path) {
  raw <- utils::read.csv(path, header = FALSE, colClasses = "character", check.names = FALSE)
  counts <- as.matrix(raw[-c(1L, 2L), -1L])
  storage.mode(counts) <- "double"
  rownames(counts) <- raw[-c(1L, 2L), 1L]
  samples <- as.character(unlist(raw[2L, -1L], use.names = FALSE))
  colnames(counts) <- samples
  condition <- trimws(tolower(as.character(unlist(raw[1L, -1L], use.names = FALSE))))
  levels <- c("neg2", "cyp2b9", "cyp2c38", "cyp2d9", "sult3a1", "mtmr11")
  stopifnot(setequal(condition, levels), all(table(condition) == 4L),
    all(is.finite(counts) & counts >= 0 & counts == floor(counts)))
  ## Replicate set from the sequencing lane id, as assay_april_blocked_counts() derives
  ## it in scripts/reports/cohort_panels_assay_responses.R: the 24 libraries were
  ## submitted in well order, two id steps apart, six wells to a set.
  stopifnot(all(grepl("^AS-[0-9]+-LR-80048$", samples)))
  lane <- as.integer(sub("^AS-([0-9]+)-.*$", "\\1", samples))
  stopifnot(identical(sort(lane), seq.int(min(lane), length.out = 24L, by = 2L)))
  well <- as.integer((lane - min(lane)) / 2) + 1L
  stopifnot(identical(condition[order(well)], rep(levels, 4L)))
  list(counts = counts, gene = rownames(counts), condition = condition,
    block = (well - 1L) %/% 6L + 1L, batch = "2025-04-23")
}

## The two March rounds: a plain gene-symbol matrix, two replicate sets in column order.
read_march_counts <- function(counts_path, metadata_path, batch, levels) {
  counts <- as.matrix(utils::read.csv(counts_path, row.names = 1L, check.names = FALSE))
  metadata <- utils::read.csv(metadata_path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  stopifnot(identical(names(metadata), c("sample", "target")),
    identical(metadata$sample, colnames(counts)),
    identical(metadata$target, rep(levels, 2L)),
    all(is.finite(counts) & counts >= 0), all(colSums(counts) > 0))
  list(counts = counts, gene = rownames(counts), condition = metadata$target,
    block = rep(seq_len(2L), each = length(levels)), batch = batch)
}

## ---- one limma-voom fit per experiment, every arm against its own control ---
##
## The recipe is assay_csb_fit()'s in scripts/reports/cohort_panels_assay_transcripts.R:
## filterByExpr, TMM, voom with adaptive.span fixed at FALSE (limma >= 3.64 defaults to
## TRUE; the repository pins it at every call so the fits do not move with the library
## version), replicate set as a fixed effect, and every arm contrasted with the control.
fit_experiment <- function(input, control) {
  condition <- factor(input$condition, levels = unique(input$condition))
  model <- make.names(levels(condition))
  levels(condition) <- model
  block <- factor(input$block)
  design <- stats::model.matrix(~ 0 + condition + block)
  colnames(design) <- sub("^condition", "", colnames(design))
  stopifnot(control %in% input$condition, !anyNA(condition),
    qr(design)$rank == ncol(design))
  dge <- edgeR::DGEList(round(input$counts), group = condition)
  keep <- edgeR::filterByExpr(dge, group = condition)
  dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
  weighted <- limma::voom(dge, design, adaptive.span = FALSE)
  fit <- limma::lmFit(weighted, design)
  arms <- setdiff(unique(input$condition), control)
  contrasts <- limma::makeContrasts(
    contrasts = paste(make.names(arms), "-", make.names(control)), levels = design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, contrasts))
  gene <- input$gene[keep]
  message(input$batch, ": ", sum(keep), " of ", nrow(input$counts), " genes kept, ",
    length(arms), " arms against ", control)
  do.call(rbind, lapply(seq_along(arms), function(i) {
    tt <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none")
    data.frame(experiment = input$batch, arm = arms[i], control = control,
      gene_name = gene, logFC = tt$logFC, t = tt$t, P.Value = tt$P.Value,
      adj.P.Val = tt$adj.P.Val, row.names = NULL)
  }))
}

## ---- fgsea on the moderated t statistic ------------------------------------
score_sets <- function(stats_table, sets) {
  do.call(rbind, lapply(split(stats_table, ~ experiment + arm, drop = TRUE), function(d) {
    ## One statistic per symbol: fgsea takes a named vector, and the April and March
    ## matrices are already symbol-keyed, so the salmon ones have to be collapsed the
    ## same way. The most significant row wins, which is edgeR's filterByExpr order of
    ## preference in spirit and is recorded here so the choice is not invisible.
    d <- d[!is.na(d$gene_name) & d$gene_name != "", ]
    d <- d[order(d$P.Value), ]
    d <- d[!duplicated(d$gene_name), ]
    stat <- stats::setNames(d$t, d$gene_name)
    ## Seeded per contrast, not once for the script: fgsea's p values are sampled, so a
    ## single seed at the top would make every arm's result depend on how many arms ran
    ## before it, and adding an arm would move the numbers of all the others.
    set.seed(1)
    res <- fgsea::fgsea(sets, stat, minSize = 10, maxSize = 500, nproc = 1)
    data.frame(experiment = d$experiment[1L], arm = d$arm[1L], control = d$control[1L],
      pathway = res$pathway, size = res$size, NES = res$NES, pval = res$pval,
      padj = res$padj, n_genes_ranked = length(stat), row.names = NULL)
  }))
}

## ---- the gene sets ---------------------------------------------------------
##
## msigdbr's mouse hallmark collection, as Figure S11B uses it, plus the Reactome
## death sets hallmark has no equivalent for. The package version is recorded in the
## table so a later run that disagrees can be told apart from a change in the data.
msigdbr_version <- as.character(utils::packageVersion("msigdbr"))
hallmark <- msigdbr::msigdbr(species = "Mus musculus", collection = "H")
reactome <- msigdbr::msigdbr(species = "Mus musculus", collection = "C2",
  subcollection = "CP:REACTOME")
extra <- c("REACTOME_REGULATED_NECROSIS", "REACTOME_RIPK1_MEDIATED_REGULATED_NECROSIS",
  "REACTOME_INTRINSIC_PATHWAY_FOR_APOPTOSIS", "REACTOME_PYROPTOSIS")
reactome <- reactome[reactome$gs_name %in% extra, ]
stopifnot(length(unique(hallmark$gs_name)) == 50L,
  setequal(unique(reactome$gs_name), extra))
gene_sets <- c(split(hallmark$gene_symbol, hallmark$gs_name),
  split(reactome$gene_symbol, reactome$gs_name))
gene_sets <- lapply(gene_sets, unique)
stopifnot(all(PROGRAMMES %in% names(gene_sets)))

## ---- fit every experiment --------------------------------------------------
hep <- function(...) repo("data/RNA/primary_hepatocytes", ...)

experiments <- list(
  list(input = read_march_counts(
      hep("20250319transfections/merged_counts_matrix_20250319transfections_with_gene_symbols.csv"),
      hep("20250319transfections/metadata.csv"), "2025-03-19",
      c("neg2", "luc", "cyp2b9", "cyp2b13", "cyp2c38", "cyp2d9")),
    control = "neg2"),
  list(input = read_march_counts(
      hep("20250325transfections/merged_counts_matrix_20250325transfections_with_gene_symbols.csv"),
      hep("20250325transfections/metadata.csv"), "2025-03-25",
      c("neg2", "sult3a1", "abcb1a", "cyp2a4", "mtmr11", "mindy3", "esco2", "kitl")),
    control = "neg2"),
  list(input = read_april_counts(hep("20250423transfections",
      "merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv")),
    control = "neg2"),
  list(input = read_salmon_counts(hep("salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv"),
      "CSB334", c("Neg2", "Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1")),
    control = "Neg2"),
  list(input = read_salmon_counts(hep("salmon/salmon.merged.gene_counts_length_scaled_csb335.tsv"),
      "CSB335", c("VO", "C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer", "SM", "LPS")),
    control = "VO"),
  list(input = read_salmon_counts(hep("salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv"),
      "CSB336", c("Neg2", "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a")),
    control = "Neg2"))

per_gene <- do.call(rbind, lapply(experiments, function(e) fit_experiment(e$input, e$control)))
within <- score_sets(per_gene, gene_sets)
within$comparison <- "Arm vs own control"

## ---- culture against freshly isolated hepatocytes --------------------------
##
## TFN29: a pericentral and a periportal magnetically sorted fraction from each of ten
## wild-type mice, M1-M5 male and M6-M10 female. Only the five females are used, and
## both fractions of each, so the reference is a zone-balanced whole-hepatocyte average
## of five animals. The mouse is carried in the design, so the two fractions of one
## animal are not treated as independent.
tfn29_path <- repo("data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv")
tfn29 <- utils::read.delim(tfn29_path, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(names(tfn29)[1:2], c("gene_id", "gene_name")))
female <- grep("^M(6|7|8|9|10)_(PC|PP)$", names(tfn29), value = TRUE)
stopifnot(length(female) == 10L)

fresh_vs_culture <- do.call(rbind, lapply(experiments[4:6], function(e) {
  input <- e$input
  ## The annotation is byte-identical across the four salmon files, asserted here rather
  ## than assumed: if a future re-quantification changes one of them this stops.
  stopifnot(identical(tfn29$gene_id, rownames(input$counts)),
    identical(tfn29$gene_name, input$gene))
  control_wells <- input$condition == e$control
  stopifnot(sum(control_wells) == 4L)
  counts <- cbind(as.matrix(tfn29[, female]), input$counts[, control_wells, drop = FALSE])
  group <- factor(c(rep("Fresh", length(female)), rep("Culture", sum(control_wells))),
    levels = c("Fresh", "Culture"))
  ## Mouse for the fresh libraries, replicate set for the cultured wells; one blocking
  ## factor over both, because no animal is shared between them and nothing links a
  ## replicate set to a mouse.
  donor <- factor(c(sub("_(PC|PP)$", "", female),
    paste0("well", input$block[control_wells])))
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  dge <- edgeR::DGEList(round(counts), group = group)
  keep <- edgeR::filterByExpr(dge, group = group)
  dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
  weighted <- limma::voom(dge, design, adaptive.span = FALSE)
  correlation <- limma::duplicateCorrelation(weighted, design, block = donor)
  fit <- limma::lmFit(weighted, design, block = donor,
    correlation = correlation$consensus.correlation)
  fit <- limma::eBayes(limma::contrasts.fit(fit,
    limma::makeContrasts(Culture - Fresh, levels = design)))
  tt <- limma::topTable(fit, number = Inf, sort.by = "none")
  message(input$batch, " vs fresh: ", sum(keep), " genes kept, duplicateCorrelation ",
    sprintf("%.3f", correlation$consensus.correlation))
  data.frame(experiment = input$batch, arm = paste(input$batch, e$control),
    control = "TFN29 fresh hepatocytes", gene_name = input$gene[keep],
    logFC = tt$logFC, t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val,
    row.names = NULL)
}))

absolute <- score_sets(fresh_vs_culture, gene_sets)
absolute$comparison <- "Control wells vs fresh hepatocytes"

scores <- rbind(within, absolute)
scores$msigdbr_version <- msigdbr_version

## ---- tables ----------------------------------------------------------------
experiment_labels <- c(
  "2025-03-19" = "Mar I", "2025-03-25" = "Mar II", "2025-04-23" = "Apr",
  "CSB334" = "CSB334", "CSB335" = "CSB335", "CSB336" = "CSB336")

## Row labels. The siRNA arms are named for the transcript the duplex was ordered
## against and are set in italic; the CSB335 arms are the applied lipid and are not.
## CSB334's duplex ordered against Elovl3 depletes Elovl1, because Elovl3 is not expressed
## in these hepatocytes, and the arm is reported as the Elovl1 knockdown throughout the
## paper (scripts/reports/csb334_elovl_arm_depletion.R). The key below stays the condition
## as it is written in the count matrix; only the printed label is the reported arm.
arm_labels <- c(
  luc = "*Luc*", cyp2b9 = "*Cyp2b9*", cyp2b13 = "*Cyp2b13*", cyp2c38 = "*Cyp2c38*",
  cyp2d9 = "*Cyp2d9*", sult3a1 = "*Sult3a1*", abcb1a = "*Abcb1a*", cyp2a4 = "*Cyp2a4*",
  mtmr11 = "*Mtmr11*", mindy3 = "*Mindy3*", esco2 = "*Esco2*", kitl = "*Kitl*",
  Cers6 = "*Cers6*", Elovl3 = "*Elovl1*", Elovl6 = "*Elovl6*", Scd1 = "*Scd1*",
  Sgms1 = "*Sgms1*", Pld1 = "*Pld1*", "Pld1 + Pld2" = "*Pld1* + *Pld2*",
  Rxra = "*Rxra*", Cebpb = "*Cebpb*", Pla2g4a = "*Pla2g4a*",
  "C16-Cer" = "C16:0 Cer", "C18-Cer" = "C18:0 Cer", "C22-Cer" = "C22:0 Cer",
  "C24-Cer" = "C24:1 Cer", SM = "SM", LPS = "LPS(18:0)",
  "CSB334 Neg2" = "CSB334 Neg2", "CSB335 VO" = "CSB335 vehicle",
  "CSB336 Neg2" = "CSB336 Neg2")

arm_order <- list(
  "2025-03-19" = c("luc", "cyp2b9", "cyp2b13", "cyp2c38", "cyp2d9"),
  "2025-03-25" = c("sult3a1", "abcb1a", "cyp2a4", "mtmr11", "mindy3", "esco2", "kitl"),
  "2025-04-23" = c("cyp2b9", "cyp2c38", "cyp2d9", "sult3a1", "mtmr11"),
  "CSB334" = c("Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1"),
  "CSB335" = c("C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer", "SM", "LPS"),
  "CSB336" = c("Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"))

display <- scores[scores$pathway %in% PROGRAMMES, ]
display$programme <- factor(names(PROGRAMMES)[match(display$pathway, PROGRAMMES)],
  levels = names(PROGRAMMES))
display$label <- arm_labels[display$arm]
## Five transcripts were knocked down in more than one round, so the printed row label
## is not unique. The factor level carries the experiment with it and the y scale
## strips it off again, which keeps the rows distinct without printing the round twice
## (it is already the facet strip).
display$row <- paste(display$experiment, display$label, sep = "\u001f")
stopifnot(!anyNA(display$programme), !anyNA(display$label))
strip_round <- function(x) sub("^.*\u001f", "", x)

write.csv(scores[order(scores$comparison, scores$experiment, scores$arm, scores$padj), ],
  file.path(out_tab, "cell_health_gene_set_scores.csv"), row.names = FALSE)
write.csv(display[order(display$comparison, display$experiment, display$arm, display$programme),
  c("comparison", "experiment", "arm", "control", "programme", "pathway", "size",
    "NES", "pval", "padj", "n_genes_ranked")],
  file.path(out_tab, "FigureS17E_points.csv"), row.names = FALSE)

## A few single genes, for readers who want the markers rather than the programmes.
markers <- c("Casp3", "Casp8", "Bax", "Bcl2l11", "Trp53", "Cdkn1a", "Mki67", "Ddit3",
  "Hspa5", "Ripk3", "Mlkl", "Alb", "Hnf4a", "Cyp2e1", "Cyp2f2", "Vim", "Krt19", "Afp")
write.csv(rbind(per_gene, fresh_vs_culture)[rbind(per_gene, fresh_vs_culture)$gene_name
  %in% markers, ], file.path(out_tab, "cell_death_marker_genes.csv"), row.names = FALSE)

## ---- the panel -------------------------------------------------------------
##
## The encoding is Figure S17D's, so the two read as a pair: a dot per cell, greyscale-
## free diverging fill, no axis lines, no ticks. Red and blue are the paper's sex
## colours and are not spent here; the scale runs bluish green (programme down) to
## orange (programme up), both from the Okabe-Ito set the CSB336 panels already use.
## A filled centre dot marks BH FDR < 0.05, which is how Figure S11A marks the same
## thing. The two contrasts are drawn as two plots rather than two facets of one,
## because the fill means a different comparison in each and stacking them in one
## matrix would invite a reader to compare a perturbation with a culture effect.
DOWN <- "#009E73"
UP <- "#E69F00"
## The scale saturates at +-2, as Figure S11A's heatmap saturates its log2 fold changes,
## because 177 of the 180 scores fall inside +-2 and a scale drawn to the largest of them
## would wash all 177 out. The three that saturate are written out beside the panel, all
## of them positive and all of them already marked significant, so the saturation can
## only understate a stress score and never invent one. Asserted, so that a future data
## change which pushes many cells off the end fails here instead of hiding them.
LIMIT <- 2
saturated <- display[abs(display$NES) > LIMIT, ]
write.csv(saturated[c("comparison", "experiment", "arm", "programme", "NES", "padj")],
  file.path(out_tab, "FigureS17E_saturated_cells.csv"), row.names = FALSE)
stopifnot("Too many cells of Figure S17E are off the ends of its colour scale" =
  nrow(saturated) <= 5L, all(saturated$NES > 0), max(abs(display$NES)) < 3)

cell_matrix <- function(data, strips) {
  significant <- data[data$padj < .05, ]
  plot <- ggplot2::ggplot(data, ggplot2::aes(programme, row, fill = NES)) +
    ggplot2::geom_point(shape = 21, size = 2.4, stroke = .25, colour = "black") +
    ggplot2::geom_point(data = significant, shape = 16, size = .62, colour = "black") +
    ggplot2::scale_fill_gradient2(low = DOWN, mid = "white", high = UP, midpoint = 0,
      limits = c(-LIMIT, LIMIT), breaks = c(-2, 0, 2), labels = msp_minus,
      oob = scales::squish, name = "Enrichment\nscore",
      guide = ggplot2::guide_colourbar(display = "rectangles")) +
    ggplot2::scale_x_discrete(position = "bottom") +
    ggplot2::scale_y_discrete(labels = strip_round) +
    ggplot2::labs(x = NULL, y = NULL) +
    msp_theme() + msp_plain_strips(size = 7) +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggtext::element_markdown(size = 7, colour = "black"),
      axis.text.x = ggplot2::element_text(size = 7, angle = 40, hjust = 1),
      panel.spacing.y = grid::unit(1.4, "mm"),
      legend.key.width = grid::unit(2.5, "mm"),
      legend.title = ggplot2::element_text(size = 7))
  if (strips) {
    plot <- plot + ggplot2::facet_grid(rows = ggplot2::vars(round),
      scales = "free_y", space = "free_y")
  }
  plot
}

within_display <- display[display$comparison == "Arm vs own control", ]
within_display$round <- factor(experiment_labels[within_display$experiment],
  levels = unname(experiment_labels))
within_display$row <- factor(within_display$row, levels = rev(unlist(
  mapply(function(round, arms) paste(round, arm_labels[arms], sep = "\u001f"),
    names(arm_order), arm_order, SIMPLIFY = FALSE), use.names = FALSE)))
stopifnot(nrow(within_display) == 33L * length(PROGRAMMES), !anyNA(within_display$row))

absolute_display <- display[display$comparison == "Control wells vs fresh hepatocytes", ]
absolute_display$row <- factor(absolute_display$row, levels = rev(paste(
  c("CSB334", "CSB335", "CSB336"),
  c("CSB334 Neg2", "CSB335 vehicle", "CSB336 Neg2"), sep = "\u001f")))
stopifnot(nrow(absolute_display) == 3L * length(PROGRAMMES), !anyNA(absolute_display$row))

top <- cell_matrix(within_display, strips = TRUE) +
  ggplot2::labs(title = "Each arm against its own control") +
  ggplot2::theme(axis.text.x = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = 7, face = "bold", hjust = 0))
bottom <- cell_matrix(absolute_display, strips = FALSE) +
  ggplot2::labs(title = "Control wells against freshly isolated hepatocytes") +
  ggplot2::theme(plot.title = ggplot2::element_text(size = 7, face = "bold", hjust = 0))

panel <- patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(33, 3)) +
  patchwork::plot_layout(guides = "collect")

manuscript_panel_graphics(panel, file.path(panel_dir, "FigureS17E"), 92, 138)
cat("Wrote", file.path(panel_dir, "FigureS17E.pdf"), "\n")

## ---- what the panel says, as numbers, for the legend and the Results -------
summarise <- function(data, pathway) {
  d <- data[data$pathway == pathway, ]
  sprintf("%s: %d of %d arms BH < 0.05 (%d up, %d down); NES %.2f to %.2f",
    sub("^(HALLMARK|REACTOME)_", "", pathway), sum(d$padj < .05), nrow(d),
    sum(d$padj < .05 & d$NES > 0), sum(d$padj < .05 & d$NES < 0),
    min(d$NES), max(d$NES))
}
notes <- c(
  "Arm versus own control, 33 arms:",
  vapply(PROGRAMMES, function(p) summarise(within[within$pathway == p, ], p), ""),
  "",
  "Control wells versus freshly isolated hepatocytes (TFN29), 3 experiments:",
  apply(absolute[absolute$pathway %in% PROGRAMMES, ][order(
    absolute[absolute$pathway %in% PROGRAMMES, ]$pathway), ], 1L, function(r)
    sprintf("  %-42s %-10s NES %6s  BH %s", r[["pathway"]], r[["experiment"]],
      format(round(as.numeric(r[["NES"]]), 2)), format(signif(as.numeric(r[["padj"]]), 2)))),
  "",
  sprintf("C22:0 ceramide, the arm the manuscript names: apoptosis NES %.2f, BH %.2f",
    within$NES[within$arm == "C22-Cer" & within$pathway == "HALLMARK_APOPTOSIS"],
    within$padj[within$arm == "C22-Cer" & within$pathway == "HALLMARK_APOPTOSIS"]),
  sprintf("msigdbr %s, fgsea %s", msigdbr_version, utils::packageVersion("fgsea")))
writeLines(notes, file.path(out_tab, "manuscript_numbers.txt"))
writeLines(notes)
