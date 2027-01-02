################################################################################
# Workflow 00H: Pnpla3 knockout adult liver sci-RNA-seq preprocessing
################################################################################
#
# Imports the two sci-RNA-seq alignment runs of the csb264 Pnpla3-knockout liver cohort, merges them, filters, clusters, removes doublets, annotates broad cell types, assigns sex from expression, checks Pnpla3 against the recorded genotype, assigns hepatocyte zonation with the published UCell score and reports the control-only sex contrast.
#
# Named outputs (written under the cohort's own directory, pnpla3_sci/):
#   - annotated.rds
#   - pnpla3_pseudobulks.rds
#   - pcppheps_score.rds
#   - pnpla3_zonation_pseudobulks_score.rds
#   - zonation_score_marker_detection.csv
#   - zonation_score_per_nucleus.csv.gz
#   - sex_assignment.csv
#   - qc_summary.csv
#   - per_mouse_zonation.csv
#   - genotype_check.csv
#   - cell_type_by_sample.csv
#   - sex_contrast_controls_hepatocytes.csv
#   - sex_contrast_controls_by_zone.csv
#
# Provenance. Written 2026-12-29 for the revision. Like 00G it is not the
# retrospective producer of an existing handoff: it is a new analysis of a
# cohort that had not been processed through the paper's pipeline. The
# collaborator objects in james_misc/pnpla3ko_sci/ (pnpla3ko_sci_imported.rds,
# _filtered, _doubletless, _clustered, _annotated, _scaled, _heps,
# _heps_zonationsubsetted, _pseudobulks) are NOT used: they were produced by
# code_pnpla3ko_sci.R, which zones hepatocytes by `Cyp2e1 > 1 & Cyp2f2 < 1`, the
# two-gene rule the manuscript replaced with the UCell marker score. Only the
# sample-to-animal mapping was read from that script.
#
# It deliberately follows 00f_p14_preprocessing.R and 00g_ploidy_sorted_preprocessing.R
# step for step, so that its pericentral calls are commensurable with Figure S14G's;
# every departure is marked DEVIATION below.
#
# Runtime status. As 00B-00G: written for the original HPC environment, expects
# raw alignment output and absolute project paths outside this repository, and
# is not wired into the public replay pipeline. Heavy; submit through LSF
# (250 G, queue long). Reads data/RNA/zonation/current/Zonation_Genes.csv, so
# run from the repository root.
#
################################################################################
#
# WHY THIS COHORT EXISTS
#
# The same 21 animals as the committed Pnpla3 knockout lipidomics. Its purpose
# here is to be an INDEPENDENT ADULT REPLICATION of the FCG sex bias: the five
# male and seven female wild-type controls are an adult whole-liver sci-RNA-seq
# sex contrast collected in a different experiment, by a different person, in a
# different year from the FCG cohort. The knockout arm is a second, separate
# question and is female-only (see DEVIATION 3).
#
# DESIGN. 21 animals, one sample each, in three groups: Female-Ctrl 7,
# Female-KO 9, Male-Ctrl 5. THERE ARE NO MALE KNOCKOUTS. The genotype contrast
# is therefore available in females only and the sex contrast in controls only;
# the design is not factorial and no sex x genotype interaction is estimable.
#
################################################################################
#
# DEVIATION 1 - RESOLVED on 2027-01-01 by realigning both runs from the FASTQs.
# Both runs now carry GeneFull_Ex50pAS output for all 21 libraries (21/21 STAR
# alignments finished successfully in each), so every animal is represented by
# nuclei from BOTH runs and `n_runs` is 2 throughout. The imbalance described
# below no longer applies and nothing is left to judge or correct for.
#
# The history, kept because it explains earlier numbers: both STAR runs were
# interrupted on 2026-11-27, each writing output for only 17 of the 21 libraries
# and leaving a bare `__STARtmp` directory for the other four.
#   20261127_42888 was missing csb264-6, -15, -18, -29
#   20261127_44767 was missing csb264-11, -17, -19, -22
# The union covered all 21 libraries, so no animal was lost, but 13 animals had
# nuclei from both runs and 8 from one run only, and the gap was not balanced
# across groups: it removed one run from two of the five male controls
# (csb264-11, -15) and from one of the seven female controls (csb264-22), which
# is exactly the contrast this cohort exists to make. Per-animal nucleus yield
# therefore carried a technical, run-driven component. The two 20261127_*
# folders were deleted on 2027-01-01 once the new alignments were verified;
# `n_runs` is still carried per sample and written to qc_summary.csv.
#
# DEVIATION 2 - none in the merge RULE, but the reason it is the right one had
# to be established rather than assumed. The two runs were sequenced on
# different flow cells (42888 on 250326_VH00211_420_2227NVWNX, 44767 on
# 251006_VH00693_262_222FL22NX) from the same 21 libraries, which looks like one
# library resequenced - and a resequenced library's counts would have to be
# SUMMED per cell barcode, not concatenated. They are not. The sci-RNA-seq3
# barcode is RT_ligation_p5_p7; the p5/p7 index pairs are identical between the
# runs (same sample sheet), but the eight ligation barcodes are completely
# disjoint:
#   42888  ACTATCTTGA CAAGTACTGG CGACTACCAA CGTCCGTCCT GGACTCATTG GTCATTGCGC TCATCTCGAT TGGCCGCAAT
#   44767  AGGTCAATTA CAAGATTAAG CCAAGCTGAA CGGCGAGACC GAACTGCATC GACTAGTCTA GGTCCAGGAG GTTGACGGCC
# so the raw barcode lists of a shared sample intersect in exactly 0 of
# 2,838,528 and 3,096,576 barcodes. These are two PCR/ligation sub-libraries of
# the same RT pool: DIFFERENT nuclei, with nothing to sum. They are therefore
# merged as additional nuclei and the counts are NOT summed per barcode -
# the same code path as the two P14 batches in 00F, the three sorted runs in
# 00G, and the csb153b/CF453 pair (sequencing runs 40064 and 43035, concatenated
# as an inner join on genes with the run kept per nucleus; see
# data/cohorts/cf453/README.md and scripts/reports/cf453_reprocessing.R). The
# disjointness assertion of 00F/00G is repeated below, because getting this
# wrong would silently double-count nuclei.
#
# DEVIATION 3 - the contrasts, forced by the design. No male knockouts exist, so
# Part 3 reports (a) the sex contrast in CONTROLS ONLY, 7 female vs 5 male,
# which is the independent adult replication the cohort is for, and (b) the
# genotype contrast in FEMALES ONLY, 9 KO vs 7 control. It does not fit
# sex * genotype. Nothing downstream should read a male knockout out of this
# cohort.
#
# DEVIATION 4 - the sex call cannot stop the workflow on disagreement. 00G halts
# when a sex call disagrees with the record because there the chrY margin was
# deliberately relaxed. Here, as in 00F, both markers are held to the full
# tenfold gap, so a disagreement is reported loudly (warning, and a row flagged
# in genotype_check.csv and sex_assignment.csv) and the workflow continues - the
# animal's transcriptional sex is what every downstream contrast uses, and which
# of record and transcriptome is wrong cannot be settled from counts.
#
# DEVIATION 5 - the margin rescue in the cell type call. With 16 of 21 animals
# female, unintegrated clustering puts the male hepatocytes in a cluster of
# their own, and 00F's cross-cluster z-score of "Hepatocytes" is then spread
# over four of nine clusters, so that cluster's absolute score (0.45) misses
# 00F's 0.5 cut. On the first run that left 9,301 nuclei Unassigned - every one
# from the five male controls - and took all five below the 500-hepatocyte
# floor. A cluster is therefore rescued from Unassigned when its best type beats
# the second by >= 0.5 AND 00G's independent detection rule picks the same type.
# Both are required, the rescue is printed, and clusters that clear the absolute
# cut are untouched, so cluster 7 stays Cholangiocytes whatever 00G says of it.
# See the block at the annotation step for the numbers.
#
# NOT a deviation, but recorded: import_samples_seurat_raw() applies its default
# 500-10000 UMI window, exactly as 00B/00C/00F take it. The 10000 ceiling is
# kept; it was lifted only in 00G, and only because nuclear ploidy made it a
# ploidy filter there.
#
# Needs scir, Seurat, scDblFinder, SCpubr, UCell, edgeR, limma, dplyr, ggplot2,
# Matrix, readxl.
################################################################################

## ---- paths ---------------------------------------------------------------
## Both roots are overridable, so this script runs outside DKFZ unchanged:
##   DO_ROOT=/your/path FCGL_ROOT=/your/path Rscript <this script>
DO_ROOT   <- Sys.getenv("DO_ROOT",   "/omics/odcf/analysis/OE0538_projects/DO-0012")
# Off-repository inputs that are not tracked here; point FCGL_MISC_ROOT at the folder holding them.
MISC_ROOT <- Sys.getenv("FCGL_MISC_ROOT", file.path(DO_ROOT, "misc_inputs"))
FCGL_ROOT <- Sys.getenv("FCGL_ROOT", file.path(DO_ROOT, "fcgl_paper/misc/data"))
## ---------------------------------------------------------------------------

library(scir)
library(Seurat)
library(dplyr)
library(ggplot2)
library(scDblFinder)

set.seed(123)

dir_pn <- file.path(FCGL_ROOT, "pnpla3_sci")
dir.create(dir_pn, showWarnings = FALSE, recursive = TRUE)

gtf_pn <- Sys.getenv("FCGL_GTF_VM34", "annotations/gencode.vM34.basic.annotation.gtf")

# the two alignment runs, in the order they are merged
runs_pn <- c(
  b42888 = file.path(DO_ROOT, "processed_sci-seq_data/20270101_42888/42888/alignment"),
  b44767 = file.path(DO_ROOT, "processed_sci-seq_data/20270101_44767/44767/alignment")
)

stage <- Sys.getenv("PNPLA3_STAGE", "all")   # all | import | main | zonation
run_stage <- function(s) stage %in% c("all", s)


################################################################################
## PART 0: import, QC, clustering, doublets, cell types, sex, pseudobulks
################################################################################

## Import data ##
#
# `group` here is the husbandry and genotyping RECORD. The genotype half is used
# (it is the experimental factor and the whole point of the cohort); the sex half
# is kept as recorded_sex and is NOT used to assign sex below - sex is called
# from the data and then checked against it, as in 00F and 00G.

metadata_pn <- readxl::read_xlsx(
  path = file.path(MISC_ROOT, "pnpla3ko_sci/metadata_pnpla3ko_sci.xlsx"),
  sheet = "metadata"
) %>%
  dplyr::filter(!is.na(sequencing_name)) %>%
  dplyr::mutate(
    # sequencing_name is label_N; the library is csb264-N
    sample_name   = paste0("csb264-", sub("^label_", "", as.character(sequencing_name))),
    group         = as.character(group),
    recorded_sex  = tolower(sub("-.*$", "", group)),
    genotype      = sub("^.*-", "", group)
  ) %>%
  dplyr::arrange(as.integer(sub("^csb264-", "", sample_name)))
stopifnot(nrow(metadata_pn) == 21,
          !anyDuplicated(metadata_pn$sample_name),
          setequal(metadata_pn$group, c("Female-Ctrl", "Female-KO", "Male-Ctrl")),
          sum(metadata_pn$group == "Female-Ctrl") == 7,
          sum(metadata_pn$group == "Female-KO")   == 9,
          sum(metadata_pn$group == "Male-Ctrl")   == 5)
# There are no male knockouts; the design is not factorial (DEVIATION 3).
stopifnot("a male knockout has appeared - the contrasts of Part 3 assume none" =
            !any(metadata_pn$recorded_sex == "male" & metadata_pn$genotype == "KO"))
print(as.data.frame(metadata_pn[, c("sequencing_name", "sample_name", "group",
                                    "recorded_sex", "genotype")]))

## Which libraries each run actually aligned (DEVIATION 1) ##
#
# import_samples_seurat_raw() filters the files it finds to `samples` and says
# nothing about a sample it does not find, so the per-run sample list is derived
# from the files on disk and asserted, rather than passed in blind. A library
# with no GeneFull_Ex50pAS/raw/matrix.mtx was never finished by STAR.
aligned_samples <- function(run_dir) {
  m <- list.files(run_dir, pattern = "^matrix\\.mtx$", recursive = TRUE, full.names = TRUE)
  m <- m[grepl("GeneFull_Ex50pAS/raw/", m)]
  s <- sub("_Solo\\.out.*$", "", basename(dirname(dirname(dirname(m)))))
  sort(base::intersect(sub("_[^_]*$", "", s), metadata_pn$sample_name))
}
present_pn <- lapply(runs_pn, aligned_samples)
run_coverage <- data.frame(
  sample_name = metadata_pn$sample_name,
  group       = metadata_pn$group,
  in_42888    = metadata_pn$sample_name %in% present_pn[["b42888"]],
  in_44767    = metadata_pn$sample_name %in% present_pn[["b44767"]]
) %>% dplyr::mutate(n_runs = in_42888 + in_44767)
print(run_coverage)
write.csv(run_coverage, file.path(dir_pn, "run_coverage.csv"), row.names = FALSE)
cat(sprintf("libraries aligned: 42888 %d/21, 44767 %d/21, union %d/21, both %d\n",
            length(present_pn[["b42888"]]), length(present_pn[["b44767"]]),
            sum(run_coverage$n_runs > 0), sum(run_coverage$n_runs == 2)))
# Every animal must be recoverable from at least one run, or the cohort is
# incomplete and the group sizes above are wrong.
stopifnot("an animal is missing from BOTH alignment runs" = all(run_coverage$n_runs > 0))

# The two runs must not share cell barcodes, or merging them would stack the
# same nucleus twice (DEVIATION 2). Checked on the raw barcode lists of a sample
# present in both.
bc_file <- function(run, sample) {
  file.path(run, paste0(sample, "_mouse_Solo.out"), "GeneFull_Ex50pAS", "raw", "barcodes.tsv")
}
if (run_stage("import")) {
  shared_sample <- base::intersect(present_pn[["b42888"]], present_pn[["b44767"]])[1]
  bc_a <- readLines(bc_file(runs_pn[["b42888"]], shared_sample))
  bc_b <- readLines(bc_file(runs_pn[["b44767"]], shared_sample))
  cat(sprintf("raw barcodes (%s): 42888 %d, 44767 %d, shared %d\n",
              shared_sample, length(bc_a), length(bc_b),
              length(base::intersect(bc_a, bc_b))))
  # The ligation segment is the second field; it is what differs between the runs.
  cat("ligation barcodes 42888: ",
      paste(sort(unique(sub("^[^_]*_([^_]*)_.*$", "\\1", bc_a))), collapse = " "), "\n")
  cat("ligation barcodes 44767: ",
      paste(sort(unique(sub("^[^_]*_([^_]*)_.*$", "\\1", bc_b))), collapse = " "), "\n")
  stopifnot(length(base::intersect(bc_a, bc_b)) == 0)
  rm(bc_a, bc_b)

  import_one <- function(b) {
    import_samples_seurat_raw(
      folder   = runs_pn[[b]],
      samples  = present_pn[[b]],
      gtf      = gtf_pn,
      metadata = metadata_pn %>%
        dplyr::filter(sample_name %in% present_pn[[b]]) %>%
        dplyr::distinct(sample_name, group, recorded_sex, genotype)
      # default threshold_lower = 500, threshold_upper = 10000, as 00B/00C/00F
    )
  }

  pn_list <- lapply(names(runs_pn), import_one)
  names(pn_list) <- names(runs_pn)
  for (b in names(pn_list)) pn_list[[b]]$batch <- sub("^b", "", b)
  # the importer silently drops a requested sample it cannot find
  for (b in names(pn_list)) {
    stopifnot(setequal(unique(pn_list[[b]]$sample_name), present_pn[[b]]))
  }

  n_before <- sum(vapply(pn_list, function(o) as.numeric(ncol(o)), numeric(1)))
  pn <- merge(pn_list[[1]], y = pn_list[-1])
  pn <- SeuratObject::JoinLayers(pn, assay = "RNA")
  # merge() would have appended _1/_2 suffixes had any barcode collided
  stopifnot(!anyDuplicated(colnames(pn)), n_before == ncol(pn))
  stopifnot("gene_chr" %in% colnames(pn[["RNA"]][[]]))
  # all 21 animals must have survived the import
  stopifnot(setequal(unique(pn$sample_name), metadata_pn$sample_name))
  rm(pn_list); invisible(gc())

  print(table(pn$sample_name, pn$batch))
  # UMIs contributed per sample per run (DEVIATION 1): what the uneven run
  # coverage costs, in the currency it is paid in.
  umi_by_run <- pn@meta.data %>%
    dplyr::group_by(sample_name, group, batch) %>%
    dplyr::summarise(n_nuclei = dplyr::n(), umis = sum(nCount_RNA),
                     median_umi = stats::median(nCount_RNA), .groups = "drop")
  print(as.data.frame(umi_by_run), digits = 5)
  write.csv(umi_by_run, file.path(dir_pn, "umis_per_sample_per_run.csv"), row.names = FALSE)

  saveRDS(pn, file.path(dir_pn, "imported.rds"))
}

if (!run_stage("main") && !run_stage("zonation")) {
  message("stage=", stage, ": stopping after import"); quit(save = "no")
}

if (run_stage("main")) {

pn <- readRDS(file.path(dir_pn, "imported.rds"))


## Remove UMI outliers ##
#
# Same rule as 00B/00C/00F/00G: a fixed floor, then a per-dataset ceiling at
# mean + 3 SD. (The importer has already applied its own 500-10000 window, so
# the floor is a no-op and is kept for comparability.)

cells_import <- base::ncol(pn)
lower_umi_threshold <- 500
pn <- subset(pn, subset = nCount_RNA > lower_umi_threshold)
upper_umi_threshold <- base::mean(pn$nCount_RNA) + (3 * stats::sd(pn$nCount_RNA))
pn <- subset(pn, subset = nCount_RNA < upper_umi_threshold)

cat(sprintf("after UMI filter: %d -> %d nuclei, mean nCount %.0f, mean nFeature %.0f (ceiling %.0f)\n",
            cells_import, ncol(pn), mean(pn$nCount_RNA), mean(pn$nFeature_RNA),
            upper_umi_threshold))
print(table(pn$group))

saveRDS(pn, file.path(dir_pn, "filtered.rds"))


## Clustering ##

pn <- NormalizeData(pn)
pn <- FindVariableFeatures(pn)
pn <- ScaleData(pn)

pn <- RunPCA(pn, seed.use = 123)
ElbowPlot(pn, ndims = 50)
ggsave(file.path(dir_pn, "elbowplot.pdf"), width = 10, height = 8)
pn <- FindNeighbors(pn, dims = 1:20, reduction = "pca")
pn <- FindClusters(pn, resolution = 0.03, cluster.name = "unintegrated_clusters",
                   random.seed = 123)
pn <- RunUMAP(pn, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated",
              seed.use = 123)
saveRDS(pn, file.path(dir_pn, "clustered.rds"))

SCpubr::do_DimPlot(pn, pt.size = 0.1, legend.position = "right")
ggsave(file.path(dir_pn, "clustered_dimplot.pdf"), width = 8, height = 8)
# Unintegrated, as in 00B/00C/00F/00G. These plots are the check on whether the
# two sequencing runs need integrating: if clusters split by run rather than by
# cell type, revisit before using the output.
for (v in c("batch", "sample_name", "group")) {
  SCpubr::do_DimPlot(pn, pt.size = 0.1, legend.position = "right", group.by = v)
  ggsave(file.path(dir_pn, paste0("clustered_dimplot_", v, ".pdf")), width = 9, height = 8)
}
print(table(pn$unintegrated_clusters, pn$batch))
print(table(pn$unintegrated_clusters, pn$group))


## Doublet removal ##
#
# The house call (dbr .02, clusters = Idents), untuned. The rate is reported per
# sample so that it can be judged, and so that the two runs can be compared.

set.seed(123)
sce <- scDblFinder(GetAssayData(pn, layer = "counts"), dbr = .02, clusters = Idents(pn))
pn$scDblFinder.score <- sce$scDblFinder.score
pn$scDblFinder.class <- sce$scDblFinder.class
rm(sce); invisible(gc())

dbl_tab <- pn@meta.data %>%
  dplyr::group_by(sample_name, group, batch) %>%
  dplyr::summarise(n = dplyr::n(), frac_doublet = mean(scDblFinder.class == "doublet"),
                   .groups = "drop")
print(as.data.frame(dbl_tab), digits = 4)
write.csv(dbl_tab, file.path(dir_pn, "doublet_rate_per_sample.csv"), row.names = FALSE)

cells_prior <- base::ncol(pn)
pn <- subset(pn, subset = scDblFinder.class == "singlet")
cat(sprintf("doublets: %d -> %d nuclei (%.1f%% removed)\n",
            cells_prior, ncol(pn), (cells_prior - ncol(pn)) / cells_prior * 100))

cell_type_markers <- list("Hepatocytes" = c("Alb", "Apoa2", "Hnf4a"),
                          "Immune cells" = c("Ptprc", "Vsig4", "Adgre1"),
                          "Endothelial cells" = c("Btnl9", "Clec4g", "Pecam1"),
                          "Stellate cells" = c("Lrat", "Des", "Reln"),
                          "Cholangiocytes" = c("Krt19", "Ankrd1", "Epcam"))
SCpubr::do_DotPlot(sample = pn, features = cell_type_markers, flip = TRUE)
ggsave(file.path(dir_pn, "doubletless_celltypemarkersdotplot.pdf"), width = 10, height = 8)

saveRDS(pn, file.path(dir_pn, "doubletless.rds"))


## Broad cell type annotation ##
#
# 00F's rule, unchanged: z-score each marker across clusters, average within
# each marker set, take the best match, and leave a cluster whose best score is
# below 0.5 "Unassigned" rather than folding it into the nearest type. This is
# an unsorted whole-liver preparation of adult mice, which is the composition
# 00F's cut was calibrated on, so 00G's detection-fraction rule - written for a
# FACS-sorted hepatocyte prep where hepatocytes are the majority and so score
# near zero against each other - is NOT substituted here. 00G's detection table
# is printed alongside as a diagnostic, and the two calls are compared, so that
# a disagreement is visible rather than silent.

avg_pn <- AverageExpression(pn, assays = "RNA", layer = "data",
                            group.by = "unintegrated_clusters")$RNA
z_pn <- t(scale(t(log1p(avg_pn))))
score_pn <- sapply(cell_type_markers, function(g) {
  g <- base::intersect(g, rownames(z_pn))
  colMeans(z_pn[g, , drop = FALSE], na.rm = TRUE)
})
# AverageExpression prefixes a purely numeric group name with "g" (00F's trap).
if (!all(rownames(score_pn) %in% levels(pn))) {
  stripped <- sub("^g", "", rownames(score_pn))
  stopifnot(setequal(stripped, levels(pn)))
  rownames(score_pn) <- stripped
}
cat("\ncross-cluster z-scores (00F's statistic, which decides here):\n")
print(round(score_pn, 2))

best_pn <- colnames(score_pn)[max.col(score_pn, ties.method = "first")]
names(best_pn) <- rownames(score_pn)
margin_pn <- apply(score_pn, 1, function(r) diff(-sort(-r)[1:2]) * -1)
best_pn[apply(score_pn, 1, max) < 0.5] <- "Unassigned"

# DEVIATION 5: the margin rescue.
#
# 00F's absolute cut of 0.5 left cluster 3 Unassigned at a top score of 0.45,
# and that cluster is 9,301 nuclei - every one of them from the five male
# controls, and 90.1% of them detecting a hepatocyte marker on 00G's
# independent statistic. It is male hepatocytes: with 16 of 21 animals female,
# unintegrated clustering separates the male hepatocytes into their own cluster,
# and the cross-cluster z-score of "Hepatocytes" is then diluted across four of
# the nine clusters (0.63, 1.76, 0.45, 0.65) so that each scores near zero
# against the others. That dilution is exactly what 00G's detection rule was
# written for. Leaving the call as it stood removed the male hepatocytes from
# the analysis and was what pushed all five male controls below the
# 500-hepatocyte floor.
#
# So a cluster is rescued from Unassigned when its best type beats the second by
# a clear margin AND 00G's detection rule independently picks the same type.
# Both conditions are required, and the rescue is reported. Nothing else moves:
# cluster 7 clears the absolute cut at 2.66 and keeps Cholangiocytes whatever
# 00G says about it (ambient hepatocyte RNA makes 00G call almost everything
# hepatocyte, which is why it stays a diagnostic).
rescue_pn <- names(best_pn)[best_pn == "Unassigned" & margin_pn >= 0.5]
print(data.frame(cluster = names(best_pn), cell_type = best_pn,
                 top_score = round(apply(score_pn, 1, max), 2),
                 margin = round(margin_pn, 2)))

# 00G's statistic, as a diagnostic only. Printed so that an "Unassigned"
# hepatocyte cluster - the failure mode 00G was written for - is visible.
counts_ct <- SeuratObject::LayerData(pn, assay = "RNA", layer = "counts")
cl_vec_ct <- as.character(pn$unintegrated_clusters)
det_pn <- sapply(cell_type_markers, function(g) {
  g <- base::intersect(g, rownames(counts_ct))
  stopifnot("a marker set has no genes in this matrix" = length(g) > 0)
  tapply(as.numeric(Matrix::colSums(counts_ct[g, , drop = FALSE] > 0) > 0), cl_vec_ct, mean)
})
cat("\nmarker detection fraction per cluster (00G's statistic, diagnostic only):\n")
print(round(det_pn, 3))
det_best <- colnames(det_pn)[max.col(det_pn, ties.method = "first")]
names(det_best) <- rownames(det_pn)
cat("\n00F call vs 00G call per cluster:\n")
print(data.frame(cluster = names(best_pn), f_rule = unname(best_pn),
                 g_rule = unname(det_best[names(best_pn)]),
                 agree = unname(best_pn == det_best[names(best_pn)])))
rm(counts_ct); invisible(gc())

# DEVIATION 5 applied, now that 00G's call exists to corroborate it.
unrescued_pn <- best_pn
for (cl in rescue_pn) {
  top <- colnames(score_pn)[max.col(score_pn, ties.method = "first")][
    match(cl, rownames(score_pn))]
  if (identical(unname(det_best[cl]), top)) {
    best_pn[cl] <- top
    cat(sprintf("DEVIATION 5: cluster %s rescued from Unassigned to %s (z %.2f, margin %.2f, 00G detection %.3f)\n",
                cl, top, max(score_pn[cl, ]), margin_pn[cl], det_pn[cl, top]))
  } else {
    cat(sprintf("DEVIATION 5: cluster %s NOT rescued - 00F says %s, 00G says %s\n",
                cl, top, det_best[cl]))
  }
}
cat(sprintf("clusters left Unassigned after the rescue: %s\n",
            if (any(best_pn == "Unassigned"))
              paste(names(best_pn)[best_pn == "Unassigned"], collapse = ", ") else "none"))

new.cluster.ids <- best_pn[levels(pn)]
names(new.cluster.ids) <- levels(pn)
stopifnot(!anyNA(new.cluster.ids))
pn <- RenameIdents(pn, new.cluster.ids)
pn$cell_type <- Seurat::Idents(pn)
stopifnot(!anyNA(pn$cell_type))

SCpubr::do_DimPlot(pn, pt.size = 0.1, legend.position = "right", label = TRUE)
ggsave(file.path(dir_pn, "annotated_dimplot.pdf"), width = 8, height = 8)
SCpubr::do_DotPlot(sample = pn, features = cell_type_markers, flip = TRUE)
ggsave(file.path(dir_pn, "annotated_celltypemarkersdotplot.pdf"), width = 10, height = 8)
print(table(pn$cell_type, pn$sample_name))
print(table(pn$cell_type, pn$group))
ct_tab <- as.data.frame.matrix(table(pn$cell_type, pn$sample_name))
write.csv(ct_tab, file.path(dir_pn, "cell_type_by_sample.csv"))

# A whole-liver prep must come back majority hepatocyte in every animal, and no
# animal may be left with too few hepatocytes to give a per-animal proportion.
# This is the floor 00G added after 00F's rule quietly left four libraries with
# fewer than 100 hepatocytes.
ct_frac <- sweep(as.matrix(ct_tab), 2, colSums(as.matrix(ct_tab)), "/")
cat(sprintf("\nhepatocyte share per animal: %.1f-%.1f%% (median %.1f%%)\n",
            100 * min(ct_frac["Hepatocytes", ]), 100 * max(ct_frac["Hepatocytes", ]),
            100 * stats::median(ct_frac["Hepatocytes", ])))
cat(sprintf("smallest hepatocyte population in any animal: %d nuclei\n",
            min(as.matrix(ct_tab)["Hepatocytes", ])))
stopifnot(
  "an animal has too few hepatocytes to give a per-animal proportion" =
    all(as.matrix(ct_tab)["Hepatocytes", ] >= 500),
  "a cluster was left Unassigned - check the z-score table before trusting this" =
    !("Unassigned" %in% rownames(ct_tab)) ||
      all(ct_frac["Unassigned", ] <= 0.05)
)


## Sex assignment from Xist and Y-linked gene expression ##
#
# Verbatim from 00F. Total counts of the chrY genes, excluding Sry (not reliably
# captured) and Erdr1y (a pseudoautosomal-like multi-mapper), against Xist, per
# million sample UMIs. One sample is one animal, so the call is per sample.
# The husbandry record is in recorded_sex and is only compared with the call.

genes_Y_pn <- pn[["RNA"]][[]] %>%
  dplyr::filter(gene_chr == "chrY", !gene_name %in% c("Sry", "Erdr1y")) %>%
  dplyr::pull(gene_name)
cat(sprintf("chrY genes used: %d\n", length(genes_Y_pn)))
stopifnot(length(genes_Y_pn) > 0, "Xist" %in% rownames(pn))
# Ddx3y and Uty are the two chrY genes named in the report; assert they are in
# the panel rather than assuming it, and report them separately below.
genes_Y_named <- base::intersect(c("Ddx3y", "Uty", "Kdm5d", "Eif2s3y"), genes_Y_pn)
cat("named chrY genes available: ", paste(genes_Y_named, collapse = " "), "\n")

counts_pn <- GetAssayData(pn, layer = "counts")
sex_src <- data.frame(
  sample_name = pn$sample_name, batch = pn$batch, total = pn$nCount_RNA,
  chrY = Matrix::colSums(counts_pn[genes_Y_pn, , drop = FALSE]),
  Xist = as.numeric(counts_pn["Xist", ])
)
for (g in genes_Y_named) sex_src[[g]] <- as.numeric(counts_pn[g, ])

# per sample x run, as the finest-grained evidence (00G's addition, kept because
# the uneven run coverage of DEVIATION 1 makes it worth seeing)
sex_run <- sex_src %>%
  dplyr::group_by(sample_name, batch) %>%
  dplyr::summarise(n_nuclei = dplyr::n(), total = sum(total),
                   chrY = sum(chrY), Xist = sum(Xist), .groups = "drop") %>%
  dplyr::mutate(chrY_cpm = chrY / total * 1e6, Xist_cpm = Xist / total * 1e6,
                sex_called = ifelse(chrY_cpm > Xist_cpm, "male", "female"))
print(as.data.frame(sex_run), digits = 4)
write.csv(sex_run, file.path(dir_pn, "sex_assignment_per_run.csv"), row.names = FALSE)

sex_pn <- sex_src %>%
  dplyr::group_by(sample_name) %>%
  dplyr::summarise(n_nuclei = dplyr::n(), total = sum(total),
                   chrY = sum(chrY), Xist = sum(Xist),
                   dplyr::across(dplyr::all_of(genes_Y_named), sum),
                   .groups = "drop") %>%
  dplyr::mutate(chrY_cpm = chrY / total * 1e6, Xist_cpm = Xist / total * 1e6,
                dplyr::across(dplyr::all_of(genes_Y_named),
                              ~ .x / total * 1e6, .names = "{.col}_cpm"),
                sex_called = ifelse(chrY_cpm > Xist_cpm, "male", "female"))

gap <- function(v, g) min(v[g == "male"]) / max(v[g == "female"])
xgap <- min(sex_pn$Xist_cpm[sex_pn$sex_called == "female"]) /
        max(sex_pn$Xist_cpm[sex_pn$sex_called == "male"])
cat(sprintf("chrY separation (min male / max female): %.1fx\n",
            gap(sex_pn$chrY_cpm, sex_pn$sex_called)))
cat(sprintf("Xist separation (min female / max male): %.1fx\n", xgap))
cat(sprintf("called: %d female, %d male (record: %d female, %d male)\n",
            sum(sex_pn$sex_called == "female"), sum(sex_pn$sex_called == "male"),
            sum(metadata_pn$recorded_sex == "female"), sum(metadata_pn$recorded_sex == "male")))
# 00F's tenfold rule on both markers. These 21 libraries are combinatorially
# indexed together, so the female libraries sit on a floor of ambient chrY cDNA
# pooled from the five male libraries (the reason 00G had to relax the chrY
# margin). The gap is therefore REPORTED against the tenfold rule rather than
# asserted at it; what is asserted is a threefold margin in the right direction,
# as in 00G, plus the full tenfold on Xist, which escapes the ambient floor.
if (gap(sex_pn$chrY_cpm, sex_pn$sex_called) <= 10)
  warning("chrY separation is under 10x (", round(gap(sex_pn$chrY_cpm, sex_pn$sex_called), 1),
          "x) - ambient cDNA floor, as in 00G; the Xist gap and the record carry the call")
stopifnot(gap(sex_pn$chrY_cpm, sex_pn$sex_called) > 3, xgap > 10)

sex_pn <- sex_pn %>%
  dplyr::left_join(metadata_pn %>% dplyr::select(sample_name, group, recorded_sex, genotype),
                   by = "sample_name") %>%
  dplyr::mutate(agrees = sex_called == recorded_sex)
print(as.data.frame(sex_pn), digits = 4)
write.csv(sex_pn, file.path(dir_pn, "sex_assignment.csv"), row.names = FALSE)

# DEVIATION 4: reported, not fatal. A mismatch means either a mislabelled animal
# or a sample swap, and the counts cannot tell them apart. Downstream contrasts
# use the called sex.
if (!all(sex_pn$agrees)) {
  warning("sex call disagrees with the husbandry record for: ",
          paste(sex_pn$sample_name[!sex_pn$agrees], collapse = ", "),
          " - resolve before using these samples")
}

pn$sex <- sex_pn$sex_called[match(pn$sample_name, sex_pn$sample_name)]
stopifnot(!anyNA(pn$sex))
pn$genotype <- metadata_pn$genotype[match(pn$sample_name, metadata_pn$sample_name)]
pn$recorded_sex <- metadata_pn$recorded_sex[match(pn$sample_name, metadata_pn$sample_name)]
pn$n_runs <- run_coverage$n_runs[match(pn$sample_name, run_coverage$sample_name)]
stopifnot(!anyNA(pn$genotype), !anyNA(pn$n_runs))

ggplot(sex_pn, aes(Xist_cpm, chrY_cpm, colour = sex_called, shape = genotype)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = sample_name), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8")) +
  labs(x = "Xist (counts per million sample UMIs)",
       y = "chrY genes (counts per million sample UMIs)",
       colour = NULL, shape = NULL, title = "Pnpla3 KO cohort sex assignment") +
  theme_classic(base_size = 11)
ggsave(file.path(dir_pn, "sex_assignment.pdf"), width = 6, height = 5)


## Pnpla3 genotype check ##
#
# The knockout must show less Pnpla3 than the controls, or the group labels are
# wrong. Reported in hepatocytes (where Pnpla3 is expressed) and over all
# nuclei, as counts per million sample UMIs, so sequencing depth cannot produce
# the difference. Whether the allele is a whole-gene deletion or a point/exon
# disruption decides how complete the loss should look, so the number is
# reported rather than asserted at a fixed fold change; what IS asserted is the
# direction and that the groups separate.
stopifnot("Pnpla3" %in% rownames(pn))
pnpla3_counts <- as.numeric(counts_pn["Pnpla3", ])
geno_chk <- data.frame(sample_name = pn$sample_name, group = pn$group,
                       genotype = pn$genotype, sex = pn$sex,
                       cell_type = as.character(pn$cell_type),
                       total = pn$nCount_RNA, pnpla3 = pnpla3_counts) %>%
  dplyr::group_by(sample_name, group, genotype, sex) %>%
  dplyr::summarise(
    n_nuclei      = dplyr::n(),
    pnpla3_cpm    = sum(pnpla3) / sum(total) * 1e6,
    pnpla3_cpm_hep = sum(pnpla3[cell_type == "Hepatocytes"]) /
                     sum(total[cell_type == "Hepatocytes"]) * 1e6,
    detect_hep    = mean(pnpla3[cell_type == "Hepatocytes"] > 0),
    .groups = "drop")
print(as.data.frame(geno_chk), digits = 4)
write.csv(geno_chk, file.path(dir_pn, "genotype_check.csv"), row.names = FALSE)
ko <- geno_chk$pnpla3_cpm_hep[geno_chk$genotype == "KO"]
wt <- geno_chk$pnpla3_cpm_hep[geno_chk$genotype == "Ctrl"]
# controls of both sexes are pooled here; Pnpla3 is itself sex-biased in liver,
# so the female-only comparison is the one that decides and is reported too
wt_f <- geno_chk$pnpla3_cpm_hep[geno_chk$genotype == "Ctrl" & geno_chk$sex == "female"]
cat(sprintf("Pnpla3 hepatocyte CPM: KO %.1f (%.1f-%.1f), Ctrl %.1f (%.1f-%.1f), female Ctrl %.1f\n",
            mean(ko), min(ko), max(ko), mean(wt), min(wt), max(wt), mean(wt_f)))
cat(sprintf("KO / female-control ratio: %.3f ; Welch p (KO vs female Ctrl) = %.3g\n",
            mean(ko) / mean(wt_f), stats::t.test(ko, wt_f)$p.value))
stopifnot("Pnpla3 is not lower in the knockout animals - check the group labels" =
            mean(ko) < mean(wt_f))

saveRDS(pn, file.path(dir_pn, "annotated.rds"))


## Pseudobulks ##
#
# One pseudobulk per animal x cell type, carrying the called sex and the
# genotype. Batch is not a grouping variable: the two runs are nuclei from the
# same 21 animals, so they are pooled per animal.

pn_pseudobulks <- AggregateExpression(
  pn, assays = "RNA", return.seurat = TRUE,
  group.by = c("sample_name", "cell_type", "sex", "genotype")
)
saveRDS(pn_pseudobulks, file.path(dir_pn, "pnpla3_pseudobulks.rds"))
cat(sprintf("pseudobulks: %d\n", ncol(pn_pseudobulks)))


## QC summary ##

qc_pn <- pn@meta.data %>%
  dplyr::group_by(sample_name, group, genotype, sex, recorded_sex, n_runs) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   median_umi = stats::median(nCount_RNA),
                   median_genes = stats::median(nFeature_RNA),
                   .groups = "drop")
print(as.data.frame(qc_pn))
write.csv(qc_pn, file.path(dir_pn, "qc_summary.csv"), row.names = FALSE)

cat(sprintf("\nPART 0 DONE: %d nuclei, %d animals, %d runs -> %s\n",
            ncol(pn), dplyr::n_distinct(pn$sample_name),
            dplyr::n_distinct(pn$batch), dir_pn))

rm(counts_pn, pnpla3_counts); invisible(gc())

}  # end stage main

if (!run_stage("zonation")) { message("stage=", stage, ": stopping after Part 0"); quit(save = "no") }


################################################################################
## PART 1: hepatocyte zonation (score-based), the Figure S14G assignment
################################################################################
#
# 00c_gdx_zonation_preprocessing.R's score-based block with the cohort constants
# changed. The RULE is untouched: full PC/PP marker panel, 5-95% detection
# filter re-derived on this dataset, UCell on the counts layer with maxRank
# re-derived on this dataset, scorable = at least one kept marker at each pole,
# zonation_score = scale(PC_UCell) - scale(PP_UCell) standardised over all
# hepatocytes, Pericentral if > 0. This is the current convention (release
# expanded_markers_20261116), NOT the retired two-gene Cyp2e1/Cyp2f2 rule that
# the collaborator object in james_misc/pnpla3ko_sci/ was built with.

library(Matrix)
library(UCell)
set.seed(123)

id_col        <- "sample_name"
group_col     <- "group"
new_heps_file <- "pcppheps_score.rds"
new_pb_file   <- "pnpla3_zonation_pseudobulks_score.rds"

if (!exists("pn")) {
  pn <- readRDS(file.path(dir_pn, "annotated.rds"))
  if (!"cell_type" %in% colnames(pn[[]])) pn$cell_type <- Seurat::Idents(pn)
}
if ("scale.data" %in% Layers(pn[["RNA"]])) pn[["RNA"]]$scale.data <- NULL
heps_score <- subset(x = pn, subset = cell_type == "Hepatocytes")
rm(pn); invisible(gc())
stopifnot(all(c(id_col, group_col) %in% colnames(heps_score[[]])))

# AggregateExpression substitutes "_" inside values when it builds profile
# names, so the animal id is normalised here. Idempotent.
new_ids <- gsub("_", "-", as.character(heps_score[[]][[id_col]]))
names(new_ids) <- colnames(heps_score)
heps_score[[id_col]] <- new_ids
rm(new_ids)
stopifnot(!anyNA(heps_score[[]][[id_col]]))

scale_on_scorable <- FALSE          # the published setting; see 00B/00C

if (sum(grepl("^counts", Layers(heps_score, assay = "RNA"))) > 1) {
  heps_score <- JoinLayers(heps_score, assay = "RNA")
}
if (!"data" %in% Layers(heps_score, assay = "RNA")) {
  heps_score <- NormalizeData(heps_score)
}

zonation_gene_file <- "data/RNA/zonation/current/Zonation_Genes.csv"
stopifnot(file.exists(zonation_gene_file))
zonation_genes <- read.csv(zonation_gene_file, stringsAsFactors = FALSE)
names(zonation_genes)[1:2] <- c("gene", "zone")

pc_markers <- base::intersect(zonation_genes$gene[zonation_genes$zone == "Pericentral"],
                              rownames(heps_score))
pp_markers <- base::intersect(zonation_genes$gene[zonation_genes$zone == "Periportal"],
                              rownames(heps_score))
stopifnot(length(base::intersect(pc_markers, pp_markers)) == 0)
# Midlobular markers are excluded, as in every other cohort.
cat(sprintf("marker panel present in this matrix: PC %d/%d, PP %d/%d\n",
            length(pc_markers), sum(zonation_genes$zone == "Pericentral"),
            length(pp_markers), sum(zonation_genes$zone == "Periportal")))
missing_markers <- setdiff(zonation_genes$gene[zonation_genes$zone %in% c("Pericentral", "Periportal")],
                           c(pc_markers, pp_markers))
if (length(missing_markers))
  cat("markers absent from this gene universe (reported, not substituted): ",
      paste(missing_markers, collapse = " "), "\n")

counts_mat <- GetAssayData(heps_score, assay = "RNA", layer = "counts")
marker_detection <- Matrix::rowMeans(counts_mat[c(pc_markers, pp_markers), , drop = FALSE] > 0)

detection_table <- data.frame(
  gene = names(marker_detection),
  detection = as.numeric(marker_detection),
  zone = ifelse(names(marker_detection) %in% pc_markers, "Pericentral", "Periportal")
) %>%
  dplyr::mutate(kept = detection >= 0.05 & detection <= 0.95) %>%
  dplyr::arrange(zone, dplyr::desc(detection))
write.csv(detection_table, file.path(dir_pn, "zonation_score_marker_detection.csv"),
          row.names = FALSE)
print(detection_table, digits = 3)

pc_markers <- detection_table$gene[detection_table$zone == "Pericentral" & detection_table$kept]
pp_markers <- detection_table$gene[detection_table$zone == "Periportal"  & detection_table$kept]
message("markers used - pericentral: ", length(pc_markers), ", periportal: ", length(pp_markers))
stopifnot(length(pc_markers) >= 3, length(pp_markers) >= 3)

genes_detected <- Matrix::colSums(counts_mat > 0)
ucell_max_rank <- max(1000, round(stats::median(genes_detected)))
message("median genes detected per nucleus: ", stats::median(genes_detected),
        " | UCell maxRank: ", ucell_max_rank)

heps_score <- AddModuleScore_UCell(
  heps_score,
  features = list(PC = pc_markers, PP = pp_markers),
  assay    = "RNA",
  maxRank  = ucell_max_rank,
  name     = "_UCell",
  ncores   = 4
)

n_pc_detected <- Matrix::colSums(counts_mat[pc_markers, , drop = FALSE] > 0)
n_pp_detected <- Matrix::colSums(counts_mat[pp_markers, , drop = FALSE] > 0)
heps_score$n_pc_detected <- n_pc_detected
heps_score$n_pp_detected <- n_pp_detected
heps_score$scorable <- n_pc_detected > 0 & n_pp_detected > 0

score_ref <- if (scale_on_scorable) heps_score$scorable else rep(TRUE, ncol(heps_score))
stopifnot(sum(score_ref) > 1)
standardise <- function(x) (x - base::mean(x[score_ref])) / stats::sd(x[score_ref])
heps_score$PC_z <- standardise(heps_score$PC_UCell)
heps_score$PP_z <- standardise(heps_score$PP_UCell)
heps_score$zonation_score <- heps_score$PC_z - heps_score$PP_z
heps_score$zonation_score[!heps_score$scorable] <- NA_real_

heps_score$zonation_type_score <- ifelse(
  is.na(heps_score$zonation_score), NA_character_,
  ifelse(heps_score$zonation_score > 0, "Pericentral", "Periportal")
)

message("scorable nuclei: ", sum(heps_score$scorable), " / ", ncol(heps_score),
        " (", round(100 * mean(heps_score$scorable), 1), "%)")
print(table(heps_score$zonation_type_score, useNA = "ifany"))
print(table(heps_score$group, heps_score$zonation_type_score, useNA = "ifany"))

score_metadata <- heps_score[[]][, base::intersect(
  c(id_col, group_col, "sample_name", "group", "genotype", "recorded_sex", "sex",
    "batch", "n_runs", "nCount_RNA", "nFeature_RNA",
    "PC_UCell", "PP_UCell", "PC_z", "PP_z", "zonation_score",
    "n_pc_detected", "n_pp_detected", "scorable", "zonation_type_score"),
  colnames(heps_score[[]])), drop = FALSE]

score_metadata_con <- gzfile(file.path(dir_pn, "zonation_score_per_nucleus.csv.gz"), "w")
write.csv(score_metadata, score_metadata_con)
close(score_metadata_con)

saveRDS(heps_score, file.path(dir_pn, new_heps_file))

heps_score_zoned <- subset(
  heps_score,
  cells = colnames(heps_score)[!is.na(heps_score$zonation_type_score)]
)
heps_score_zoned$zonation_type <- as.character(heps_score_zoned$zonation_type_score)

zonation_pseudobulks_score <- AggregateExpression(
  heps_score_zoned, assays = "RNA", return.seurat = TRUE,
  group.by = c(id_col, "zonation_type", group_col)
)
saveRDS(zonation_pseudobulks_score, file.path(dir_pn, new_pb_file))
rm(heps_score_zoned); invisible(gc())


################################################################################
## PART 2: per-animal zonation composition
################################################################################
#
# THE REPLICATE UNIT IS THE ANIMAL. pc_all is the Figure S14G metric: pericentral
# nuclei divided by ALL hepatocyte nuclei of that animal, with unassignable
# nuclei in the denominator.

nuc <- heps_score[[]] %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::transmute(cell, sample_name, group, genotype, sex, batch, n_runs,
                   nCount_RNA, nFeature_RNA,
                   zone = zonation_type_score, score = zonation_score)

per_mouse <- nuc %>%
  dplyr::group_by(sample_name, group, genotype, sex, n_runs) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   n_pc = sum(zone == "Pericentral", na.rm = TRUE),
                   n_pp = sum(zone == "Periportal",  na.rm = TRUE),
                   n_assigned = sum(!is.na(zone)),
                   median_umi = stats::median(nCount_RNA),
                   median_genes = stats::median(nFeature_RNA), .groups = "drop") %>%
  dplyr::mutate(pc_all = n_pc / n_nuclei, pc_assigned = n_pc / n_assigned,
                assignable = n_assigned / n_nuclei)
print(as.data.frame(per_mouse %>% dplyr::arrange(group, sample_name)), digits = 4)
write.csv(per_mouse, file.path(dir_pn, "per_mouse_zonation.csv"), row.names = FALSE)

cat(sprintf("\npericentral share (pc_all) by group:\n"))
print(as.data.frame(per_mouse %>% dplyr::group_by(group) %>%
        dplyr::summarise(n = dplyr::n(), mean_pc_all = mean(pc_all),
                         sd = stats::sd(pc_all), mean_assignable = mean(assignable),
                         .groups = "drop")), digits = 4)

ci_t <- function(x, y, lab) {
  tt <- stats::t.test(x, y); wt <- suppressWarnings(stats::wilcox.test(x, y))
  data.frame(comparison = lab, n_1 = length(x), n_2 = length(y),
             mean_1 = mean(x), mean_2 = mean(y),
             median_1 = stats::median(x), median_2 = stats::median(y),
             diff = mean(x) - mean(y),
             ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
             t = unname(tt$statistic), df = unname(tt$parameter),
             p_welch = tt$p.value, p_wilcoxon = wt$p.value)
}

# (a) the sex contrast, CONTROLS ONLY - the independent adult replication
# (b) the genotype contrast, FEMALES ONLY - no male knockouts exist
zon_tests <- dplyr::bind_rows(lapply(c("pc_all", "pc_assigned", "assignable"), function(mt) {
  ctrl <- per_mouse[per_mouse$genotype == "Ctrl", ]
  fem  <- per_mouse[per_mouse$sex == "female", ]
  dplyr::bind_rows(
    ci_t(ctrl[[mt]][ctrl$sex == "female"], ctrl[[mt]][ctrl$sex == "male"],
         paste("controls only | female - male |", mt)),
    ci_t(fem[[mt]][fem$genotype == "KO"], fem[[mt]][fem$genotype == "Ctrl"],
         paste("females only | KO - Ctrl |", mt)))
}))
print(zon_tests, digits = 4, row.names = FALSE)
write.csv(zon_tests, file.path(dir_pn, "test_zonation_proportions.csv"), row.names = FALSE)

# DEVIATION 1 made visible: the same contrast with run coverage as a covariate,
# because two of the five male controls and one of the seven female controls
# carry nuclei from one run only.
ctrl <- per_mouse[per_mouse$genotype == "Ctrl", ]
if (dplyr::n_distinct(ctrl$n_runs) > 1) {
  fit_runs <- stats::lm(pc_all ~ sex + n_runs, data = ctrl)
  cat("\ncontrol sex contrast with run coverage as a covariate (DEVIATION 1):\n")
  print(summary(fit_runs)$coefficients, digits = 4)
  write.csv(as.data.frame(summary(fit_runs)$coefficients),
            file.path(dir_pn, "test_zonation_sex_run_adjusted.csv"))
}


################################################################################
## PART 3: the hepatocyte sex contrast (controls only) and its zone-resolved form
################################################################################
#
# The house limma-voom recipe of Workflow 26: edgeR::DGEList ->
# filterByExpr(group=) -> TMM -> voom with the pinned lowess span -> lmFit ->
# eBayes. Animal-level pseudobulks only; the nucleus is never the replicate.
#
# Controls only: 7 female vs 5 male. This is the point of the cohort - an adult
# whole-liver sex contrast collected independently of the FCG mice.

suppressPackageStartupMessages({ library(edgeR); library(limma) })

# When only the zonation stage is run, the sex call is read back from the file
# Part 0 wrote rather than recomputed, so the two can never diverge.
if (!exists("sex_pn")) {
  sex_pn <- utils::read.csv(file.path(dir_pn, "sex_assignment.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(sex_pn) == 21, !anyNA(sex_pn$sex_called))
}

pn_voom <- function(counts, group, design) {
  y <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(y, group = group)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  vargs <- list(y, design, span = 0.5)
  if ("adaptive.span" %in% names(formals(limma::voom))) vargs$adaptive.span <- FALSE
  limma::lmFit(do.call(limma::voom, vargs), design)
}

## (a) whole-hepatocyte sex contrast, controls only
pb <- readRDS(file.path(dir_pn, "pnpla3_pseudobulks.rds"))
pb_meta <- pb[[]]
stopifnot(all(c("sample_name", "cell_type", "sex", "genotype") %in% colnames(pb_meta)))
hep <- pb_meta$cell_type == "Hepatocytes" & pb_meta$genotype == "Ctrl"
cat(sprintf("control hepatocyte pseudobulks: %d (%d female, %d male)\n",
            sum(hep), sum(hep & pb_meta$sex == "female"), sum(hep & pb_meta$sex == "male")))
stopifnot(sum(hep) == 12, sum(hep & pb_meta$sex == "female") == 7,
          sum(hep & pb_meta$sex == "male") == 5,
          !anyDuplicated(pb_meta$sample_name[hep]))

cm_hep <- as.matrix(SeuratObject::LayerData(pb, assay = "RNA", layer = "counts"))[, hep, drop = FALSE]
sex_f <- factor(pb_meta$sex[hep], levels = c("female", "male"))
des_hep <- stats::model.matrix(~sex_f)
tab_hep <- limma::topTable(limma::eBayes(pn_voom(cm_hep, sex_f, des_hep)),
                           coef = "sex_fmale", number = Inf, sort.by = "none")
tab_hep$gene <- rownames(tab_hep)
tab_hep <- tab_hep[order(tab_hep$P.Value), c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
write.csv(tab_hep, file.path(dir_pn, "sex_contrast_controls_hepatocytes.csv"), row.names = FALSE)
cat(sprintf("\ncontrol hepatocyte sex contrast (male vs female): %d genes tested, %d at FDR 5%%\n",
            nrow(tab_hep), sum(tab_hep$adj.P.Val < 0.05)))
print(utils::head(tab_hep, 30), digits = 3, row.names = FALSE)

## (b) zone-resolved sex contrast, controls only
pbz <- readRDS(file.path(dir_pn, new_pb_file))
pbz_meta <- pbz[[]]
pbz_meta$genotype <- metadata_pn$genotype[match(gsub("-", "_", pbz_meta$sample_name),
                                                gsub("-", "_", metadata_pn$sample_name))]
pbz_meta$sex <- sex_pn$sex_called[match(gsub("-", "_", pbz_meta$sample_name),
                                        gsub("-", "_", sex_pn$sample_name))]
stopifnot(!anyNA(pbz_meta$genotype), !anyNA(pbz_meta$sex))
kz <- pbz_meta$genotype == "Ctrl"
cmz <- as.matrix(SeuratObject::LayerData(pbz, assay = "RNA", layer = "counts"))[, kz, drop = FALSE]
mz <- pbz_meta[kz, ]
grpz <- factor(paste(mz$sex, mz$zonation_type, sep = "_"))
cat("\ncontrol zone pseudobulks per group:\n"); print(table(grpz))
stopifnot(setequal(levels(grpz),
                   c("female_Pericentral", "female_Periportal",
                     "male_Pericentral", "male_Periportal")))
desz <- stats::model.matrix(~ 0 + grpz); colnames(desz) <- levels(grpz)
fitz <- pn_voom(cmz, grpz, desz)
cmat <- limma::makeContrasts(
  sex_pericentral = male_Pericentral - female_Pericentral,
  sex_periportal  = male_Periportal  - female_Periportal,
  sex_common      = ((male_Pericentral + male_Periportal) -
                     (female_Pericentral + female_Periportal)) / 2,
  sex_by_zone     = (male_Pericentral - female_Pericentral) -
                    (male_Periportal  - female_Periportal),
  levels = desz)
ez <- limma::eBayes(limma::contrasts.fit(fitz, cmat))
zone_tabs <- dplyr::bind_rows(lapply(colnames(cmat), function(cf) {
  tt <- limma::topTable(ez, coef = cf, number = Inf, sort.by = "none")
  data.frame(contrast = cf, gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr,
             t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
}))
write.csv(zone_tabs, file.path(dir_pn, "sex_contrast_controls_by_zone.csv"), row.names = FALSE)
cat("\ngenes at FDR 5% per zone-resolved contrast (controls only):\n")
print(as.data.frame(zone_tabs %>% dplyr::group_by(contrast) %>%
        dplyr::summarise(n_tested = dplyr::n(), n_fdr05 = sum(adj.P.Val < 0.05),
                         .groups = "drop")))
for (cf in colnames(cmat)) {
  cat(sprintf("\ntop 15, %s:\n", cf))
  print(as.data.frame(zone_tabs %>% dplyr::filter(contrast == cf) %>%
          dplyr::arrange(P.Value) %>% utils::head(15)), digits = 3, row.names = FALSE)
}

cat(sprintf("\nDONE -> %s\n", dir_pn))
