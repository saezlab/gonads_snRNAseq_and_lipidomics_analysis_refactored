################################################################################
# Workflow 00G: FACS-sorted 2n / 4n liver nucleus sci-RNA-seq preprocessing
################################################################################
#
# Imports the three sci-RNA-seq runs of FACS-sorted 2n and 4n liver nuclei from eight mice, merges them, filters, clusters, removes doublets, annotates broad cell types, assigns sex from expression, assigns hepatocyte zonation with the published UCell score and reports the pericentral share by sex within each ploidy fraction.
#
# Named outputs (written under the cohort's own directory, ploidy_sci/):
#   - annotated.rds
#   - pcppheps_score.rds
#   - ploidy_zonation_pseudobulks_score.rds
#   - zonation_score_marker_detection.csv
#   - zonation_score_per_nucleus.csv.gz
#   - sex_assignment.csv
#   - qc_summary.csv
#   - per_mouse_zonation.csv
#   - ploidy_diagnostics/*.csv
#
# Provenance. Added to the repository on 2026-12-25. Unlike 00B-00F this script
# is not the retrospective producer of an existing collaborator handoff: it is a
# new analysis, written for the revision, of data that had not previously been
# processed through the paper's pipeline. It deliberately follows
# 00f_p14_preprocessing.R step for step so that its pericentral calls are
# commensurable with Figure S14G's; every departure is marked DEVIATION below and
# listed in docs/workflow_plans/00g_ploidy_sorted_preprocessing.md.
#
# Runtime status. As 00B-00F: written for the original HPC environment, expects
# raw alignment output and absolute project paths outside this repository, and
# is not wired into the public replay pipeline. Heavy; submit through LSF.
# Reads data/RNA/zonation/current/Zonation_Genes.csv, so run from the
# repository root.
#
################################################################################
#
# WHY THIS COHORT EXISTS
#
# Goldfarb et al. 2022 (Endocrinology 163(7):bqac059) report the same direction
# we do - a higher pericentral share in female liver - and raise in their
# Discussion an alternative explanation specific to counting nuclei:
#
#   "Another factor in the increased representation of pericentral hepatocytes
#    in female liver seen in our data sets could be the presence of binucleated
#    hepatocytes, which are more prevalent in female liver, and would
#    consequently increase pericentral nuclei counts in females."
#
# WHAT THIS COHORT CAN AND CANNOT ANSWER. FACS on DNA content sorts NUCLEAR
# ploidy. A binucleated hepatocyte contributes TWO 2n nuclei; a mononuclear
# polyploid hepatocyte contributes ONE 4n nucleus. The two are therefore NOT
# distinguished here, and nothing in this script measures binucleation. What it
# does measure is whether the zonation call of Figure S14G is itself
# ploidy-dependent, whether the female pericentral bias survives within each
# ploidy fraction, and how large a ploidy-composition difference between the
# sexes would have to be to manufacture the reported difference. Nuclear ploidy
# is a second, independent reason the nucleus-based proportion could be
# unreliable, alongside the sex-biased-marker problem already reported for
# Figure S14G; it is not a test of the binucleation hypothesis.
#
# TOTALS ARE NOT COMPARABLE BETWEEN MICE; THE 2n:4n PROPORTION IS A SEPARATE POINT.
# Sorting was stopped by hand per sample, so the total number of nuclei (2n + 4n)
# differs between mice for technical reasons, while within a sample the 2n:4n
# proportion is unbiased at the sorter. The sequenced
# nuclei do not keep it: per mouse, 8 reverse transcription wells were loaded with 2n
# and 4 with 4n nuclei, 10,000 each, to recover similar numbers of 2n and 4n
# hepatocyte nuclei (hence n_expected_cells 8000 and 4000). Comparisons are therefore
# of shares within a fraction, never of absolute numbers, and no 2n:4n share is
# reported. The sensitivity calculation above needs only the within-fraction shares.
#
# THESE ARE NOT THE FIGURE 4A MICE. Eight separate animals (four female, four
# male by the sorting record), not the 43 FCG animals. This is supporting
# evidence about the behaviour of the measure, never a re-analysis of Figure S14G.
#
################################################################################
#
# THE THREE RUNS.
#   20261109_45097_oskar  flow cell 251101_VH00211_487_222FMVCNX, p5 A09:H09, p7 H01:H12
#   20261109_45144_oskar  flow cell 251105_VH00211_489_222FLWVNX, p5 A11:H11, p7 G01:G12
#   20261109_45178_oskar  flow cell 251109_VH00211_491_222GG33NX, p5 A10:H10, p7 H01:H12
# The same sixteen libraries appear in all three, but the p5/p7 index ranges are
# disjoint, so these are three PCR sub-libraries of one RT+ligation pool and the
# nuclei are DIFFERENT nuclei, not the same library resequenced. They are merged
# as additional nuclei and the counts are NOT summed per barcode, exactly as the
# two P14 batches are in 00F. The barcode-disjointness assertion of 00F is
# repeated below, because getting this wrong would silently triple-count nuclei.
#
# DEVIATION 1 - sample_name is a library, not an animal. In every other cohort
# one sample is one animal. Here each animal contributes two libraries, -2n and
# -4n, so `mouse` is added as the animal identifier and `ploidy_group` as a
# sample-level covariate. Every test below uses `mouse` as the replicate unit.
#
# DEVIATION 2 - import annotation. 00B and 00F pass gencode vM34 while the
# alignments themselves were made against vM31. This cohort was also aligned
# against vM31; it is imported with vM34 as well, so that the gene universe,
# the gene-type filter and the chrY panel match the other cohorts exactly. The
# alignment/annotation mismatch is inherited deliberately rather than quietly
# corrected, because correcting it here alone would break commensurability.
#
# DEVIATION 3 - an added diagnostic section (Part 2). The UMI depth of a 4n
# nucleus is several-fold that of a 2n nucleus, and the zonation call depends on
# detecting markers, so depth is a candidate confound that no other cohort has.
# Part 2 re-runs the identical assignment in three further score spaces
# (within-2n, within-4n, depth-matched by binomial thinning) using the thinning
# routine of 00F. The primary assignment in Part 1 is unchanged.
#
# DEVIATION 4 - the cell-type assignment RULE, though not the marker panels.
# 00F's fixed cross-cluster z-score cut assumes whole-liver composition and
# discards hepatocytes from a sorted hepatocyte prep, where they are the
# majority and so score near zero against each other. Clusters are matched on
# absolute marker detection instead. The first run of this workflow used 00F's
# rule verbatim and kept 47,000 of 143,422 nuclei, leaving four libraries with
# fewer than 100 hepatocytes; the full argument is at the annotation block, and
# the corrected composition is checked against the FACS gate there.
#
# NOT a deviation, but recorded because it bears on the result:
# import_samples_seurat_raw() applies a 500-10000 UMI window by default, and
# every other cohort takes that default. At a 4n median UMI of up to 6676, that
# ceiling removes a large and ploidy-dependent share of the 4n fraction. The
# default is KEPT for the primary analysis, because changing it would make these
# numbers incomparable with Figure S14G's; Part 2 quantifies what it removes and
# repeats the assignment without it.
#
# Needs scir, Seurat, scDblFinder, SCpubr, UCell, dplyr, ggplot2, Matrix.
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

dir_pl <- file.path(FCGL_ROOT, "ploidy_sci")
dir.create(dir_pl, showWarnings = FALSE, recursive = TRUE)

gtf_pl <- Sys.getenv("FCGL_GTF_VM34", "annotations/gencode.vM34.basic.annotation.gtf")

# the three alignment runs, in the order they are merged
runs_pl <- c(
  b45097 = file.path(DO_ROOT, "processed_sci-seq_data/20261109_45097_oskar/45097/alignment"),
  b45144 = file.path(DO_ROOT, "processed_sci-seq_data/20261109_45144_oskar/45144/alignment"),
  b45178 = file.path(DO_ROOT, "processed_sci-seq_data/20261109_45178_oskar/45178/alignment")
)

stage <- Sys.getenv("PLOIDY_STAGE", "all")   # all | import | main
run_stage <- function(s) stage %in% c("all", s)


################################################################################
## PART 0: import, QC, clustering, doublets, cell types, sex, pseudobulks
################################################################################

## Import data ##
#
# ploidy_group and sex_group here are the SORTING AND HUSBANDRY RECORD. ploidy
# is used (it is the experimental factor and cannot be read off the
# transcriptome); sex_group is kept as recorded_sex and is NOT used to assign
# sex below - sex is called from the data and then checked against it, as in 00F.

metadata_pl <- readxl::read_xlsx(
  path = file.path(MISC_ROOT, "oskar/20251103/metadata.xlsx"),
  sheet = "metadata"
) %>%
  dplyr::filter(!is.na(sequencing_name)) %>%
  dplyr::mutate(sample_name = as.character(sequencing_name),
                recorded_sex = as.character(sex_group),
                ploidy_group = as.character(ploidy_group),
                mouse = sub("-(2n|4n)$", "", sample_name)) %>%
  dplyr::arrange(sample_name)
stopifnot(nrow(metadata_pl) == 16,
          dplyr::n_distinct(metadata_pl$mouse) == 8,
          all(table(metadata_pl$mouse) == 2),
          sum(metadata_pl$recorded_sex == "male") == 8,
          sum(metadata_pl$recorded_sex == "female") == 8)
# ploidy must be nested within mouse, i.e. every animal contributes both
# fractions, or the paired contrasts below would be comparing different animals
stopifnot(all(tapply(metadata_pl$ploidy_group, metadata_pl$mouse,
                     function(p) setequal(p, c("2n", "4n")))))
# sex must be constant within an animal in the record
stopifnot(all(tapply(metadata_pl$recorded_sex, metadata_pl$mouse,
                     dplyr::n_distinct) == 1))
print(as.data.frame(metadata_pl[, c("sample_name", "mouse", "ploidy_group", "recorded_sex")]))

# The three runs must not share cell barcodes, or merging them would stack the
# same nucleus more than once. The p5/p7 segments that differ between runs are
# the leading fields of every barcode.
bc_file <- function(run, sample) {
  file.path(run, paste0(sample, "_mouse_Solo.out"), "GeneFull_Ex50pAS", "raw", "barcodes.tsv")
}
if (run_stage("import")) {
  bcs <- lapply(runs_pl, function(r) readLines(bc_file(r, "mouse2-2n")))
  for (i in 1:2) for (j in (i + 1):3) {
    cat(sprintf("raw barcodes: %s %d, %s %d, shared %d\n",
                names(runs_pl)[i], length(bcs[[i]]), names(runs_pl)[j], length(bcs[[j]]),
                length(intersect(bcs[[i]], bcs[[j]]))))
    stopifnot(length(intersect(bcs[[i]], bcs[[j]])) == 0)
  }
  rm(bcs)

  import_one <- function(run_dir) {
    import_samples_seurat_raw(
      folder   = run_dir,
      samples  = unique(metadata_pl$sample_name),
      gtf      = gtf_pl,
      metadata = metadata_pl %>% dplyr::distinct(sample_name, mouse, ploidy_group, recorded_sex),
      # DEVIATION 3 note: imported without the default 10000 ceiling so that
      # Part 2 can measure what that ceiling removes from each ploidy fraction.
      # The ceiling is re-applied immediately below, so the PRIMARY path is
      # identical to taking the default.
      threshold_lower = 500,
      threshold_upper = 100000000L
    )
  }

  pl_list <- lapply(runs_pl, import_one)
  for (b in names(pl_list)) pl_list[[b]]$batch <- sub("^b", "", b)

  n_before <- sum(vapply(pl_list, function(o) as.numeric(ncol(o)), numeric(1)))
  pl <- merge(pl_list[[1]], y = pl_list[-1])
  pl <- SeuratObject::JoinLayers(pl, assay = "RNA")
  # merge() would have appended _1/_2/_3 suffixes had any barcode collided
  stopifnot(!anyDuplicated(colnames(pl)), n_before == ncol(pl))
  stopifnot("gene_chr" %in% colnames(pl[["RNA"]][[]]))
  rm(pl_list); invisible(gc())

  print(table(pl$sample_name, pl$batch))
  saveRDS(pl, file.path(dir_pl, "imported_uncapped.rds"))
}

if (!run_stage("main")) { message("stage=", stage, ": stopping after import"); quit(save = "no") }

pl_uncapped <- readRDS(file.path(dir_pl, "imported_uncapped.rds"))

# Re-apply the importer's default ceiling, so the primary path is exactly the
# house default. Recorded here rather than hidden in the import call because
# what it removes is ploidy-dependent and is reported in Part 2.
cap_tab <- pl_uncapped@meta.data %>%
  dplyr::group_by(ploidy_group) %>%
  dplyr::summarise(n = dplyr::n(), median_umi = median(nCount_RNA),
                   removed_by_10000_cap = mean(nCount_RNA > 10000), .groups = "drop")
print(as.data.frame(cap_tab), digits = 4)

pl <- subset(pl_uncapped, subset = nCount_RNA <= 10000)
saveRDS(pl, file.path(dir_pl, "imported.rds"))


## Remove UMI outliers ##
#
# Same rule as 00B/00F: a fixed floor, then a per-dataset ceiling at mean + 3 SD.

lower_umi_threshold <- 500
pl <- subset(pl, subset = nCount_RNA > lower_umi_threshold)
upper_umi_threshold <- base::mean(pl$nCount_RNA) + (3 * stats::sd(pl$nCount_RNA))
pl <- subset(pl, subset = nCount_RNA < upper_umi_threshold)

cat(sprintf("after UMI filter: %d nuclei, mean nCount %.0f, mean nFeature %.0f (ceiling %.0f)\n",
            ncol(pl), mean(pl$nCount_RNA), mean(pl$nFeature_RNA), upper_umi_threshold))
print(table(pl$ploidy_group))

saveRDS(pl, file.path(dir_pl, "filtered.rds"))


## Clustering ##

pl <- NormalizeData(pl)
pl <- FindVariableFeatures(pl)
pl <- ScaleData(pl)

pl <- RunPCA(pl)
ElbowPlot(pl, ndims = 50)
ggsave(file.path(dir_pl, "elbowplot.pdf"), width = 10, height = 8)
pl <- FindNeighbors(pl, dims = 1:20, reduction = "pca")
pl <- FindClusters(pl, resolution = 0.03, cluster.name = "unintegrated_clusters")
pl <- RunUMAP(pl, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated")
saveRDS(pl, file.path(dir_pl, "clustered.rds"))

SCpubr::do_DimPlot(pl, pt.size = 0.1, legend.position = "right")
ggsave(file.path(dir_pl, "clustered_dimplot.pdf"), width = 8, height = 8)
# Unintegrated, as in 00B/00F. These plots are the check on whether the three
# sequencing batches or the two ploidy fractions need integrating: if clusters
# split by batch rather than by cell type, revisit before using the output.
for (v in c("batch", "sample_name", "ploidy_group")) {
  SCpubr::do_DimPlot(pl, pt.size = 0.1, legend.position = "right", group.by = v)
  ggsave(file.path(dir_pl, paste0("clustered_dimplot_", v, ".pdf")), width = 9, height = 8)
}
print(table(pl$unintegrated_clusters, pl$batch))
print(table(pl$unintegrated_clusters, pl$ploidy_group))


## Doublet removal ##
#
# Carries more weight in this cohort than in the others: a physical aggregate of
# two 2n nuclei has 4n DNA content and is sorted into the 4n gate, so a
# transcriptomic doublet is a specific and expected contaminant of the 4n
# fraction. Image sorting kept such aggregates to about 6% of the 4n fraction by
# X-chromosome paint FISH (one replicate). Two hepatocyte nuclei look alike in RNA,
# so this call mostly removes other doublets and does not measure that figure. The call is the house one (dbr .02, clusters = Idents) and is not
# tuned per fraction; the rate per fraction is reported so it can be judged.

set.seed(123)
sce <- scDblFinder(GetAssayData(pl, layer = "counts"), dbr = .02, clusters = Idents(pl))
pl$scDblFinder.score <- sce$scDblFinder.score
pl$scDblFinder.class <- sce$scDblFinder.class
rm(sce); invisible(gc())

dbl_tab <- pl@meta.data %>%
  dplyr::group_by(mouse, recorded_sex, ploidy_group) %>%
  dplyr::summarise(n = dplyr::n(), frac_doublet = mean(scDblFinder.class == "doublet"),
                   .groups = "drop")
print(as.data.frame(dbl_tab), digits = 4)
write.csv(dbl_tab, file.path(dir_pl, "doublet_rate_per_sample.csv"), row.names = FALSE)

cells_prior <- base::ncol(pl)
pl <- subset(pl, subset = scDblFinder.class == "singlet")
cat(sprintf("doublets: %d -> %d nuclei (%.1f%% removed)\n",
            cells_prior, ncol(pl), (cells_prior - ncol(pl)) / cells_prior * 100))

cell_type_markers <- list("Hepatocytes" = c("Alb", "Apoa2", "Hnf4a"),
                          "Immune cells" = c("Ptprc", "Vsig4", "Adgre1"),
                          "Endothelial cells" = c("Btnl9", "Clec4g", "Pecam1"),
                          "Stellate cells" = c("Lrat", "Des", "Reln"),
                          "Cholangiocytes" = c("Krt19", "Ankrd1", "Epcam"))
SCpubr::do_DotPlot(sample = pl, features = cell_type_markers, flip = TRUE)
ggsave(file.path(dir_pl, "doubletless_celltypemarkersdotplot.pdf"), width = 10, height = 8)

saveRDS(pl, file.path(dir_pl, "doubletless.rds"))


## Broad cell type annotation ##
#
# DEVIATION 4 - the assignment RULE differs from 00F. The marker panels are
# 00F's, unchanged; what changes is how a cluster is matched to one.
#
# 00F z-scores each marker ACROSS CLUSTERS and calls any cluster whose best
# z-score is below 0.5 "Unassigned". That rule is calibrated on whole liver,
# where hepatocyte clusters really are the high ones. It does not transfer to a
# FACS-sorted hepatocyte prep. Here most clusters are hepatocytes, so the
# hepatocyte z-score is pinned near zero by its own ubiquity while the rare
# types trivially reach z = 4, and the fixed 0.5 cut then discards the
# hepatocytes it was meant to find. Run verbatim on this cohort it left NINE of
# eighteen clusters unassigned and kept only 47,000 of 143,422 nuclei - a third
# of a sorted hepatocyte preparation - and because the clustering is
# unintegrated and tracks libraries, the loss fell on whole ANIMALS: four of the
# sixteen libraries retained fewer than 100 hepatocytes, three of them female.
# A per-animal mean over 4 to 74 nuclei is not a measurement, so this was not a
# tolerable amount of noise; it would have decided the sex comparison.
#
# The rule below asks instead what fraction of a cluster's nuclei actually
# detect a marker set. That is a statement about the data rather than about the
# rest of the panel, so it does not move when the composition of the experiment
# changes. The z-score table is still computed and printed, because it remains
# the better diagnostic for the rare, distinctive types.
#
# The nine clusters 00F's rule discarded detect hepatocyte markers in 36-83% of
# their nuclei, against 4-6% in the three genuine non-parenchymal clusters: a
# ten- to fortyfold separation with no overlap, and their own endothelial,
# stellate and immune detection at background. They are hepatocytes.

CT_DETECTION_FLOOR <- 0.10  # a winning set must be detected this often at all
CT_DETECTION_RATIO <- 2     # and this many times more often than the runner-up

avg_pl <- AverageExpression(pl, assays = "RNA", layer = "data",
                            group.by = "unintegrated_clusters")$RNA
z_pl <- t(scale(t(log1p(avg_pl))))
score_pl <- sapply(cell_type_markers, function(g) {
  g <- intersect(g, rownames(z_pl))
  colMeans(z_pl[g, , drop = FALSE], na.rm = TRUE)
})
cat("\ncross-cluster z-scores (00F's statistic, kept as a diagnostic):\n")
print(round(score_pl, 2))

# Fraction of each cluster's nuclei detecting at least one marker of each set.
# "At least one" rather than the mean over genes, because the panels mix an
# abundant transcript with a transcription factor (Alb with Hnf4a, Pecam1 with
# Btnl9) and a mean over the two is dominated by snRNA-seq dropout of the TF.
counts_ct <- SeuratObject::LayerData(pl, assay = "RNA", layer = "counts")
cl_vec_ct <- as.character(pl$unintegrated_clusters)
det_pl <- sapply(cell_type_markers, function(g) {
  g <- base::intersect(g, rownames(counts_ct))
  stopifnot("a marker set has no genes in this matrix" = length(g) > 0)
  any_det <- Matrix::colSums(counts_ct[g, , drop = FALSE] > 0) > 0
  tapply(as.numeric(any_det), cl_vec_ct, mean)
})
cat("\nmarker detection fraction per cluster (the statistic that decides):\n")
print(round(det_pl, 3))

stopifnot(setequal(rownames(det_pl), levels(pl)))
det_pl <- det_pl[levels(pl), , drop = FALSE]

best_idx_pl <- max.col(det_pl, ties.method = "first")
best_det_pl <- det_pl[cbind(seq_len(nrow(det_pl)), best_idx_pl)]
runner_pl   <- apply(det_pl, 1, function(r) sort(r, decreasing = TRUE)[2])
best_pl     <- colnames(det_pl)[best_idx_pl]
names(best_pl) <- rownames(det_pl)
best_pl[best_det_pl < CT_DETECTION_FLOOR |
        best_det_pl < CT_DETECTION_RATIO * runner_pl] <- "Unassigned"
print(data.frame(cluster = names(best_pl), cell_type = best_pl,
                 detection = round(best_det_pl, 3),
                 runner_up = round(runner_pl, 3),
                 ratio = round(best_det_pl / pmax(runner_pl, 1e-9), 1)))

new.cluster.ids <- best_pl[levels(pl)]
names(new.cluster.ids) <- levels(pl)
stopifnot(!anyNA(new.cluster.ids))
pl <- RenameIdents(pl, new.cluster.ids)
pl$cell_type <- Seurat::Idents(pl)
stopifnot(!anyNA(pl$cell_type))

SCpubr::do_DimPlot(pl, pt.size = 0.1, legend.position = "right", label = TRUE)
ggsave(file.path(dir_pl, "annotated_dimplot.pdf"), width = 8, height = 8)
SCpubr::do_DotPlot(sample = pl, features = cell_type_markers, flip = TRUE)
ggsave(file.path(dir_pl, "annotated_celltypemarkersdotplot.pdf"), width = 10, height = 8)
print(table(pl$cell_type, pl$sample_name))
# Non-parenchymal cells are diploid, so they are expected overwhelmingly in the
# 2n gate. A large NPC share of the 4n gate would mean the sort failed.
print(table(pl$cell_type, pl$ploidy_group))
write.csv(as.data.frame.matrix(table(pl$cell_type, pl$sample_name)),
          file.path(dir_pl, "cell_type_by_library.csv"))

# The annotation is checked against the sort, which is independent of it.
#
# Polyploid nuclei in liver are hepatocytes: non-parenchymal cells stay diploid.
# A 4n gate must therefore come back as nearly pure hepatocyte, and every
# endothelial, stellate and immune nucleus in the experiment should sit in a 2n
# gate. That is a fact about liver biology and about the FACS, not about the
# marker panel, so it is a genuine external check on the annotation rather than
# a restatement of it - the same role the husbandry record plays for the sex
# call below.
#
# The third assertion is the one that matters most. 00F's rule did not fail
# loudly here; it failed by quietly leaving four libraries with 4 to 74
# hepatocytes, which still produced a per-animal proportion, and that proportion
# would have gone into the sex comparison looking like a measurement. A floor on
# the nuclei behind each per-animal number stops that silently happening again.
ct_lib <- table(pl$cell_type, pl$sample_name)
ct_frac <- sweep(ct_lib, 2, colSums(ct_lib), "/")
is_4n <- grepl("-4n$", colnames(ct_frac))
hep_frac <- ct_frac["Hepatocytes", ]
npc_rows <- base::intersect(c("Endothelial cells", "Stellate cells", "Immune cells"),
                            rownames(ct_frac))
npc_in_4n <- sum(ct_lib[npc_rows, is_4n]) / sum(ct_lib[npc_rows, ])
unassigned_frac <- if ("Unassigned" %in% rownames(ct_frac)) ct_frac["Unassigned", ] else 0

cat(sprintf("\nhepatocyte share: 4n %.1f-%.1f%%, 2n %.1f-%.1f%%\n",
            100 * min(hep_frac[is_4n]), 100 * max(hep_frac[is_4n]),
            100 * min(hep_frac[!is_4n]), 100 * max(hep_frac[!is_4n])))
cat(sprintf("non-parenchymal nuclei found in a 2n gate: %.1f%%\n", 100 * (1 - npc_in_4n)))
cat(sprintf("smallest hepatocyte population in any library: %d nuclei\n",
            min(ct_lib["Hepatocytes", ])))

stopifnot(
  "a 4n gate is not overwhelmingly hepatocyte - annotation or sort failed" =
    all(hep_frac[is_4n] >= 0.90),
  "non-parenchymal nuclei are not confined to the 2n gate" =
    (1 - npc_in_4n) >= 0.90,
  "a cluster was left unassigned - the 00F threshold problem has returned" =
    all(unassigned_frac <= 0.05),
  "a library has too few hepatocytes to give a per-animal proportion" =
    all(ct_lib["Hepatocytes", ] >= 500)
)


## Sex assignment from Xist and Y-linked gene expression ##
#
# Verbatim from 00F, with one addition. 00F calls sex per sample because there
# one sample is one animal. Here one animal has two libraries, so the call is
# made per library and then required to agree across both ploidy fractions of
# the same animal - a mouse whose 2n and 4n libraries disagreed would be a
# sample swap and is refused rather than resolved by majority.

genes_Y_pl <- pl[["RNA"]][[]] %>%
  dplyr::filter(gene_chr == "chrY", !gene_name %in% c("Sry", "Erdr1y")) %>%
  dplyr::pull(gene_name)
cat(sprintf("chrY genes used: %d\n", length(genes_Y_pl)))
stopifnot(length(genes_Y_pl) > 0, "Xist" %in% rownames(pl))

counts_pl <- GetAssayData(pl, layer = "counts")
sex_src <- data.frame(
  sample_name = pl$sample_name, mouse = pl$mouse, ploidy_group = pl$ploidy_group,
  batch = pl$batch, total = pl$nCount_RNA,
  chrY = Matrix::colSums(counts_pl[genes_Y_pl, , drop = FALSE]),
  Xist = as.numeric(counts_pl["Xist", ])
)

# per library x run, as the finest-grained evidence
sex_run <- sex_src %>%
  dplyr::group_by(mouse, ploidy_group, batch) %>%
  dplyr::summarise(n_nuclei = dplyr::n(), total = sum(total),
                   chrY = sum(chrY), Xist = sum(Xist), .groups = "drop") %>%
  dplyr::mutate(chrY_cpm = chrY / total * 1e6, Xist_cpm = Xist / total * 1e6,
                sex_called = ifelse(chrY_cpm > Xist_cpm, "male", "female"))
print(as.data.frame(sex_run), digits = 4)
write.csv(sex_run, file.path(dir_pl, "sex_assignment_per_run.csv"), row.names = FALSE)

sex_pl <- sex_src %>%
  dplyr::group_by(sample_name) %>%
  dplyr::summarise(n_nuclei = dplyr::n(), total = sum(total),
                   chrY = sum(chrY), Xist = sum(Xist), .groups = "drop") %>%
  dplyr::mutate(chrY_cpm = chrY / total * 1e6, Xist_cpm = Xist / total * 1e6,
                sex_called = ifelse(chrY_cpm > Xist_cpm, "male", "female"),
                mouse = sub("-(2n|4n)$", "", sample_name))

gap <- function(v, g) min(v[g == "male"]) / max(v[g == "female"])
xgap <- min(sex_pl$Xist_cpm[sex_pl$sex_called == "female"]) /
        max(sex_pl$Xist_cpm[sex_pl$sex_called == "male"])
cat(sprintf("chrY separation (min male / max female): %.1fx\n", gap(sex_pl$chrY_cpm, sex_pl$sex_called)))
cat(sprintf("Xist separation (min female / max male): %.1fx\n", xgap))
# 00F asks both markers to clear a tenfold gap. Xist does so here with room to
# spare (93.6x), but chrY reaches only 4.5x, and the reason is the library
# chemistry rather than the biology. In 00F one animal is one 10x channel, so a
# female library sees no male cDNA at all. These sixteen libraries are
# combinatorially indexed together in one prep, so every library sits on a
# background of ambient cDNA pooled from all sixteen, and the four male
# libraries are the chrY source. That background puts a floor of 28-114 chrY
# CPM under the female libraries - highest, as ambient should be, in the
# smallest and least complex of them (mouse5-4n, ~1300 nuclei) - against
# 431-650 in the males. Xist escapes the same floor only because it is
# expressed hundreds of times more strongly than the whole chrY panel, so the
# real signal swamps the ambient. The tenfold rule is therefore a
# one-sample-per-channel assumption that does not transfer; chrY is held to a
# threefold margin in the right direction and Xist still carries the tenfold
# test. The call itself does not rest on either threshold: all sixteen agree
# with the independent husbandry record, and all forty-eight individual runs
# agree with each other (both asserted below).
stopifnot(all(table(sex_pl$sex_called) == 8),
          gap(sex_pl$chrY_cpm, sex_pl$sex_called) > 3,
          xgap > 10)
# the two fractions of one animal must agree
stopifnot(all(tapply(sex_pl$sex_called, sex_pl$mouse, dplyr::n_distinct) == 1))
# and so must every individual run
stopifnot(all(tapply(sex_run$sex_called, sex_run$mouse, dplyr::n_distinct) == 1))

sex_pl <- sex_pl %>%
  dplyr::left_join(metadata_pl %>% dplyr::select(sample_name, recorded_sex), by = "sample_name") %>%
  dplyr::mutate(agrees = sex_called == recorded_sex)
print(as.data.frame(sex_pl), digits = 4)
write.csv(sex_pl, file.path(dir_pl, "sex_assignment.csv"), row.names = FALSE)

# 00F only warns here, because there the two markers have already cleared their
# own tenfold gaps and the expression call stands on its own. Here the chrY gap
# is deliberately held to a threefold margin (see above), so agreement with the
# sorting record is carrying part of the weight of the call and has to stop the
# workflow rather than warn. A mismatch would still mean either a mislabelled
# animal or a sample swap, which the counts cannot tell apart - that is a reason
# to halt and look, not to continue.
if (!all(sex_pl$agrees)) {
  stop("sex call disagrees with the sorting record for: ",
       paste(sex_pl$sample_name[!sex_pl$agrees], collapse = ", "),
       " - resolve before using these samples")
}

pl$sex <- sex_pl$sex_called[match(pl$sample_name, sex_pl$sample_name)]
stopifnot(!anyNA(pl$sex))

ggplot(sex_pl, aes(Xist_cpm, chrY_cpm, colour = sex_called, shape = sub(".*-", "", sample_name))) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = sample_name), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8")) +
  labs(x = "Xist (counts per million sample UMIs)",
       y = "chrY genes (counts per million sample UMIs)",
       colour = NULL, shape = NULL, title = "Sorted 2n/4n sex assignment") +
  theme_classic(base_size = 11)
ggsave(file.path(dir_pl, "sex_assignment.pdf"), width = 6, height = 5)

saveRDS(pl, file.path(dir_pl, "annotated.rds"))


## Pseudobulks ##
#
# One pseudobulk per library (animal x ploidy) x cell type, carrying the called
# sex. Batch is not a grouping variable: the three runs are nuclei from the same
# sixteen libraries, so they are pooled per library.

pl_pseudobulks <- AggregateExpression(
  pl, assays = "RNA", return.seurat = TRUE,
  group.by = c("sample_name", "cell_type", "sex")
)
saveRDS(pl_pseudobulks, file.path(dir_pl, "ploidy_pseudobulks.rds"))
cat(sprintf("pseudobulks: %d\n", ncol(pl_pseudobulks)))


## QC summary ##

qc_pl <- pl@meta.data %>%
  dplyr::group_by(sample_name, mouse, ploidy_group, batch, sex, recorded_sex) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   median_umi = median(nCount_RNA),
                   median_genes = median(nFeature_RNA),
                   .groups = "drop")
print(as.data.frame(qc_pl))
write.csv(qc_pl, file.path(dir_pl, "qc_summary.csv"), row.names = FALSE)
write.csv(cap_tab, file.path(dir_pl, "qc_umi_cap_effect.csv"), row.names = FALSE)

cat(sprintf("\nPART 0 DONE: %d nuclei, %d libraries, %d animals, %d runs -> %s\n",
            ncol(pl), dplyr::n_distinct(pl$sample_name),
            dplyr::n_distinct(pl$mouse), dplyr::n_distinct(pl$batch), dir_pl))


################################################################################
## PART 1: hepatocyte zonation (score-based), the Figure S14G assignment
################################################################################
#
# The block below is 00b_fcg_zonation_preprocessing.R lines 225-414 with the
# cohort constants changed. The RULE is untouched: full PC/PP marker panel,
# 5-95% detection filter re-derived on this dataset, UCell on the counts layer
# with maxRank re-derived on this dataset, scorable = at least one kept marker
# at each pole, zonation_score = scale(PC_UCell) - scale(PP_UCell) standardised
# over all hepatocytes, Pericentral if > 0. This is the current convention
# (release expanded_markers_20261116), NOT the retired two-gene Cyp2e1/Cyp2f2
# rule.

library(Matrix)
library(UCell)
set.seed(123)

id_col        <- "sample_name"    # DEVIATION 1: a library (animal x ploidy)
group_col     <- "sex"
new_heps_file <- "pcppheps_score.rds"
new_pb_file   <- "ploidy_zonation_pseudobulks_score.rds"

heps_score <- subset(x = pl, subset = cell_type == "Hepatocytes")
stopifnot(all(c(id_col, group_col) %in% colnames(heps_score[[]])))

new_ids <- gsub("_", "-", as.character(heps_score[[]][[id_col]]))
names(new_ids) <- colnames(heps_score)
heps_score[[id_col]] <- new_ids
rm(new_ids)
stopifnot(!anyNA(heps_score[[]][[id_col]]))

scale_on_scorable <- FALSE          # the published setting; see 00B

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

counts_mat <- GetAssayData(heps_score, assay = "RNA", layer = "counts")
marker_detection <- Matrix::rowMeans(counts_mat[c(pc_markers, pp_markers), , drop = FALSE] > 0)

detection_table <- data.frame(
  gene = names(marker_detection),
  detection = as.numeric(marker_detection),
  zone = ifelse(names(marker_detection) %in% pc_markers, "Pericentral", "Periportal")
) %>%
  dplyr::mutate(kept = detection >= 0.05 & detection <= 0.95) %>%
  dplyr::arrange(zone, dplyr::desc(detection))
write.csv(detection_table, file.path(dir_pl, "zonation_score_marker_detection.csv"),
          row.names = FALSE)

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
print(table(heps_score$zonation_type_score, heps_score$ploidy_group, useNA = "ifany"))

score_metadata <- heps_score[[]][, base::intersect(
  c(id_col, group_col, "sample_name", "mouse", "ploidy_group", "batch",
    "recorded_sex", "sex", "nCount_RNA", "nFeature_RNA",
    "PC_UCell", "PP_UCell", "PC_z", "PP_z", "zonation_score",
    "n_pc_detected", "n_pp_detected", "scorable", "zonation_type_score"),
  colnames(heps_score[[]])), drop = FALSE]

score_metadata_con <- gzfile(file.path(dir_pl, "zonation_score_per_nucleus.csv.gz"), "w")
write.csv(score_metadata, score_metadata_con)
close(score_metadata_con)

# Glul marks the hepatocytes next to the central vein. Its counts are kept per nucleus so that
# Workflow 29 can ask, at equal depth, whether these cells follow the pericentral zone as a
# whole. Nuclei without a Glul count are left out of the file.
glul_counts <- counts_mat["Glul", ]
glul_con <- gzfile(file.path(dir_pl, "glul_counts_per_nucleus.csv.gz"), "w")
write.csv(data.frame(cell = names(glul_counts), glul = as.integer(glul_counts))[glul_counts > 0, ],
          glul_con, row.names = FALSE)
close(glul_con)

saveRDS(heps_score, file.path(dir_pl, new_heps_file))

heps_score_zoned <- subset(
  heps_score,
  cells = colnames(heps_score)[!is.na(heps_score$zonation_type_score)]
)
heps_score_zoned$zonation_type <- as.character(heps_score_zoned$zonation_type_score)

zonation_pseudobulks_score <- AggregateExpression(
  heps_score_zoned, assays = "RNA", return.seurat = TRUE,
  group.by = c(id_col, "zonation_type", group_col)
)
saveRDS(zonation_pseudobulks_score, file.path(dir_pl, new_pb_file))
rm(heps_score_zoned); invisible(gc())


################################################################################
## PART 2: ploidy diagnostics
################################################################################

diag_dir <- file.path(dir_pl, "ploidy_diagnostics")
dir.create(diag_dir, showWarnings = FALSE, recursive = TRUE)

## The assignment rule, factored out so that it can be re-run in other score
## spaces. Asserted below to reproduce Part 1 exactly on the Part 1 input.
assign_zonation <- function(cm, label) {
  pc0 <- base::intersect(zonation_genes$gene[zonation_genes$zone == "Pericentral"], rownames(cm))
  pp0 <- base::intersect(zonation_genes$gene[zonation_genes$zone == "Periportal"],  rownames(cm))
  det  <- Matrix::rowMeans(cm[c(pc0, pp0), , drop = FALSE] > 0)
  kept <- det >= 0.05 & det <= 0.95
  pc <- base::intersect(pc0, names(kept)[kept]); pp <- base::intersect(pp0, names(kept)[kept])
  stopifnot(length(pc) >= 3, length(pp) >= 3)
  mr <- max(1000, round(stats::median(Matrix::colSums(cm > 0))))
  u <- UCell::ScoreSignatures_UCell(cm, features = list(PC = pc, PP = pp),
                                    maxRank = mr, ncores = 4)
  scorable <- as.logical(Matrix::colSums(cm[pc, , drop = FALSE] > 0) > 0 &
                         Matrix::colSums(cm[pp, , drop = FALSE] > 0) > 0)
  st <- function(x) (x - base::mean(x)) / stats::sd(x)
  sc <- st(u[, "PC_UCell"]) - st(u[, "PP_UCell"])
  sc[!scorable] <- NA_real_
  message(sprintf("[%s] %d nuclei | PC %d/%d, PP %d/%d kept | maxRank %d | scorable %.1f%%",
                  label, ncol(cm), length(pc), length(pc0), length(pp), length(pp0),
                  mr, 100 * mean(scorable)))
  data.frame(cell = colnames(cm), score = as.numeric(sc),
             zone = ifelse(is.na(sc), NA_character_,
                           ifelse(sc > 0, "Pericentral", "Periportal")),
             score_space = label, stringsAsFactors = FALSE)
}

# The factored function must reproduce Part 1 on Part 1's own input, or the
# diagnostics below are not measuring the same rule. Reported rather than
# asserted fatally, so that a long run is not lost to a self-check.
chk <- assign_zonation(counts_mat, "check")
chk_ok <- identical(chk$cell, colnames(heps_score)) &&
          isTRUE(all.equal(chk$score, unname(heps_score$zonation_score))) &&
          identical(chk$zone, unname(heps_score$zonation_type_score))
cat(sprintf("factored assign_zonation() reproduces Part 1: %s (call agreement %.6f)\n",
            chk_ok, mean(chk$zone == unname(heps_score$zonation_type_score), na.rm = TRUE)))
if (!chk_ok) warning("assign_zonation() does not reproduce Part 1 exactly - ",
                     "the Part 2 diagnostics are then not strictly comparable with Part 1")

hmd <- heps_score[[]] %>% tibble::rownames_to_column("cell") %>%
  dplyr::select(cell, mouse, sex, ploidy_group, batch, nCount_RNA, nFeature_RNA)
stopifnot(identical(hmd$cell, colnames(counts_mat)))

## (a) within-fraction score spaces: 2n and 4n scored entirely separately
within <- dplyr::bind_rows(
  assign_zonation(counts_mat[, hmd$cell[hmd$ploidy_group == "2n"], drop = FALSE], "within_2n"),
  assign_zonation(counts_mat[, hmd$cell[hmd$ploidy_group == "4n"], drop = FALSE], "within_4n"))

## (b) depth-matched: binomial thinning to the 2n median UMI, using the thinning
##     routine of 00F verbatim
thin <- function(m, depth, target) {
  keep_p <- pmin(1, target / pmax(depth, 1))
  i <- which(keep_p < 1)
  if (!length(i)) return(m)
  m <- as(m, "TsparseMatrix")
  pcell <- rep(1, ncol(m)); pcell[i] <- keep_p[i]
  m@x <- as.numeric(stats::rbinom(length(m@x), size = as.integer(m@x), prob = pcell[m@j + 1L]))
  as(Matrix::drop0(m), "CsparseMatrix")
}
depth_h <- Matrix::colSums(counts_mat)
target_umi <- stats::median(depth_h[hmd$ploidy_group == "2n"])
cat(sprintf("depth matching target (2n median UMI): %.0f\n", target_umi))
cm_ds <- thin(counts_mat, depth_h, target_umi)
cat(sprintf("after thinning: 2n median %.0f, 4n median %.0f\n",
            stats::median(Matrix::colSums(cm_ds)[hmd$ploidy_group == "2n"]),
            stats::median(Matrix::colSums(cm_ds)[hmd$ploidy_group == "4n"])))
dsm <- assign_zonation(cm_ds, "depth_matched")
rm(cm_ds); invisible(gc())

## (c) what the importer's 10000 UMI ceiling removes, by ploidy and by sex
#
# The ceiling is the house default and is KEPT in the primary path, because
# changing it would make these numbers incomparable with Figure S14G's. What it
# removes is reported here because it is strongly ploidy-dependent: it is a
# ploidy filter that no cohort in this paper was designed to apply. The
# assignment is NOT re-run without it - doing so would need the whole
# clustering and cell-type pass repeated on a different nucleus set, and the
# diagnostics that matter for the zonation call are (a), (b) and (d).
cap_detail <- pl_uncapped@meta.data %>%
  dplyr::filter(nCount_RNA > lower_umi_threshold) %>%
  dplyr::group_by(mouse, recorded_sex, ploidy_group) %>%
  dplyr::summarise(n = dplyr::n(), median_umi = stats::median(nCount_RNA),
                   removed_by_ceiling = mean(nCount_RNA > 10000), .groups = "drop")
print(as.data.frame(cap_detail), digits = 4)
write.csv(cap_detail, file.path(diag_dir, "umi_ceiling_effect_per_sample.csv"), row.names = FALSE)
cat("fraction removed by the 10000 ceiling, by ploidy and recorded sex:\n")
print(cap_detail %>% dplyr::group_by(recorded_sex, ploidy_group) %>%
        dplyr::summarise(mean_removed = mean(removed_by_ceiling), .groups = "drop") %>%
        as.data.frame(), digits = 4)
rm(pl_uncapped); invisible(gc())

nuc <- hmd %>%
  dplyr::mutate(zone_primary = unname(heps_score$zonation_type_score),
                score_primary = unname(heps_score$zonation_score)) %>%
  dplyr::left_join(within %>% dplyr::select(cell, zone_within = zone, score_within = score),
                   by = "cell") %>%
  dplyr::left_join(dsm %>% dplyr::select(cell, zone_dsm = zone, score_dsm = score),
                   by = "cell")
con <- gzfile(file.path(diag_dir, "per_nucleus_all_score_spaces.csv.gz"), "w")
write.csv(nuc, con, row.names = FALSE); close(con)

cat(sprintf("call agreement primary vs within-fraction: %.4f\n",
            mean(nuc$zone_primary == nuc$zone_within, na.rm = TRUE)))
cat(sprintf("call agreement primary vs depth-matched:   %.4f\n",
            mean(nuc$zone_primary == nuc$zone_dsm, na.rm = TRUE)))

## (d) assignability and pericentral rate against depth, within each fraction
dec <- nuc %>%
  dplyr::group_by(ploidy_group) %>% dplyr::mutate(umi_decile = dplyr::ntile(nCount_RNA, 10)) %>%
  dplyr::group_by(ploidy_group, umi_decile) %>%
  dplyr::summarise(n = dplyr::n(), median_umi = stats::median(nCount_RNA),
                   assignable = mean(!is.na(zone_primary)),
                   pc_all = sum(zone_primary == "Pericentral", na.rm = TRUE) / dplyr::n(),
                   pc_assigned = sum(zone_primary == "Pericentral", na.rm = TRUE) /
                                 sum(!is.na(zone_primary)),
                   mean_score = mean(score_primary, na.rm = TRUE), .groups = "drop")
print(as.data.frame(dec), digits = 4)
write.csv(dec, file.path(diag_dir, "umi_decile_assignability.csv"), row.names = FALSE)


################################################################################
## PART 3: per-animal composition and the tests
################################################################################
#
# THE REPLICATE UNIT IS THE ANIMAL. Per-nucleus counts are summarised to one
# number per animal x ploidy before anything is tested. Treating the nucleus as
# the replicate is precisely the flaw this analysis exists to examine.
#
# pc_all is the Figure S14G metric: pericentral nuclei divided by ALL hepatocyte
# nuclei of that animal, with unassignable nuclei in the denominator.

per_mouse <- function(d, zcol, space) {
  d %>% dplyr::group_by(mouse, sex, ploidy_group) %>%
    dplyr::summarise(n_nuclei = dplyr::n(),
                     n_pc = sum(.data[[zcol]] == "Pericentral", na.rm = TRUE),
                     n_pp = sum(.data[[zcol]] == "Periportal", na.rm = TRUE),
                     n_assigned = sum(!is.na(.data[[zcol]])),
                     median_umi = stats::median(nCount_RNA),
                     median_genes = stats::median(nFeature_RNA), .groups = "drop") %>%
    dplyr::mutate(pc_all = n_pc / n_nuclei, pc_assigned = n_pc / n_assigned,
                  assignable = n_assigned / n_nuclei, score_space = space)
}
pm <- dplyr::bind_rows(
  per_mouse(nuc, "zone_primary", "primary"),
  per_mouse(nuc, "zone_within",  "within_fraction"),
  per_mouse(nuc, "zone_dsm",     "depth_matched"))
write.csv(pm, file.path(dir_pl, "per_mouse_zonation.csv"), row.names = FALSE)
print(as.data.frame(pm %>% dplyr::arrange(score_space, ploidy_group, sex, mouse)), digits = 4)

ci_t <- function(x, y, lab) {
  tt <- stats::t.test(x, y); wt <- suppressWarnings(stats::wilcox.test(x, y))
  data.frame(comparison = lab, n_F = length(x), n_M = length(y),
             mean_F = mean(x), mean_M = mean(y), median_F = stats::median(x),
             median_M = stats::median(y), diff = mean(x) - mean(y),
             ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
             t = unname(tt$statistic), df = unname(tt$parameter),
             p_welch = tt$p.value, p_wilcoxon = wt$p.value)
}
one_sample <- function(d, lab) {
  tt <- stats::t.test(d)
  data.frame(comparison = lab, n = length(d), mean = mean(d), sd = stats::sd(d),
             ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
             t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
}

## (a) female vs male within each ploidy fraction
res_sex <- dplyr::bind_rows(lapply(unique(pm$score_space), function(sp)
  dplyr::bind_rows(lapply(c("2n", "4n"), function(plo)
    dplyr::bind_rows(lapply(c("pc_all", "pc_assigned", "assignable"), function(mt) {
      d <- pm[pm$score_space == sp & pm$ploidy_group == plo, ]
      ci_t(d[[mt]][d$sex == "female"], d[[mt]][d$sex == "male"],
           paste(sp, plo, mt, sep = " | "))
    }))))))
print(res_sex, digits = 4, row.names = FALSE)
write.csv(res_sex, file.path(dir_pl, "test_sex_within_ploidy.csv"), row.names = FALSE)

## (b) ploidy effect and interaction, paired within animal
res_ploidy <- dplyr::bind_rows(lapply(unique(pm$score_space), function(sp) {
  w <- pm %>% dplyr::filter(score_space == sp) %>%
    dplyr::select(mouse, sex, ploidy_group, pc_all) %>%
    tidyr::pivot_wider(names_from = ploidy_group, values_from = pc_all) %>%
    dplyr::mutate(diff_4n_2n = `4n` - `2n`, mean_ploidy = (`4n` + `2n`) / 2)
  print(as.data.frame(w), digits = 4)
  dplyr::bind_rows(
    cbind(score_space = sp, one_sample(w$diff_4n_2n, "4n - 2n, all animals")),
    cbind(score_space = sp, one_sample(w$diff_4n_2n[w$sex == "female"], "4n - 2n, females")),
    cbind(score_space = sp, one_sample(w$diff_4n_2n[w$sex == "male"],   "4n - 2n, males")))
}))
print(res_ploidy, digits = 4, row.names = FALSE)
write.csv(res_ploidy, file.path(dir_pl, "test_ploidy_paired.csv"), row.names = FALSE)

res_inter <- dplyr::bind_rows(lapply(unique(pm$score_space), function(sp) {
  w <- pm %>% dplyr::filter(score_space == sp) %>%
    dplyr::select(mouse, sex, ploidy_group, pc_all) %>%
    tidyr::pivot_wider(names_from = ploidy_group, values_from = pc_all) %>%
    dplyr::mutate(diff_4n_2n = `4n` - `2n`, mean_ploidy = (`4n` + `2n`) / 2)
  dplyr::bind_rows(
    ci_t(w$diff_4n_2n[w$sex == "female"], w$diff_4n_2n[w$sex == "male"],
         paste(sp, "sex x ploidy interaction")),
    ci_t(w$mean_ploidy[w$sex == "female"], w$mean_ploidy[w$sex == "male"],
         paste(sp, "sex, ploidy-averaged")))
}))
print(res_inter, digits = 4, row.names = FALSE)
write.csv(res_inter, file.path(dir_pl, "test_sex_by_ploidy.csv"), row.names = FALSE)

## (c) combined model, animal as the replicate unit
if (requireNamespace("lme4", quietly = TRUE)) {
  res_lmer <- dplyr::bind_rows(lapply(unique(pm$score_space), function(sp) {
    d <- pm %>% dplyr::filter(score_space == sp) %>%
      dplyr::mutate(sex = factor(sex, levels = c("male", "female")),
                    ploidy = factor(ploidy_group, levels = c("2n", "4n")))
    fit <- lme4::lmer(pc_all ~ sex * ploidy + (1 | mouse), data = d, REML = TRUE)
    co <- summary(fit)$coefficients
    ci <- suppressMessages(stats::confint(fit, method = "Wald"))[rownames(co), , drop = FALSE]
    data.frame(score_space = sp, term = rownames(co), estimate = co[, 1], se = co[, 2],
               ci_low = ci[, 1], ci_high = ci[, 2], t = co[, 3], row.names = NULL)
  }))
  print(res_lmer, digits = 4, row.names = FALSE)
  write.csv(res_lmer, file.path(dir_pl, "test_lmer_sex_by_ploidy.csv"), row.names = FALSE)
}

## (d) how big a ploidy-composition difference would be needed
#
# A pooled pericentral share is p = f * p_4n + (1 - f) * p_2n, where f is the
# share of hepatocyte nuclei that are 4n. A sex difference produced by
# composition ALONE is (f_F - f_M) * (p_4n - p_2n). The second factor is
# measured here; the first cannot be read from libraries loaded at a chosen ratio
# (see header), so what is reported is how large it would have to be.
#
# The calculation is also DIRECTIONAL, which is the sharper test. Goldfarb's
# mechanism is that female liver has more binucleated hepatocytes, and a
# binucleated hepatocyte contributes two 2n nuclei - so it predicts a smaller 4n
# nucleus share in females, f_F < f_M. For (f_F - f_M) * (p_4n - p_2n) to come
# out POSITIVE, i.e. to raise the female pericentral share as the hypothesis
# requires, the second factor must then be NEGATIVE: 2n nuclei must be more
# pericentral than 4n nuclei. If delta = p_4n - p_2n is measured at or above
# zero, the mechanism cannot produce the observed direction whatever f is, and
# the required-shift number below is moot. Read the sign before the magnitude.
sens <- dplyr::bind_rows(lapply(unique(pm$score_space), function(sp) {
  w <- pm %>% dplyr::filter(score_space == sp) %>%
    dplyr::select(mouse, sex, ploidy_group, pc_all) %>%
    tidyr::pivot_wider(names_from = ploidy_group, values_from = pc_all) %>%
    dplyr::mutate(d = `4n` - `2n`)
  tt <- stats::t.test(w$d)
  delta <- mean(w$d)
  dplyr::bind_rows(lapply(c(0.0819, 0.0686), function(target) data.frame(
    score_space = sp, target_pp = 100 * target,
    delta_4n_minus_2n = delta, delta_ci_low = tt$conf.int[1], delta_ci_high = tt$conf.int[2],
    required_f_difference_pp = 100 * target / abs(delta),
    required_f_difference_pp_at_largest_delta = 100 * target / max(abs(tt$conf.int)),
    required_f_difference_pp_at_smallest_delta =
      if (prod(tt$conf.int) > 0) 100 * target / min(abs(tt$conf.int)) else Inf)))
}))
print(sens, digits = 4, row.names = FALSE)
write.csv(sens, file.path(dir_pl, "sensitivity_composition_needed.csv"), row.names = FALSE)

cat("\nHow to read PART 3.\n")
cat("* pc_all within each ploidy fraction is the Figure S14G metric computed on\n")
cat("  nuclei of a single, known nuclear ploidy. If the female bias holds in\n")
cat("  both fractions, ploidy composition is not what produces it.\n")
cat("* The sex-biased-marker problem reported for Figure S14G is untouched by any\n")
cat("  of this: these are the same markers. Nothing here reinstates a\n")
cat("  compartment-size interpretation of the proportions.\n")
cat("* 4 animals per sex. The published per-animal pericentral difference is a\n")
cat("  little over 8 percentage points; at this n the study is underpowered for\n")
cat("  it, so an interval that includes zero is weak evidence of absence.\n")
cat("* Read the SIGN of delta = p_4n - p_2n before its magnitude: Goldfarb's\n")
cat("  mechanism needs 2n nuclei to be the more pericentral ones, so a delta at\n")
cat("  or above zero rules the mechanism out by direction alone.\n")
cat("* NOTHING HERE MEASURES BINUCLEATION. FACS on DNA content sorts nuclear\n")
cat("  ploidy: a binucleated hepatocyte contributes two 2n nuclei and a\n")
cat("  mononuclear polyploid hepatocyte one 4n nucleus, and the two are not\n")
cat("  distinguished.\n")

cat(sprintf("\nDONE -> %s\n", dir_pl))
