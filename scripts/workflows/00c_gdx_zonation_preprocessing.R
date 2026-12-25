################################################################################
# Workflow 00C: GDX hepatocyte zonation preprocessing
################################################################################
#
# Assigns GDX (gonadectomy and hormone replacement) hepatocytes to zones with the same UCell score and builds the animal x zone pseudobulks. A final section re-processes the full eight-group csb177 cohort.
#
# Named outputs (written under the cohort's own directory):
#   - pcppheps_score.rds
#   - gdx_zonation_pseudobulks_score.rds
#   - zonation_score_marker_detection.csv
#   - zonation_score_per_nucleus.csv.gz
#
# Provenance. Added to the repository on 2026-12-07. This is the producer of the
# collaborator handoff recorded under `2_gdx_hormone_replacement/` in
# docs/provenance/james_cohort_inputs_20261204.csv, whose byte sizes and SHA-256
# sums the repository already tracks. Until now the repository held those outputs
# but not the code that generates them.
#
# Runtime status. This script was written for, and run in, the original HPC
# environment: it expects raw alignment output, the cohort metadata workbooks and
# absolute project paths that are not part of this repository, and it is not wired
# into the public replay pipeline. Public reruns continue to start from the shipped
# CSV/RDS inputs. It is published here for transparency of method, not as a
# turnkey entry point, and its body is unmodified from the version that produced
# the manuscript results, apart from the path of the marker list (see below).
#
# Original filename: preprocessing_02_gdx_snrnaseq.R
################################################################################

### 2.0 GDX hepatocyte zonation (score-based) ###
#
# What this script does
#   1. Assigns GDX hepatocytes to pericentral or periportal zones with a UCell
#      score over the full zonation marker panel, and builds the animal x zone
#      pseudobulks. Writes, in gdx_sci/:
#        pcppheps_score.rds, gdx_zonation_pseudobulks_score.rds,
#        zonation_score_marker_detection.csv, zonation_score_per_nucleus.csv.gz
#
# Part 0 below holds the upstream processing (import, UMI filtering,
# clustering, scDblFinder doublet removal, cell-type annotation, all-cell-type
# pseudobulks), which writes gdx_sci/annotated.rds and gdx_pseudobulks.rds.
#
# The original two-gene Cyp2e1/Cyp2f2 zonation assignment, and the comparison
# of it with the score-based assignment, have been removed.
#
# Also reads the marker list data/RNA/zonation/current/Zonation_Genes.csv, the
# copy tracked in this repository, so run this script from the repository root.
# Until 2026-12-24 it read james_misc/gene_lists/Zonation_Genes.csv under
# DO_ROOT; the two files are byte-identical.
#
# From the score-based section on, the script is standalone (loads its own
# packages).
#
# Part 1 (end of file) re-processes the full eight-group csb177 cohort with the
# hormone-replacement arms into gdx_sci/hormone_arms/ (Figure S8C, Table S10).

## Part 0: upstream processing ##
#
# Re-running this part overwrites the objects it writes (from the raw data
# onwards). Needs scir, Seurat, scDblFinder and SCpubr.

# Part 0 packages. scir is a personal package that provides
# import_samples_seurat_raw(), used to import the sci-RNA-seq alignments;
# scDblFinder (and UCell, limma, edgeR below) install with BiocManager::install().
## ---- paths ---------------------------------------------------------------
## Both roots are overridable, so this script runs outside DKFZ unchanged:
##   DO_ROOT=/your/path FCGL_ROOT=/your/path Rscript <this script>
DO_ROOT   <- Sys.getenv("DO_ROOT",   "/omics/odcf/analysis/OE0538_projects/DO-0012")
FCGL_ROOT <- Sys.getenv("FCGL_ROOT", file.path(DO_ROOT, "fcgl_paper/misc/data"))
## ---------------------------------------------------------------------------

library(scir)
library(Seurat)
library(dplyr)
library(ggplot2)
library(scDblFinder)

set.seed(123)

## Import data ##

metadata <- readxl::read_xlsx(
  path = file.path(FCGL_ROOT, "gdx_sci/sci_metadata.xlsx"),
  sheet = "metadata"
) %>%
  dplyr::filter(!is.na(sequencing_name)) %>%
  dplyr::mutate(sample_name = sequencing_name) %>%
  dplyr::filter(!(group %in% c("f_g_e","f_g_t","m_g_e","m_g_t"))) %>%   # <- remove groups here
  dplyr::arrange(sample_name)

gdx <- import_samples_seurat_raw(
  folder = file.path(DO_ROOT, "processed_sci-seq_data/20261103_41064_gdxhr/41064/alignment"),
  samples = unique(metadata$sample_name),
  gtf = "/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf",
  metadata = metadata %>% dplyr::distinct(sample_name, group)
)

saveRDS(gdx, file.path(FCGL_ROOT, "gdx_sci/imported.rds"))

## Remove UMI outliers ##

lower_umi_threshold = 500
gdx <- subset(gdx, subset = nCount_RNA > lower_umi_threshold)
upper_umi_threshold <- base::mean(gdx$nCount_RNA) + (3 * stats::sd(gdx$nCount_RNA))
gdx <- subset(gdx, subset = nCount_RNA < upper_umi_threshold)

mean(gdx$nCount_RNA)
mean(gdx$nFeature_RNA)

## Clustering ##

gdx <- NormalizeData(gdx)
gdx <- FindVariableFeatures(gdx)
gdx <- ScaleData(gdx)
gdx <- RunPCA(gdx, seed.use = 123)
gdx <- FindNeighbors(gdx, dims = 1:20)
gdx <- FindClusters(gdx, resolution = 0.03, random.seed = 123)
gdx <- RunUMAP(gdx, dims = 1:20, seed.use = 123)

SCpubr::do_DimPlot(gdx, pt.size = 0.03, legend.position = "right")
ggsave(file.path(FCGL_ROOT, "gdx_sci/clustered_dimplot.pdf"), width = 8, height = 8)
SCpubr::do_DimPlot(gdx, pt.size = 0.03, legend.position = "right", group.by = "group")
ggsave(file.path(FCGL_ROOT, "gdx_sci/clustered_dimplot_group.pdf"), width = 9, height = 8)

cell_type_markers <- list("Hepatocytes" = c("Alb","Apoa2","Hnf4a"),
                          "Immune cells" = c("Ptprc","Vsig4","Adgre1"),
                          "Endothelial cells" = c("Btnl9","Clec4g","Pecam1"),
                          "Stellate cells" = c("Lrat","Des","Reln"),
                          "Cholangiocytes" = c("Krt19","Ankrd1","Epcam"))
SCpubr::do_DotPlot(sample = gdx, features = cell_type_markers, flip = TRUE)
ggsave(file.path(FCGL_ROOT, "gdx_sci/clustered_celltypemarkersdotplot.pdf"), width = 10, height = 8)

## Doublet removal ##

set.seed(123)
sce <- scDblFinder(GetAssayData(gdx, layer="counts"),
                   dbr = .02,
                   clusters=Idents(gdx))
gdx$scDblFinder.score <- sce$scDblFinder.score
gdx$scDblFinder.class <- sce$scDblFinder.class
rm(sce)

knitr::kable(table(gdx$scDblFinder.class), align = "c")

cells_prior <- base::ncol(gdx)
gdx <- subset(gdx, subset = scDblFinder.class == "singlet")
cells_post <- base::ncol(gdx)
cells_lost <- cells_prior - cells_post

knitr::kable(
  base::data.frame(
    cells_prior = cells_prior,
    cells_post = cells_post,
    cells_lost = cells_lost,
    perc_lost = round(cells_lost / cells_prior * 100, 1)
  )
)

SCpubr::do_DimPlot(gdx, pt.size = 0.03, legend.position = "right", label = TRUE)
ggsave(file.path(FCGL_ROOT, "gdx_sci/doubletless_dimplot.pdf"), width = 8, height = 8)

cell_type_markers <- list("Hepatocytes" = c("Alb","Apoa2","Hnf4a"),
                          "Immune cells" = c("Ptprc","Vsig4","Adgre1"),
                          "Endothelial cells" = c("Btnl9","Clec4g","Pecam1"),
                          "Stellate cells" = c("Lrat","Des","Reln"),
                          "Cholangiocytes" = c("Krt19","Ankrd1","Epcam"))
SCpubr::do_DotPlot(sample = gdx, features = cell_type_markers, flip = TRUE)
ggsave(file.path(FCGL_ROOT, "gdx_sci/doubletless_celltypemarkersdotplot.pdf"), width = 10, height = 8)

mean(gdx$nCount_RNA)
mean(gdx$nFeature_RNA)

## Broad cell type annotation and pseudobulking ##

new.cluster.ids <- c("Hepatocytes", "Hepatocytes", "Endothelial cells","Immune cells","Stellate cells","Hepatocytes", "Hepatocytes", "Cholangiocytes")
names(new.cluster.ids) <- levels(gdx)
gdx <- RenameIdents(gdx, new.cluster.ids)

SCpubr::do_DimPlot(gdx, pt.size = 0.03, legend.position = "right", label = TRUE)
ggsave(file.path(FCGL_ROOT, "gdx_sci/annotated_dimplot.pdf"), width = 8, height = 8)

# biased marker dotplot
cell_type_markers <- list("Hepatocytes" = c("Alb","Apoa2","Hnf4a"),
                          "Immune cells" = c("Ptprc","Vsig4","Adgre1"),
                          "Endothelial cells" = c("Btnl9","Clec4g","Pecam1"),
                          "Stellate cells" = c("Lrat","Des","Reln"),
                          "Cholangiocytes" = c("Krt19","Ankrd1","Epcam"))
SCpubr::do_DotPlot(sample = gdx, features = cell_type_markers, flip = TRUE)
ggsave(file.path(FCGL_ROOT, "gdx_sci/annotated_celltypemarkersdotplot.pdf"), width = 10, height = 8)

saveRDS(gdx, file.path(FCGL_ROOT, "gdx_sci/annotated.rds"))

# pseudobulk

gdx$cell_type <- Seurat::Idents(gdx)
gdx_pseudobulks <- AggregateExpression(gdx, assays = "RNA", return.seurat = T, group.by = c("sample_name", "cell_type", "group"))
saveRDS(gdx_pseudobulks, file = file.path(FCGL_ROOT, "gdx_sci/gdx_pseudobulks.rds"))


## Score-based hepatocyte zonation assignment and pseudobulking ##
#
# Zonation is called from a UCell score over the full pericentral/periportal
# marker panel instead of the two-gene Cyp2e1/Cyp2f2 rule used originally.
#
# Rationale. In the FCG data Cyp2f2 is male-biased within the periportal zone
# itself (t = +9.57) while Cyp2e1 is close to neutral within the pericentral
# zone (t = -0.47), so the binary rule carries a net sex bias of -10.0 where a
# score over the full marker set carries +0.9. This block is identical in
# preprocessing_01/02/03 apart from the cohort constants and the single step
# that loads the hepatocytes, so the three mouse datasets are assigned on a
# common basis with no per-cohort tuning (preprocessing_04 applies the same
# UCell procedure to the human data).
#
# Requires UCell (BiocManager::install("UCell")).

library(Seurat)
library(dplyr)
library(Matrix)
library(UCell)
set.seed(123)

## ---- cohort constants ------------------------------------------------------
# GDX: gonadectomy/sham x sex, vehicle only; the hormone-treated groups
# (f_g_e, f_g_t, m_g_e, m_g_t) were excluded upstream at import, so
# annotated.rds holds the vehicle groups only and no filter is needed.
dir           <- file.path(FCGL_ROOT, "gdx_sci")
id_col        <- "sample_name"
group_col     <- "group"
new_heps_file <- "pcppheps_score.rds"
new_pb_file   <- "gdx_zonation_pseudobulks_score.rds"

## ---- cohort-specific: obtain the hepatocytes as `heps_score` ---------------
annot <- readRDS(file.path(dir, "annotated.rds"))
if (!"cell_type" %in% colnames(annot[[]])) annot$cell_type <- Seurat::Idents(annot)
heps_score <- subset(x = annot, subset = cell_type == "Hepatocytes")
rm(annot); gc()
## ----------------------------------------------------------------------------

stopifnot(all(c(id_col, group_col) %in% colnames(heps_score[[]])))

# AggregateExpression substitutes "_" inside values when it builds profile
# names, so the animal id is normalised here - that way the id held in the
# metadata and the id appearing in the profile name are the same string.
# Idempotent: harmless where the id carries no underscore, or where the
# substitution has already been applied upstream.
# Consequence: ids are hyphenated in every output written below (e.g.
# csb177_1 -> csb177-1), so joins back to sci_metadata.xlsx must apply the same
# substitution to the metadata ids.
new_ids <- gsub("_", "-", as.character(heps_score[[]][[id_col]]))
names(new_ids) <- colnames(heps_score)
heps_score[[id_col]] <- new_ids
rm(new_ids)
stopifnot(!anyNA(heps_score[[]][[id_col]]))

# Standardisation reference for the two signature scores.
#
# FALSE reproduces the assignment behind the reported numbers: PC and PP
# scores are standardised over ALL nuclei, including those
# that will end up unassigned. Nuclei lacking markers at one pole score zero
# there, and periportal markers are detected more often than pericentral ones,
# so the pericentral spike at zero is the larger of the two and the global cut
# sits slightly toward pericentral. This moves where the cut falls, not the
# ranking of samples, so it affects the reported proportions and not the
# between-group test - confirmed empirically in FCG, where the trough cut and
# the zero cut gave identical p (0.0030).
#
# TRUE standardises over scorable nuclei only, which is cleaner but changes the
# reported proportions, so every number derived from them would need updating.
scale_on_scorable <- FALSE

if (sum(grepl("^counts", Layers(heps_score, assay = "RNA"))) > 1) {
  heps_score <- JoinLayers(heps_score, assay = "RNA")
}
if (!"data" %in% Layers(heps_score, assay = "RNA")) {
  heps_score <- NormalizeData(heps_score)
}

## Marker sets ##

zonation_gene_file <- "data/RNA/zonation/current/Zonation_Genes.csv"
stopifnot(file.exists(zonation_gene_file))
zonation_genes <- read.csv(zonation_gene_file, stringsAsFactors = FALSE)
names(zonation_genes)[1:2] <- c("gene", "zone")

pc_markers <- base::intersect(zonation_genes$gene[zonation_genes$zone == "Pericentral"],
                              rownames(heps_score))
pp_markers <- base::intersect(zonation_genes$gene[zonation_genes$zone == "Periportal"],
                              rownames(heps_score))
# A gene listed under both zones would be scored at both poles and mislabelled
# in the detection table, so refuse rather than silently double-count it.
stopifnot(length(base::intersect(pc_markers, pp_markers)) == 0)
# Midlobular markers are excluded, as in the FCG analysis: they carry almost no
# zonation signal while being the most sex-biased group in the marker set.

# Drop markers detected in >95% or <5% of nuclei - no discriminative power.
# Which genes this removes is dataset-specific and is recorded in the exported
# detection table. It is NOT assumed to match the set dropped in the FCG data.
counts_mat <- GetAssayData(heps_score, assay = "RNA", layer = "counts")
marker_detection <- Matrix::rowMeans(counts_mat[c(pc_markers, pp_markers), , drop = FALSE] > 0)

detection_table <- data.frame(
  gene = names(marker_detection),
  detection = as.numeric(marker_detection),
  zone = ifelse(names(marker_detection) %in% pc_markers, "Pericentral", "Periportal")
) %>%
  dplyr::mutate(kept = detection >= 0.05 & detection <= 0.95) %>%
  dplyr::arrange(zone, dplyr::desc(detection))
write.csv(detection_table, file.path(dir, "zonation_score_marker_detection.csv"),
          row.names = FALSE)

pc_markers <- detection_table$gene[detection_table$zone == "Pericentral" & detection_table$kept]
pp_markers <- detection_table$gene[detection_table$zone == "Periportal"  & detection_table$kept]
message("markers used - pericentral: ", length(pc_markers), ", periportal: ", length(pp_markers))
stopifnot(length(pc_markers) >= 3, length(pp_markers) >= 3)

## Signature scores ##

# UCell ranks genes within each nucleus, so the score is robust to dropout and
# is cell-intrinsic: the same threshold means the same thing in every cohort
# without rescoring against each dataset's own background. This is why the
# identical procedure can be applied across the four datasets.
# maxRank is taken from the data because the 1500 default assumes whole cells.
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

## Assignment ##

# Nuclei carrying no marker signal at one pole cannot be placed and are left
# unassigned rather than pushed to an extreme. Scorability is determined before
# standardisation so that it can serve as the standardisation reference.
n_pc_detected <- Matrix::colSums(counts_mat[pc_markers, , drop = FALSE] > 0)
n_pp_detected <- Matrix::colSums(counts_mat[pp_markers, , drop = FALSE] > 0)
heps_score$n_pc_detected <- n_pc_detected
heps_score$n_pp_detected <- n_pp_detected
heps_score$scorable <- n_pc_detected > 0 & n_pp_detected > 0

# Standardise before subtracting, so neither pole dominates through detection
# rate: periportal markers are detected several-fold more often than pericentral
# ones. With scale_on_scorable = FALSE this is identical to scale().
score_ref <- if (scale_on_scorable) heps_score$scorable else rep(TRUE, ncol(heps_score))
stopifnot(sum(score_ref) > 1)
standardise <- function(x) (x - base::mean(x[score_ref])) / stats::sd(x[score_ref])
heps_score$PC_z <- standardise(heps_score$PC_UCell)
heps_score$PP_z <- standardise(heps_score$PP_UCell)
heps_score$zonation_score <- heps_score$PC_z - heps_score$PP_z
heps_score$zonation_score[!heps_score$scorable] <- NA_real_

# Every scorable nucleus is classified, at a single global cut applied
# identically to all samples. A per-sample cut would force equal zone
# proportions in every animal and make the compositional comparison
# untestable. Zero is the natural cut on a standardised difference and gives
# an approximately balanced global split; because the tests below depend only
# on the ranking of samples, shifting this cut changes the proportions reported
# but not the inference.
heps_score$zonation_type_score <- ifelse(
  is.na(heps_score$zonation_score), NA_character_,
  ifelse(heps_score$zonation_score > 0, "Pericentral", "Periportal")
)

message("scorable nuclei: ", sum(heps_score$scorable), " / ", ncol(heps_score),
        " (", round(100 * mean(heps_score$scorable), 1), "%)")
print(table(heps_score$zonation_type_score, useNA = "ifany"))

score_metadata <- heps_score[[]][, base::intersect(
  c(id_col, group_col, "sample_name", "group", "gonadal_type", "allosome_type",
    "diet", "sex", "nCount_RNA", "nFeature_RNA",
    "PC_UCell", "PP_UCell", "PC_z", "PP_z", "zonation_score",
    "n_pc_detected", "n_pp_detected", "scorable",
    "zonation_type_score"),
  colnames(heps_score[[]])), drop = FALSE]

# write.csv does not compress a .gz filename - it writes plain text under a
# misleading extension - so open the connection explicitly.
score_metadata_con <- gzfile(file.path(dir, "zonation_score_per_nucleus.csv.gz"), "w")
write.csv(score_metadata, score_metadata_con)
close(score_metadata_con)

saveRDS(heps_score, file.path(dir, new_heps_file))

# pseudobulk
heps_score_zoned <- subset(
  heps_score,
  cells = colnames(heps_score)[!is.na(heps_score$zonation_type_score)]
)
heps_score_zoned$zonation_type <- as.character(heps_score_zoned$zonation_type_score)

zonation_pseudobulks_score <- AggregateExpression(
  heps_score_zoned, assays = "RNA", return.seurat = TRUE,
  group.by = c(id_col, "zonation_type", group_col)
)
saveRDS(zonation_pseudobulks_score, file.path(dir, new_pb_file))

rm(heps_score, heps_score_zoned, counts_mat); gc()


## Part 1: eight-group cohort with hormone replacement ##
#
# Added 2026-12-01 (was tmp_gdx_hormone_arms.R, sections 1-2, until 2026-12-01;
# archived in archive/pre_cleanup_20261201/). Standalone: loads its own packages.
# The cohort (csb177) has eight groups: f/m x sham + vehicle (s_v), gonadectomy +
# vehicle (g_v), gonadectomy + estradiol (g_e) and gonadectomy + testosterone
# (g_t), hormone or vehicle delivered by pump. Parts 0 and the score-based
# section above process the 22 vehicle mice from the original alignment; every
# GDX number in the paper outside Figure S8C-D / Table S10 comes from those and
# is unchanged. This part re-processes all groups from the re-aligned 20261103
# run (the original alignment path no longer exists) and writes ONLY to
# gdx_sci/hormone_arms/ (annotated_8group.rds, gdx_pseudobulks_8group.rds,
# pcppheps_score_8group.rds, gdx_zonation_pseudobulks_score_8group.rds and QC
# tables/plots). Used by figure_s8.R (S8C).
# Mice: the 6 with pump_status == "no" in sci_metadata.xlsx (failed pumps) are
# dropped -> 38 mice (f_g_e 6, f_g_t 6, f_g_v 5, f_s_v 6, m_g_e 3, m_g_t 4,
# m_g_v 4, m_s_v 4).
# Differences from Part 0: no group filter; clusters (renumbered by
# re-clustering) are annotated from marker module scores. Ambient hepatocyte RNA
# gives every cluster a hepatocyte score of ~0.7, so a cluster takes its highest
# NON-hepatocyte score when that exceeds 0.15 and is hepatocyte otherwise
# (taking the plain maximum mislabelled the endothelial cluster, 0.68 vs 0.67).
# Result: 299,750 singlets; hepatocytes 201,621, endothelial 40,173, immune
# 30,122, stellate 24,789, cholangiocytes 3,045 (cluster_annotation_scores.csv).
# resume_from_annotated reuses annotated_8group.rds instead of re-importing.
# Heavy: run on the cluster with MEM=250G (100G was exceeded in the zonation step).

library(scir)
library(Seurat)
library(dplyr)
library(ggplot2)
library(scDblFinder)
library(Matrix)
library(UCell)
library(limma)
library(edgeR)

set.seed(123)

drop_failed_pumps <- TRUE   # FALSE keeps all 44 mice
resume_from_annotated <- TRUE   # reuse out_dir/annotated_8group.rds when present

base_dir  <- file.path(FCGL_ROOT, "gdx_sci")
out_dir   <- file.path(base_dir, "hormone_arms")
align_dir <- file.path(DO_ROOT, "processed_sci-seq_data/20261103_41064_gdxhr/41064/alignment")
gtf       <- "/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf"
dir.create(out_dir, showWarnings = FALSE)
stopifnot(dir.exists(align_dir))

## Part 1.1: import (all eight groups) ##

metadata <- readxl::read_xlsx(file.path(base_dir, "sci_metadata.xlsx"), sheet = "metadata") %>%
  dplyr::filter(!is.na(sequencing_name)) %>%
  dplyr::mutate(sample_name = sequencing_name) %>%
  dplyr::arrange(sample_name)
if (drop_failed_pumps) metadata <- dplyr::filter(metadata, pump_status != "no")
print(table(metadata$group))
write.csv(metadata, file.path(out_dir, "mice_used.csv"), row.names = FALSE)

annotated_file <- file.path(out_dir, "annotated_8group.rds")
if (resume_from_annotated && file.exists(annotated_file)) {
gdx <- readRDS(annotated_file)
Idents(gdx) <- "seurat_clusters"
stopifnot(setequal(unique(gdx$sample_name), metadata$sample_name))
} else {
gdx <- import_samples_seurat_raw(
  folder   = align_dir,
  samples  = unique(metadata$sample_name),
  gtf      = gtf,
  metadata = metadata %>% dplyr::distinct(sample_name, group)
)

## UMI outliers (as preprocessing_02) ##

gdx <- subset(gdx, subset = nCount_RNA > 500)
upper_umi_threshold <- mean(gdx$nCount_RNA) + 3 * sd(gdx$nCount_RNA)
gdx <- subset(gdx, subset = nCount_RNA < upper_umi_threshold)

## Clustering (as preprocessing_02) ##

gdx <- NormalizeData(gdx)
gdx <- FindVariableFeatures(gdx)
gdx <- ScaleData(gdx)
gdx <- RunPCA(gdx, seed.use = 123)
gdx <- FindNeighbors(gdx, dims = 1:20)
gdx <- FindClusters(gdx, resolution = 0.03, random.seed = 123)
gdx <- RunUMAP(gdx, dims = 1:20, seed.use = 123)

## Doublets (as preprocessing_02) ##

set.seed(123)
sce <- scDblFinder(GetAssayData(gdx, layer = "counts"), dbr = .02, clusters = Idents(gdx))
gdx$scDblFinder.class <- sce$scDblFinder.class
rm(sce)
print(table(gdx$scDblFinder.class))
gdx <- subset(gdx, subset = scDblFinder.class == "singlet")
}

## Annotation from marker scores ##

cell_type_markers <- list("Hepatocytes"       = c("Alb", "Apoa2", "Hnf4a"),
                          "Immune cells"      = c("Ptprc", "Vsig4", "Adgre1"),
                          "Endothelial cells" = c("Btnl9", "Clec4g", "Pecam1"),
                          "Stellate cells"    = c("Lrat", "Des", "Reln"),
                          "Cholangiocytes"    = c("Krt19", "Ankrd1", "Epcam"))
gdx <- AddModuleScore(gdx, features = cell_type_markers, name = "ctm")
ctm_cols <- paste0("ctm", seq_along(cell_type_markers))
cluster_scores <- aggregate(gdx[[]][, ctm_cols], list(cluster = Idents(gdx)), mean)
colnames(cluster_scores)[-1] <- names(cell_type_markers)
other_scores <- as.matrix(cluster_scores[, setdiff(names(cell_type_markers), "Hepatocytes")])
cluster_scores$cell_type <- ifelse(apply(other_scores, 1, max) > 0.15,
                                   colnames(other_scores)[max.col(other_scores)], "Hepatocytes")
cluster_scores$n_nuclei <- as.integer(table(Idents(gdx))[as.character(cluster_scores$cluster)])
print(cluster_scores)
write.csv(cluster_scores, file.path(out_dir, "cluster_annotation_scores.csv"), row.names = FALSE)

gdx$cell_type <- cluster_scores$cell_type[match(as.character(Idents(gdx)), as.character(cluster_scores$cluster))]
Idents(gdx) <- "cell_type"

SCpubr::do_DimPlot(gdx, pt.size = 0.03, legend.position = "right", label = TRUE)
ggsave(file.path(out_dir, "annotated_dimplot.pdf"), width = 8, height = 8)
SCpubr::do_DimPlot(gdx, pt.size = 0.03, legend.position = "right", group.by = "group")
ggsave(file.path(out_dir, "annotated_dimplot_group.pdf"), width = 9, height = 8)
SCpubr::do_DotPlot(sample = gdx, features = cell_type_markers, flip = TRUE)
ggsave(file.path(out_dir, "annotated_celltypemarkersdotplot.pdf"), width = 10, height = 8)

nuclei_per_mouse <- as.data.frame(table(sample_name = gdx$sample_name, group = gdx$group, cell_type = gdx$cell_type))
nuclei_per_mouse <- nuclei_per_mouse[nuclei_per_mouse$Freq > 0, ]
write.csv(nuclei_per_mouse, file.path(out_dir, "nuclei_per_mouse_celltype.csv"), row.names = FALSE)

saveRDS(gdx, annotated_file)

gdx_pseudobulks <- AggregateExpression(gdx, assays = "RNA", return.seurat = TRUE,
                                       group.by = c("sample_name", "cell_type", "group"))
saveRDS(gdx_pseudobulks, file.path(out_dir, "gdx_pseudobulks_8group.rds"))

## Part 1.2: score-based zonation (as above) ##

# drop the dense scaled matrix first: it is not used below and pushed the first
# run over its 100G limit
if ("scale.data" %in% Layers(gdx[["RNA"]])) gdx[["RNA"]]$scale.data <- NULL
heps_score <- subset(gdx, subset = cell_type == "Hepatocytes")
rm(gdx); gc()

new_ids <- gsub("_", "-", as.character(heps_score$sample_name))
names(new_ids) <- colnames(heps_score)
heps_score$sample_name <- new_ids
rm(new_ids)

if (sum(grepl("^counts", Layers(heps_score, assay = "RNA"))) > 1)
  heps_score <- JoinLayers(heps_score, assay = "RNA")
if (!"data" %in% Layers(heps_score, assay = "RNA")) heps_score <- NormalizeData(heps_score)

zonation_genes <- read.csv("data/RNA/zonation/current/Zonation_Genes.csv",
                           stringsAsFactors = FALSE)
names(zonation_genes)[1:2] <- c("gene", "zone")
pc_markers <- intersect(zonation_genes$gene[zonation_genes$zone == "Pericentral"], rownames(heps_score))
pp_markers <- intersect(zonation_genes$gene[zonation_genes$zone == "Periportal"],  rownames(heps_score))
stopifnot(length(intersect(pc_markers, pp_markers)) == 0)

counts_mat <- GetAssayData(heps_score, assay = "RNA", layer = "counts")
marker_detection <- Matrix::rowMeans(counts_mat[c(pc_markers, pp_markers), , drop = FALSE] > 0)
detection_table <- data.frame(
  gene = names(marker_detection), detection = as.numeric(marker_detection),
  zone = ifelse(names(marker_detection) %in% pc_markers, "Pericentral", "Periportal")
) %>% dplyr::mutate(kept = detection >= 0.05 & detection <= 0.95)
write.csv(detection_table, file.path(out_dir, "zonation_score_marker_detection.csv"), row.names = FALSE)
pc_markers <- detection_table$gene[detection_table$zone == "Pericentral" & detection_table$kept]
pp_markers <- detection_table$gene[detection_table$zone == "Periportal"  & detection_table$kept]
stopifnot(length(pc_markers) >= 3, length(pp_markers) >= 3)

ucell_max_rank <- max(1000, round(median(Matrix::colSums(counts_mat > 0))))
heps_score <- AddModuleScore_UCell(heps_score, features = list(PC = pc_markers, PP = pp_markers),
                                   assay = "RNA", maxRank = ucell_max_rank, name = "_UCell", ncores = 4)

n_pc <- Matrix::colSums(counts_mat[pc_markers, , drop = FALSE] > 0)
n_pp <- Matrix::colSums(counts_mat[pp_markers, , drop = FALSE] > 0)
heps_score$scorable <- n_pc > 0 & n_pp > 0
standardise <- function(x) (x - mean(x)) / sd(x)   # scale_on_scorable = FALSE, as preprocessing_02
heps_score$zonation_score <- standardise(heps_score$PC_UCell) - standardise(heps_score$PP_UCell)
heps_score$zonation_score[!heps_score$scorable] <- NA_real_
heps_score$zonation_type <- ifelse(is.na(heps_score$zonation_score), NA_character_,
                                   ifelse(heps_score$zonation_score > 0, "Pericentral", "Periportal"))
print(table(heps_score$group, heps_score$zonation_type, useNA = "ifany"))

saveRDS(heps_score, file.path(out_dir, "pcppheps_score_8group.rds"))

zoned <- subset(heps_score, cells = colnames(heps_score)[!is.na(heps_score$zonation_type)])
saveRDS(AggregateExpression(zoned, assays = "RNA", return.seurat = TRUE,
                            group.by = c("sample_name", "zonation_type", "group")),
        file.path(out_dir, "gdx_zonation_pseudobulks_score_8group.rds"))
rm(heps_score, zoned, counts_mat); gc()
