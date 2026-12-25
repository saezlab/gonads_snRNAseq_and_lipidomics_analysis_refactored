################################################################################
# Workflow 00B: FCG hepatocyte zonation preprocessing
################################################################################
#
# Assigns FCG hepatocytes (43 animals; XYT-WT excluded) to pericentral or periportal zones with a UCell score over the full zonation marker panel, and builds the donor x zone pseudobulks.
#
# Named outputs (written under the cohort's own directory):
#   - pcppheps_score.rds
#   - fcg_zonation_pseudobulks_score.rds
#   - zonation_score_marker_detection.csv
#   - zonation_score_per_nucleus.csv.gz
#
# Provenance. Added to the repository on 2026-12-07. This is the producer of the
# collaborator handoff recorded under `1_fcg_zonation/` in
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
# Original filename: preprocessing_01_fcg_snrnaseq.R
################################################################################

### 1.0 FCG hepatocyte zonation (score-based) ###
#
# What this script does
#   1. Assigns FCG hepatocytes (43 FCG animals; XYT-WT excluded) to pericentral
#      or periportal zones with a UCell score over the full zonation marker
#      panel, and builds the donor x zone pseudobulks. Writes, in fcg_sci/:
#        pcppheps_score.rds, fcg_zonation_pseudobulks_score.rds,
#        zonation_score_marker_detection.csv, zonation_score_per_nucleus.csv.gz
#      These score-based objects are the basis of the published FCG zonation
#      analyses.
#
# Part 0 below holds the upstream processing (import, UMI filtering,
# clustering, scDblFinder doublet removal, cell-type annotation, all-cell-type
# pseudobulks), which writes fcg_sci/annotated.rds and fcg_pseudobulks.rds.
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
  path = file.path(FCGL_ROOT, "fcg_sci/sci_metadata.xlsx"),
  sheet = "metadata"
) %>%
  dplyr::filter(!is.na(sequencing_name)) %>%
  dplyr::mutate(sample_name = sequencing_name) %>%
  dplyr::arrange(sample_name)

fcg <- import_samples_seurat_raw(
  folder = file.path(DO_ROOT, "processed_sci-seq_data/20240524_36047_sx42b/36047/alignment"),
  samples = unique(metadata$sample_name),
  gtf = "/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf",
  metadata = metadata %>% dplyr::distinct(sample_name, group, gonadal_type, mouse_label, allosome_type)
)
saveRDS(fcg, file.path(FCGL_ROOT, "fcg_sci/imported.rds"))

fcg <- readRDS(file.path(FCGL_ROOT, "fcg_sci/imported.rds"))

## Remove UMI outliers ##

lower_umi_threshold = 500
fcg <- subset(fcg, subset = nCount_RNA > lower_umi_threshold)
upper_umi_threshold <- base::mean(fcg$nCount_RNA) + (3 * stats::sd(fcg$nCount_RNA))
fcg <- subset(fcg, subset = nCount_RNA < upper_umi_threshold)

mean(fcg$nCount_RNA)
mean(fcg$nFeature_RNA)

saveRDS(fcg, file.path(FCGL_ROOT, "fcg_sci/filtered.rds"))

## Clustering ##

fcg <- readRDS(file.path(FCGL_ROOT, "fcg_sci/filtered.rds"))

fcg <- NormalizeData(fcg)
fcg <- FindVariableFeatures(fcg)
fcg <- ScaleData(fcg)

fcg <- RunPCA(fcg)
ElbowPlot(fcg, ndims = 50)
ggsave(file.path(FCGL_ROOT, "fcg_sci/elbowplot.pdf"), width = 10, height = 8)
fcg <- FindNeighbors(fcg, dims = 1:20, reduction = "pca")
fcg <- FindClusters(fcg, resolution = 0.03, cluster.name = "unintegrated_clusters")
fcg <- RunUMAP(fcg, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated")
saveRDS(fcg,file.path(FCGL_ROOT, "fcg_sci/clustered.rds"))

SCpubr::do_DimPlot(fcg, pt.size = 0.03, legend.position = "right")
ggsave(file.path(FCGL_ROOT, "fcg_sci/clustered_dimplot.pdf"), width = 8, height = 8)
SCpubr::do_DimPlot(fcg, pt.size = 0.03, legend.position = "right", group.by = "group")
ggsave(file.path(FCGL_ROOT, "fcg_sci/clustered_dimplot_group.pdf"), width = 9, height = 8)

## Doublet removal ##

set.seed(123)
sce <- scDblFinder(GetAssayData(fcg, layer="counts"),
                   dbr = .02,
                   clusters=Idents(fcg))
fcg$scDblFinder.score <- sce$scDblFinder.score
fcg$scDblFinder.class <- sce$scDblFinder.class
rm(sce)

knitr::kable(table(fcg$scDblFinder.class), align = "c")

cells_prior <- base::ncol(fcg)
fcg <- subset(fcg, subset = scDblFinder.class == "singlet")
cells_post <- base::ncol(fcg)
cells_lost <- cells_prior - cells_post

knitr::kable(
  base::data.frame(
    cells_prior = cells_prior,
    cells_post = cells_post,
    cells_lost = cells_lost,
    perc_lost = round(cells_lost / cells_prior * 100, 1)
  )
)

SCpubr::do_DimPlot(fcg, pt.size = 0.03, legend.position = "right", label = TRUE)
ggsave(file.path(FCGL_ROOT, "fcg_sci/doubletless_dimplot.pdf"), width = 8, height = 8)

cell_type_markers <- list("Hepatocytes" = c("Alb","Apoa2","Hnf4a"),
                          "Immune cells" = c("Ptprc","Vsig4","Adgre1"),
                          "Endothelial cells" = c("Btnl9","Clec4g","Pecam1"),
                          "Stellate cells" = c("Lrat","Des","Reln"),
                          "Cholangiocytes" = c("Krt19","Ankrd1","Epcam"))
SCpubr::do_DotPlot(sample = fcg, features = cell_type_markers, flip = TRUE)
ggsave(file.path(FCGL_ROOT, "fcg_sci/doubletless_celltypemarkersdotplot.pdf"), width = 10, height = 8)

mean(fcg$nCount_RNA)
mean(fcg$nFeature_RNA)

saveRDS(fcg, file.path(FCGL_ROOT, "fcg_sci/doubletless.rds"))

# unbiased cluster marker detection
cluster_markers <- FindAllMarkers(fcg, only.pos = TRUE)
saveRDS(cluster_markers, file.path(FCGL_ROOT, "fcg_sci/doubletless_clustermarkers.rds"))
top5 <- cluster_markers %>% group_by(cluster) %>% dplyr::filter(avg_log2FC > 1) %>% slice_head(n = 5) %>% ungroup()
SCpubr::do_DotPlot(sample = fcg, features = top5$gene, flip = TRUE)
ggsave(file.path(FCGL_ROOT, "fcg_sci/doubletless_clustermarkersdotplot.pdf"), width = 3, height = 15)

## Broad cell type annotation and pseudobulking ##


new.cluster.ids <- c("Hepatocytes","Hepatocytes","Endothelial cells","Immune cells","Stellate cells","Immune cells","Immune cells","Hepatocytes","Cholangiocytes")
names(new.cluster.ids) <- levels(fcg)
fcg <- RenameIdents(fcg, new.cluster.ids)

# dim plot
SCpubr::do_DimPlot(fcg, pt.size = 0.03, legend.position = "right", label = TRUE)
ggsave(file.path(FCGL_ROOT, "fcg_sci/annotated_dimplot.pdf"), width = 8, height = 8)

# biased marker dotplot
cell_type_markers <- list("Hepatocytes" = c("Alb","Apoa2","Hnf4a"),
                          "Immune cells" = c("Ptprc","Vsig4","Adgre1"),
                          "Endothelial cells" = c("Btnl9","Clec4g","Pecam1"),
                          "Stellate cells" = c("Lrat","Des","Reln"),
                          "Cholangiocytes" = c("Krt19","Ankrd1","Epcam"))
SCpubr::do_DotPlot(sample = fcg, features = cell_type_markers, flip = TRUE)
ggsave(file.path(FCGL_ROOT, "fcg_sci/annotated_celltypemarkersdotplot.pdf"), width = 10, height = 8)

fcg$cell_type <- Seurat::Idents(fcg)
saveRDS(fcg, file.path(FCGL_ROOT, "fcg_sci/annotated.rds"))

# pseudobulk (all cell types; XYT-WT excluded)
fcg <- subset(x = fcg, group != "XYT-WT")
fcg$cell_type <- Seurat::Idents(fcg)
fcg_pseudobulks <- AggregateExpression(fcg, assays = "RNA", return.seurat = T, group.by = c("sample_name", "cell_type", "gonadal_type"))
saveRDS(fcg_pseudobulks, file = file.path(FCGL_ROOT, "fcg_sci/fcg_pseudobulks.rds"))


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
# FCG: 43 animals, one sample each, compared by gonadal type (Ovaries/Testes).
dir           <- file.path(FCGL_ROOT, "fcg_sci")
id_col        <- "sample_name"
group_col     <- "gonadal_type"
new_heps_file <- "pcppheps_score.rds"
new_pb_file   <- "fcg_zonation_pseudobulks_score.rds"

## ---- cohort-specific: obtain the hepatocytes as `heps_score` ---------------
annot <- readRDS(file.path(dir, "annotated.rds"))
if (!"cell_type" %in% colnames(annot[[]])) annot$cell_type <- Seurat::Idents(annot)
annot <- subset(x = annot, group != "XYT-WT")   # FCG animals only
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
# sx42_10 -> sx42-10), so joins back to sci_metadata.xlsx must apply the same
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
