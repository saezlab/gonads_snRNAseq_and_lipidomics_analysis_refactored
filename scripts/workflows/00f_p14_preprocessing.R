################################################################################
# Workflow 00F: P14 (14-day-old) liver sci-RNA-seq preprocessing
################################################################################
#
# Imports the csb303 P14 liver experiment, merges its two sequencing batches, filters, clusters, removes doublets, annotates broad cell types, assigns sex from expression and builds pseudobulks.
#
# Named outputs (written under the cohort's own directory):
#   - p14_pseudobulks.rds
#   - annotated.rds
#   - sex_assignment.csv
#   - qc_summary.csv
#
# Provenance. Added to the repository on 2026-12-07. This is the producer of the
# collaborator handoff recorded under `4_p14/` in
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
# Original filename: preprocessing_05_p14_snrnaseq.R
################################################################################

### 5.0 P14 (14-day-old) liver sci-RNA-seq: import and preprocessing ###
#
# What this script does
#   Imports the csb303 p14 liver sci-RNA-seq experiment, merges its two
#   sequencing batches, filters, clusters, removes doublets, annotates broad
#   cell types, assigns sex from expression, and builds pseudobulks. Writes,
#   in p14_sci/:
#     imported.rds, filtered.rds, clustered.rds, doubletless.rds,
#     annotated.rds, p14_pseudobulks.rds,
#     sex_assignment.csv, qc_summary.csv
#   and, in p14_sci/zonation_feasibility/, the zonation diagnostic of the last
#   section.
#
# Purpose. Six 14-day-old livers (3 male, 3 female by husbandry record), to ask
# whether the gonad-dependent genes identified in the FCG and GDX experiments
# are already sex-biased before puberty. That comparison is made in figure_s8.R;
# this script only produces the objects it needs.
#
# THE TWO BATCHES. The experiment was sequenced twice:
#   20261129_44766  flow cell 251005_VH00211_478_222FKH2NX, p5 A07:H07, p7 E01:E11
#   20261129_44847  flow cell 251014_VH00693_263_222GCCVNX, p5 A08:H08, p7 G01:G10
# Same six samples (csb303-1..6) in both. They are DIFFERENT nuclei, not the
# same library resequenced: the p5/p7 index ranges differ, and the raw cell
# barcodes of the two runs do not intersect at all (checked: 0 shared barcodes
# out of 2.9 M and 3.2 M). So the two are merged as additional nuclei, and the
# counts are NOT summed per barcode. The check is repeated below as an
# assertion, because getting this wrong would silently double-count nuclei.
#
# Follows the structure of preprocessing_01/02/03 (import -> UMI filter ->
# cluster -> scDblFinder -> cell type -> pseudobulk) with two additions this
# cohort needs: the batch merge above, and sex called from Xist and chrY
# expression rather than taken from the husbandry record.
#
# NOT done here: the UCell hepatocyte zonation block that preprocessing_01/02/03
# run after Part 0. Zonation at p14 is a separate question from sex bias, and
# the published zonation marker panel is validated in adult liver. The last
# section of this script checks whether that panel is zonal at P14 at all,
# which is the prerequisite for adding the block. It reads the marker list
# data/RNA/zonation/current/Zonation_Genes.csv, the copy tracked in this
# repository, so run this script from the repository root. Until 2026-12-24 it
# read an off-repository copy of the same list under DO_ROOT; the two files are
# byte-identical.
#
# An earlier import of the same library (different alignment run, Oct 2025) is
# under MISC_ROOT as erc_synergy_sci/csb303a.rds and csb303b.rds. This script uses
# the 2026-11-29 alignments and is independent of it.
#
# Needs scir, Seurat, scDblFinder, SCpubr, dplyr, ggplot2.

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

dir_p14 <- file.path(FCGL_ROOT, "p14_sci")
dir.create(dir_p14, showWarnings = FALSE, recursive = TRUE)

gtf_p14 <- Sys.getenv("FCGL_GTF_VM34", "annotations/gencode.vM34.basic.annotation.gtf")

# the two alignment runs, in the order they are merged
runs_p14 <- c(
  b44766 = file.path(DO_ROOT, "processed_sci-seq_data/20261129_44766/44766/alignment"),
  b44847 = file.path(DO_ROOT, "processed_sci-seq_data/20261129_44847/44847/alignment")
)


## Import data ##

# group here is the husbandry record ("male-ctrl" / "female-ctrl"). It is kept
# as recorded_group and is NOT used to assign sex below - sex is called from
# the data and then checked against it.
metadata_p14 <- readxl::read_xlsx(
  path = file.path(MISC_ROOT, "erc_synergy_sci/metadata.xlsx"),
  sheet = "metadata"
) %>%
  dplyr::filter(!is.na(sequencing_name), age == "p14") %>%
  dplyr::mutate(sample_name = sequencing_name,
                recorded_group = group) %>%
  dplyr::arrange(sample_name)
stopifnot(nrow(metadata_p14) == 6,
          sum(metadata_p14$recorded_group == "male-ctrl") == 3,
          sum(metadata_p14$recorded_group == "female-ctrl") == 3)
print(as.data.frame(metadata_p14[, c("sample_name", "age", "recorded_group")]))

# The two runs must not share cell barcodes, or merging them would stack the
# same nucleus twice. Checked on the raw barcode lists of one sample; the p5/p7
# segments that differ between runs are the leading fields of every barcode.
bc_file <- function(run, sample) {
  file.path(run, paste0(sample, "_mouse_Solo.out"), "GeneFull_Ex50pAS", "raw", "barcodes.tsv")
}
bc_a <- readLines(bc_file(runs_p14[["b44766"]], "csb303-1"))
bc_b <- readLines(bc_file(runs_p14[["b44847"]], "csb303-1"))
cat(sprintf("raw barcodes: %s %d, %s %d, shared %d\n",
            "44766", length(bc_a), "44847", length(bc_b),
            length(intersect(bc_a, bc_b))))
stopifnot(length(intersect(bc_a, bc_b)) == 0)
rm(bc_a, bc_b)

import_one <- function(run_dir) {
  import_samples_seurat_raw(
    folder = run_dir,
    samples = unique(metadata_p14$sample_name),
    gtf = gtf_p14,
    metadata = metadata_p14 %>% dplyr::distinct(sample_name, age, recorded_group)
  )
}

p14_list <- lapply(runs_p14, import_one)
for (b in names(p14_list)) p14_list[[b]]$batch <- sub("^b", "", b)

p14 <- merge(p14_list[[1]], y = p14_list[[2]])
p14 <- SeuratObject::JoinLayers(p14, assay = "RNA")
# merge() would have appended _1/_2 suffixes had any barcode collided; none did
stopifnot(!anyDuplicated(colnames(p14)),
          sum(ncol(p14_list[[1]]), ncol(p14_list[[2]])) == ncol(p14))
# the gene-level metadata (incl. gene_chr, needed for the sex call) survives the merge
stopifnot("gene_chr" %in% colnames(p14[["RNA"]][[]]))
rm(p14_list)

print(table(p14$sample_name, p14$batch))
saveRDS(p14, file.path(dir_p14, "imported.rds"))


## Remove UMI outliers ##
#
# Same rule as preprocessing_01/02: a fixed floor, then a per-dataset ceiling at
# mean + 3 SD. (import_samples_seurat_raw has already applied its own 500-10000
# window, so the floor is a no-op here and is kept for comparability.)

p14 <- readRDS(file.path(dir_p14, "imported.rds"))

lower_umi_threshold <- 500
p14 <- subset(p14, subset = nCount_RNA > lower_umi_threshold)
upper_umi_threshold <- base::mean(p14$nCount_RNA) + (3 * stats::sd(p14$nCount_RNA))
p14 <- subset(p14, subset = nCount_RNA < upper_umi_threshold)

cat(sprintf("after UMI filter: %d nuclei, mean nCount %.0f, mean nFeature %.0f\n",
            ncol(p14), mean(p14$nCount_RNA), mean(p14$nFeature_RNA)))

saveRDS(p14, file.path(dir_p14, "filtered.rds"))


## Clustering ##

p14 <- readRDS(file.path(dir_p14, "filtered.rds"))

p14 <- NormalizeData(p14)
p14 <- FindVariableFeatures(p14)
p14 <- ScaleData(p14)

p14 <- RunPCA(p14)
ElbowPlot(p14, ndims = 50)
ggsave(file.path(dir_p14, "elbowplot.pdf"), width = 10, height = 8)
p14 <- FindNeighbors(p14, dims = 1:20, reduction = "pca")
p14 <- FindClusters(p14, resolution = 0.03, cluster.name = "unintegrated_clusters")
p14 <- RunUMAP(p14, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated")
saveRDS(p14, file.path(dir_p14, "clustered.rds"))

SCpubr::do_DimPlot(p14, pt.size = 0.1, legend.position = "right")
ggsave(file.path(dir_p14, "clustered_dimplot.pdf"), width = 8, height = 8)
# Unintegrated, as in preprocessing_01/02. This plot is the check on whether the
# two sequencing batches need integrating: if the clusters split by batch rather
# than by cell type, revisit before using the pseudobulks.
SCpubr::do_DimPlot(p14, pt.size = 0.1, legend.position = "right", group.by = "batch")
ggsave(file.path(dir_p14, "clustered_dimplot_batch.pdf"), width = 9, height = 8)
SCpubr::do_DimPlot(p14, pt.size = 0.1, legend.position = "right", group.by = "sample_name")
ggsave(file.path(dir_p14, "clustered_dimplot_sample.pdf"), width = 9, height = 8)
print(table(p14$unintegrated_clusters, p14$batch))


## Doublet removal ##

set.seed(123)
sce <- scDblFinder(GetAssayData(p14, layer = "counts"),
                   dbr = .02,
                   clusters = Idents(p14))
p14$scDblFinder.score <- sce$scDblFinder.score
p14$scDblFinder.class <- sce$scDblFinder.class
rm(sce)

cells_prior <- base::ncol(p14)
p14 <- subset(p14, subset = scDblFinder.class == "singlet")
cells_post <- base::ncol(p14)
cat(sprintf("doublets: %d -> %d nuclei (%.1f%% removed)\n",
            cells_prior, cells_post, (cells_prior - cells_post) / cells_prior * 100))

cell_type_markers <- list("Hepatocytes" = c("Alb", "Apoa2", "Hnf4a"),
                          "Immune cells" = c("Ptprc", "Vsig4", "Adgre1"),
                          "Endothelial cells" = c("Btnl9", "Clec4g", "Pecam1"),
                          "Stellate cells" = c("Lrat", "Des", "Reln"),
                          "Cholangiocytes" = c("Krt19", "Ankrd1", "Epcam"))
SCpubr::do_DotPlot(sample = p14, features = cell_type_markers, flip = TRUE)
ggsave(file.path(dir_p14, "doubletless_celltypemarkersdotplot.pdf"), width = 10, height = 8)

saveRDS(p14, file.path(dir_p14, "doubletless.rds"))


## Broad cell type annotation ##
#
# preprocessing_01/02 carry a hand-written cluster -> cell type vector, read off
# the marker dot plot for that dataset. The cluster numbering of a new dataset
# is not known in advance, so the assignment is made here by scoring each
# cluster against the same five marker sets and taking the best match. The
# scores are printed and the dot plot above is written, so the call can be
# checked; replace this block with an explicit vector if any cluster is wrong.

p14 <- readRDS(file.path(dir_p14, "doubletless.rds"))

avg_p14 <- AverageExpression(p14, assays = "RNA", layer = "data",
                             group.by = "unintegrated_clusters")$RNA
# z-score each marker across clusters, then average within each marker set, so a
# ubiquitous gene cannot dominate and a cluster is judged on relative expression
z_p14 <- t(scale(t(log1p(avg_p14))))
score_p14 <- sapply(cell_type_markers, function(g) {
  g <- intersect(g, rownames(z_p14))
  colMeans(z_p14[g, , drop = FALSE], na.rm = TRUE)
})
print(round(score_p14, 2))

# AverageExpression prefixes a purely numeric group name with "g", so its
# rownames are "g0".."g5" while levels(p14) are "0".."5". Left unmapped, the
# lookup below returns NA for every cluster, every cell loses its cell_type,
# and nothing fails until AggregateExpression reports "No cells found" three
# steps later. Map back explicitly and assert.
if (!all(rownames(score_p14) %in% levels(p14))) {
  stripped <- sub("^g", "", rownames(score_p14))
  stopifnot(setequal(stripped, levels(p14)))
  rownames(score_p14) <- stripped
}

best_p14 <- colnames(score_p14)[max.col(score_p14, ties.method = "first")]
names(best_p14) <- rownames(score_p14)
# A cluster that matches nothing well is left labelled so it is visible rather
# than silently folded into the nearest type.
margin_p14 <- apply(score_p14, 1, function(r) sort(r, decreasing = TRUE)[1] - sort(r, decreasing = TRUE)[2])
best_p14[apply(score_p14, 1, max) < 0.5] <- "Unassigned"
print(data.frame(cluster = names(best_p14), cell_type = best_p14,
                 top_score = round(apply(score_p14, 1, max), 2),
                 margin = round(margin_p14, 2)))

new.cluster.ids <- best_p14[levels(p14)]
names(new.cluster.ids) <- levels(p14)
stopifnot(!anyNA(new.cluster.ids))
p14 <- RenameIdents(p14, new.cluster.ids)
p14$cell_type <- Seurat::Idents(p14)
stopifnot(!anyNA(p14$cell_type))

SCpubr::do_DimPlot(p14, pt.size = 0.1, legend.position = "right", label = TRUE)
ggsave(file.path(dir_p14, "annotated_dimplot.pdf"), width = 8, height = 8)
SCpubr::do_DotPlot(sample = p14, features = cell_type_markers, flip = TRUE)
ggsave(file.path(dir_p14, "annotated_celltypemarkersdotplot.pdf"), width = 10, height = 8)
print(table(p14$cell_type, p14$sample_name))


## Sex assignment from Xist and Y-linked gene expression ##
#
# Same basis as the FCG genotyping panel (figure_s4.R, panel S3E): total counts
# of the chrY genes, excluding Sry (not reliably captured) and Erdr1y (a
# pseudoautosomal-like multi-mapper), against Xist. One sample is one animal, so
# the call is made per sample, not per nucleus. Counts are expressed per million
# sample UMIs so samples of different depth are comparable.
#
# The husbandry record is in recorded_group and is only compared with the call;
# it does not feed into it.

genes_Y_p14 <- p14[["RNA"]][[]] %>%
  dplyr::filter(gene_chr == "chrY", !gene_name %in% c("Sry", "Erdr1y")) %>%
  dplyr::pull(gene_name)
cat(sprintf("chrY genes used: %d\n", length(genes_Y_p14)))
stopifnot(length(genes_Y_p14) > 0, "Xist" %in% rownames(p14))

counts_p14 <- GetAssayData(p14, layer = "counts")
sex_p14 <- data.frame(
  sample_name = p14$sample_name,
  total = p14$nCount_RNA,
  chrY = Matrix::colSums(counts_p14[genes_Y_p14, , drop = FALSE]),
  Xist = as.numeric(counts_p14["Xist", ])
) %>%
  dplyr::group_by(sample_name) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   total = sum(total), chrY = sum(chrY), Xist = sum(Xist),
                   .groups = "drop") %>%
  dplyr::mutate(chrY_cpm = chrY / total * 1e6,
                Xist_cpm = Xist / total * 1e6,
                sex_called = ifelse(chrY_cpm > Xist_cpm, "male", "female"))

# The call is only trustworthy if the two groups are far apart, so require a
# 10-fold gap on both markers rather than assuming the ratio rule separated them.
gap <- function(v, g) min(v[g == "male"]) / max(v[g == "female"])
stopifnot(all(table(sex_p14$sex_called) == 3))
cat(sprintf("chrY separation (min male / max female): %.1fx\n",
            gap(sex_p14$chrY_cpm, sex_p14$sex_called)))
cat(sprintf("Xist separation (min female / max male): %.1fx\n",
            min(sex_p14$Xist_cpm[sex_p14$sex_called == "female"]) /
              max(sex_p14$Xist_cpm[sex_p14$sex_called == "male"])))
stopifnot(gap(sex_p14$chrY_cpm, sex_p14$sex_called) > 10,
          min(sex_p14$Xist_cpm[sex_p14$sex_called == "female"]) /
            max(sex_p14$Xist_cpm[sex_p14$sex_called == "male"]) > 10)

sex_p14 <- sex_p14 %>%
  dplyr::left_join(metadata_p14 %>% dplyr::select(sample_name, recorded_group), by = "sample_name") %>%
  dplyr::mutate(recorded_sex = sub("-ctrl$", "", recorded_group),
                agrees = sex_called == recorded_sex)
print(as.data.frame(sex_p14))
write.csv(sex_p14, file.path(dir_p14, "sex_assignment.csv"), row.names = FALSE)

# Disagreement with the husbandry record is reported, not silently accepted: a
# mismatch means either a mislabelled animal or a sample swap, and which one it
# is cannot be settled from the counts alone.
if (!all(sex_p14$agrees)) {
  warning("sex call disagrees with the husbandry record for: ",
          paste(sex_p14$sample_name[!sex_p14$agrees], collapse = ", "),
          " - resolve before using these samples")
}

p14$sex <- sex_p14$sex_called[match(p14$sample_name, sex_p14$sample_name)]
stopifnot(!anyNA(p14$sex))

ggplot(sex_p14, aes(Xist_cpm, chrY_cpm, colour = sex_called)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = sample_name), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8")) +
  labs(x = "Xist (counts per million sample UMIs)",
       y = "chrY genes (counts per million sample UMIs)",
       colour = NULL, title = "P14 sex assignment") +
  theme_classic(base_size = 11)
ggsave(file.path(dir_p14, "sex_assignment.pdf"), width = 6, height = 5)

saveRDS(p14, file.path(dir_p14, "annotated.rds"))


## Pseudobulks ##
#
# One pseudobulk per animal x cell type, carrying the called sex. Batch is not a
# grouping variable: the two sequencing batches are nuclei from the same six
# animals, so they are pooled per animal. The per-animal, per-cell-type matrix
# is what the FCG/GDX gonad-dependent gene comparison needs.

p14_pseudobulks <- AggregateExpression(
  p14, assays = "RNA", return.seurat = TRUE,
  group.by = c("sample_name", "cell_type", "sex")
)
saveRDS(p14_pseudobulks, file.path(dir_p14, "p14_pseudobulks.rds"))
cat(sprintf("pseudobulks: %d\n", ncol(p14_pseudobulks)))


## QC summary ##

qc_p14 <- p14@meta.data %>%
  dplyr::group_by(sample_name, batch, sex, recorded_group) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   median_umi = median(nCount_RNA),
                   median_genes = median(nFeature_RNA),
                   .groups = "drop")
print(as.data.frame(qc_p14))
write.csv(qc_p14, file.path(dir_p14, "qc_summary.csv"), row.names = FALSE)

cat(sprintf("\nDONE: %d nuclei, %d samples, %d batches -> %s\n",
            ncol(p14), dplyr::n_distinct(p14$sample_name),
            dplyr::n_distinct(p14$batch), dir_p14))


## Zonation feasibility at P14 (not used by any figure) ##
#
# Was analysis_p14_zonation_feasibility.R until 2026-11-30. A diagnostic only:
# it answers whether a zonation assignment at P14 would mean anything, which is
# why the UCell zonation block of preprocessing_01/02/03 is not run above. Reads
# annotated.rds written above and the adult pcppheps_score.rds; heavy (loads
# all adult hepatocyte nuclei), so submit with run_on_cluster.sh if re-running.
#
# NOT a test of sexually dimorphic zonation. From the published adult data the
# pericentral-proportion difference is 4.2 percentage points (0.539 ovaries vs
# 0.497 testes, 43 mice, pooled SD 0.045, Cohen d 0.93), which at 3 mice per sex
# gives 14% power. A compartment proportion is one number per animal, so unlike
# the gene-level analysis there is nothing to borrow strength from. This script
# therefore deliberately does NOT compare compartment proportions between the
# sexes, and nothing downstream should.
#
# The question it does answer is the prerequisite one: do the published Halpern
# landmark genes behave zonally at P14 at all? This matters because a UCell
# score assigns every nucleus to a pole whether or not zonation exists - the
# score alone cannot tell you. The diagnostic is whether the pericentral and
# periportal marker modules are ANTI-CORRELATED across hepatocytes, as they are
# in adult liver: a nucleus high in one pole should be low in the other. If that
# structure is absent at P14, no zonation assignment there is meaningful.
#
# DEPTH IS THE CONFOUND. P14 nuclei are shallower than adult ones, and marker
# detection falls with depth for purely technical reasons, which would mimic
# absent zonation. The adult cohort is therefore downsampled to the P14 median
# UMI by binomial thinning and all comparisons are made at matched depth; the
# undownsampled adult values are reported alongside so the effect of the
# correction is visible.
#
# Outputs, in p14_sci/zonation_feasibility/:
#   marker_detection.csv     per marker, detection rate in adult (raw and
#                            depth-matched) and at P14
#   module_scores.csv        per nucleus PC and PP UCell scores, both cohorts
#   feasibility_summary.csv  the PC-PP anti-correlation and score spread

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(UCell); library(Matrix); library(dplyr)
})
set.seed(123)

out_dir <- file.path(FCGL_ROOT, "p14_sci/zonation_feasibility")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---- marker panel (as preprocessing_01/02/03) ------------------------------

mk <- read.csv("data/RNA/zonation/current/Zonation_Genes.csv",
               stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
names(mk)[1:2] <- c("gene", "zone")
mk <- mk[mk$zone %in% c("Pericentral", "Periportal"), ]
pc_genes <- mk$gene[mk$zone == "Pericentral"]
pp_genes <- mk$gene[mk$zone == "Periportal"]
cat(sprintf("markers: %d pericentral, %d periportal\n", length(pc_genes), length(pp_genes)))

## ---- hepatocyte counts from both cohorts -----------------------------------

p14 <- readRDS(file.path(FCGL_ROOT, "p14_sci/annotated.rds"))
p14 <- p14[, p14$cell_type == "Hepatocytes"]
c_p14 <- LayerData(p14, assay = "RNA", layer = "counts")
d_p14 <- Matrix::colSums(c_p14)
rm(p14); invisible(gc())
cat(sprintf("P14 hepatocytes: %d nuclei, median UMI %.0f\n", ncol(c_p14), median(d_p14)))

ad <- readRDS(file.path(FCGL_ROOT, "fcg_sci/pcppheps_score.rds"))
c_ad <- LayerData(ad, assay = "RNA", layer = "counts")
d_ad <- Matrix::colSums(c_ad)
rm(ad); invisible(gc())
cat(sprintf("adult hepatocytes: %d nuclei, median UMI %.0f\n", ncol(c_ad), median(d_ad)))

## ---- depth matching --------------------------------------------------------
#
# Binomial thinning of the deeper cohort to the shallower cohort's median UMI.
# Cells already at or below the target are left alone.

target <- median(d_p14)
thin <- function(m, depth, target) {
  keep_p <- pmin(1, target / pmax(depth, 1))
  i <- which(keep_p < 1)
  if (!length(i)) return(m)
  m <- as(m, "TsparseMatrix")
  pcell <- rep(1, ncol(m)); pcell[i] <- keep_p[i]
  m@x <- as.numeric(stats::rbinom(length(m@x), size = as.integer(m@x), prob = pcell[m@j + 1L]))
  as(Matrix::drop0(m), "CsparseMatrix")
}
c_ad_ds <- thin(c_ad, d_ad, target)
cat(sprintf("adult downsampled to median UMI %.0f (target %.0f)\n",
            median(Matrix::colSums(c_ad_ds)), target))

## ---- marker detection ------------------------------------------------------

det <- function(m, genes) {
  g <- intersect(genes, rownames(m))
  setNames(Matrix::rowMeans(m[g, , drop = FALSE] > 0), g)
}
tab <- rbind(
  data.frame(gene = names(det(c_ad, c(pc_genes, pp_genes))),
             detection = unname(det(c_ad, c(pc_genes, pp_genes))), cohort = "adult (raw)"),
  data.frame(gene = names(det(c_ad_ds, c(pc_genes, pp_genes))),
             detection = unname(det(c_ad_ds, c(pc_genes, pp_genes))), cohort = "adult (depth-matched)"),
  data.frame(gene = names(det(c_p14, c(pc_genes, pp_genes))),
             detection = unname(det(c_p14, c(pc_genes, pp_genes))), cohort = "P14")
)
tab$zone <- mk$zone[match(tab$gene, mk$gene)]
write.csv(tab, file.path(out_dir, "marker_detection.csv"), row.names = FALSE)
print(tab %>% group_by(cohort, zone) %>%
        summarise(median_detection = round(median(detection), 3), .groups = "drop"))

## ---- PC and PP module scores ----------------------------------------------
#
# Scored SEPARATELY rather than as one PC-minus-PP score: the separate scores
# are what allow the anti-correlation to be measured, and a difference score
# would build the expected structure in by construction.

score_modules <- function(m, label) {
  s <- ScoreSignatures_UCell(m, features = list(PC = pc_genes, PP = pp_genes), ncores = 1)
  data.frame(cohort = label, PC = s[, "PC_UCell"], PP = s[, "PP_UCell"],
             stringsAsFactors = FALSE)
}
sc <- rbind(score_modules(c_ad_ds, "adult (depth-matched)"), score_modules(c_p14, "P14"))
write.csv(sc, gzfile(file.path(out_dir, "module_scores.csv.gz")), row.names = FALSE)

summ <- sc %>%
  group_by(cohort) %>%
  summarise(n_nuclei = n(),
            # the diagnostic: in zonated tissue a nucleus high in one pole is
            # low in the other, so this should be clearly negative
            pc_pp_correlation = round(cor(PC, PP, method = "spearman"), 3),
            sd_pc_minus_pp = round(sd(PC - PP), 4),
            median_PC = round(median(PC), 4), median_PP = round(median(PP), 4),
            .groups = "drop")
print(as.data.frame(summ))
write.csv(summ, file.path(out_dir, "feasibility_summary.csv"), row.names = FALSE)

cat("\nHow to read this. pc_pp_correlation is the diagnostic: clearly negative\n")
cat("in adult liver, where the two poles are mutually exclusive. If P14 is near\n")
cat("zero at matched depth, the landmark panel is not yet zonal there and no\n")
cat("zonation assignment at P14 - including any sex comparison - is meaningful.\n")
cat("A negative P14 value would mean zonation IS detectable, and the sex\n")
cat("question would then need more animals, not this cohort.\n")
