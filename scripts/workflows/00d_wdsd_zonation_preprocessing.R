################################################################################
# Workflow 00D: CF453 Western-diet hepatocyte zonation preprocessing
################################################################################
#
# Attaches the scANVI labels to the imported CF453 object, extracts hepatocytes, assigns zones with the UCell score and builds the animal (cf453_id) x zone pseudobulks. The labels come from the scVI/scANVI steps in scripts/core/cf453_scanvi_labels/ (see "Upstream" below).
#
# Named outputs (written under the cohort's own directory):
#   - wdsd_heps_zonation_score.rds
#   - wdsd_zonation_pseudobulks_score.rds
#   - zonation_score_marker_detection.csv
#   - zonation_score_per_nucleus.csv.gz
#
# Upstream. Jusung Lee's scripts in scripts/core/cf453_scanvi_labels/ take the
# STARsolo counts of the two sequencing runs to the per-nucleus labels in
# cell_metadata.csv (added 2026-12-15, code unchanged):
#   00  count, gene and mitochondrial-percentage filters per sample
#   01  merge of the runs, mitochondrial gene score filter, Scrublet scores
#   02  first scVI integration and Leiden clustering
#   03  removal of doublet clusters, second scVI integration
#   04  removal of one further doublet cluster, scVI settings compared
#   05  cell types from marker genes, refined with scANVI (cell_type_scanvi)
# Scrublet calls are stored but no step filters on them; doublets are removed as
# whole clusters. Only the nucleus selection and labels come from this route. The
# counts analysed below come from imported.rds.
#
# Provenance. Added to the repository on 2026-12-07. This is the producer of the
# collaborator handoff recorded under `3_cf453_qc/` in
# docs/provenance/james_cohort_inputs_20261204.csv, whose byte sizes and SHA-256
# sums the repository already tracks. Until now the repository held those outputs
# but not the code that generates them.
#
# Runtime status. This script was written for, and run in, the original HPC
# environment: it expects raw alignment output, the cohort metadata workbooks and
# absolute project paths that are not part of this repository, and it is not wired
# into the public replay pipeline. Public reruns continue to start from the shipped
# CSV/RDS inputs. It is published here for transparency of method, not as a
# turnkey entry point, and its code is unmodified from the version that produced
# the manuscript results, apart from the path of the marker list (see below);
# comments were updated on 2026-12-15.
#
# Original filename: preprocessing_03_wdsd_snrnaseq.R
################################################################################

### 3.0 CF453 (Western diet and paired standard diet) hepatocyte zonation ###
#
# What this script does
#   1. Assigns CF453 hepatocytes to pericentral or periportal zones with a
#      UCell score over the full zonation marker panel, and builds the
#      animal (cf453_id) x zone pseudobulks. Writes, in wdsd_sci/:
#        wdsd_heps_zonation_score.rds, wdsd_zonation_pseudobulks_score.rds,
#        zonation_score_marker_detection.csv, zonation_score_per_nucleus.csv.gz
#
# Part 0 below attaches the scANVI labels (cell_metadata.csv) to imported.rds,
# extracts hepatocytes (cell_type_scanvi == "Hep") and writes
# wdsd_sci/wdsd_heps.rds and the per-animal hepatocyte pseudobulks
# wdsd_hep_pseudobulks.rds. The scANVI labels are made by
# scripts/core/cf453_scanvi_labels/05_scanvi_after_initial_celltype_annotation.py.
#
# The original two-gene Cyp2e1/Cyp2f2 zonation assignment, and the comparison
# of it with the score-based assignment, have been removed.
#
# Also reads the marker list data/RNA/zonation/current/Zonation_Genes.csv, the
# copy tracked in this repository, so run this script from the repository root.
# Until 2026-12-24 it read james_misc/gene_lists/Zonation_Genes.csv under
# DO_ROOT; the two files are byte-identical.
#
# Standalone: loads its own packages.

## Part 0: upstream processing ##
#
# Re-running this part overwrites the objects it writes (from the raw data
# onwards). Needs imported.rds and cell_metadata.csv (scANVI labels) in
# wdsd_sci/.

## ---- paths ---------------------------------------------------------------
## Both roots are overridable, so this script runs outside DKFZ unchanged:
##   DO_ROOT=/your/path FCGL_ROOT=/your/path Rscript <this script>
DO_ROOT   <- Sys.getenv("DO_ROOT",   "/omics/odcf/analysis/OE0538_projects/DO-0012")
FCGL_ROOT <- Sys.getenv("FCGL_ROOT", file.path(DO_ROOT, "fcgl_paper/misc/data"))
## ---------------------------------------------------------------------------

library(Seurat)
library(dplyr)
library(tidyr)

set.seed(123)

dir <- file.path(FCGL_ROOT, "wdsd_sci")

## ---- 1. Load and attach scANVI labels --------------------------------------

wdsd <- readRDS(file.path(dir, "imported.rds"))
meta <- read.csv(file.path(dir, "cell_metadata.csv"),
                 row.names = 1, stringsAsFactors = FALSE)

# CSV barcodes are <run>_<experiment>_<sample>_<barcode>; the object has no
# experiment column, so pull the barcode off the CSV and join on sample|barcode
pat <- "[A-Z][0-9]{2}_[A-Z][0-9]{2}_LIG[0-9]+_P[0-9]+-[A-Z][0-9]+$"
bc  <- regmatches(rownames(meta), regexpr(pat, rownames(meta)))
stopifnot(length(bc) == nrow(meta))          # regmatches silently drops non-matches

rownames(meta) <- paste0(meta$sample, "|", bc)
stopifnot(!anyDuplicated(rownames(meta)))

key_obj <- paste0(wdsd$sample_name, "|", colnames(wdsd))

found <- sum(rownames(meta) %in% key_obj)
message(found, " / ", nrow(meta), " annotated cells located in the object")
stopifnot(found > 0.99 * nrow(meta))

# subset to annotated cells first — drops ~2.7M unfiltered droplets
wdsd <- subset(wdsd, cells = colnames(wdsd)[key_obj %in% rownames(meta)])

# re-derive the key on the subset, then transfer
key_obj <- paste0(wdsd$sample_name, "|", colnames(wdsd))
for (col in c("cell_type_scanvi", "diet", "sex", "strain1", "strain2", "batch_key")) {
  wdsd[[col]] <- meta[key_obj, col]
}
stopifnot(!anyNA(wdsd$cell_type_scanvi))

table(wdsd$cell_type_scanvi)
table(wdsd$group, meta[key_obj, "group"])    # object vs CSV group should agree

## ---- 2. Hepatocytes ---------------------------------------------------------

wdsd_heps <- subset(wdsd, cells = colnames(wdsd)[which(wdsd$cell_type_scanvi == "Hep")])
wdsd_heps <- JoinLayers(wdsd_heps, assay = "RNA")
wdsd_heps

# AggregateExpression splits profile names on "_" to rebuild metadata, so
# underscores inside IDs would put the wrong values in the metadata columns.
# Applied here, before anything is saved, so every object written below carries
# the same animal labels as the pseudobulks.
stopifnot(!anyNA(wdsd_heps$cf453_id))
wdsd_heps$cf453_id <- gsub("_", "-", wdsd_heps$cf453_id)

saveRDS(wdsd_heps, file.path(dir, "wdsd_heps.rds"))

## ---- 3. Pseudobulks (one profile per cf453_id) ------------------------------

table(wdsd_heps$cf453_id, wdsd_heps$group)   # each ID should sit in exactly one group

# (a) all hepatocytes, one profile per animal
wdsd_heps_pseudobulks <- AggregateExpression(
  wdsd_heps, assays = "RNA", return.seurat = TRUE,
  group.by = c("cf453_id", "group")
)
wdsd_heps_pseudobulks[[]]                    # confirm cf453_id carried into metadata
saveRDS(wdsd_heps_pseudobulks, file.path(dir, "wdsd_hep_pseudobulks.rds"))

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
# CF453: Western diet and paired standard diet; several sequencing samples can
# share one animal, so cf453_id rather than sample_name is the animal id.
dir           <- file.path(FCGL_ROOT, "wdsd_sci")
id_col        <- "cf453_id"
group_col     <- "group"
new_heps_file <- "wdsd_heps_zonation_score.rds"
new_pb_file   <- "wdsd_zonation_pseudobulks_score.rds"

## ---- cohort-specific: obtain the hepatocytes as `heps_score` ---------------
# this cohort saves no annotated all-cell-type object: hepatocytes are called
# by scANVI and wdsd_heps.rds is the product of that step
heps_score <- readRDS(file.path(dir, "wdsd_heps.rds"))
## ----------------------------------------------------------------------------

stopifnot(all(c(id_col, group_col) %in% colnames(heps_score[[]])))

# AggregateExpression substitutes "_" inside values when it builds profile
# names, so the animal id is normalised here - that way the id held in the
# metadata and the id appearing in the profile name are the same string.
# Idempotent: harmless where the id carries no underscore, or where the
# substitution has already been applied upstream.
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
