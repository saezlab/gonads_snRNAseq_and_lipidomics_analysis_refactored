# Sex-differential chromatin accessibility in an independent liver multiome, on a common
# peak space, as the substrate for an expression-independent test of our TF-activity layer.
#
# Question: our transcription-factor layer (Figure 3 and the zonal networks of Figure 5) is
# inferred from expression alone, by decoupleR ULM over a literature prior. A reader may
# object that it reports the prior rather than the data. The ATAC half of an independent
# multiome lets the same question be asked of chromatin: if a factor is more active in one
# sex, the regions it works through should be more accessible in that sex. This script
# produces the chromatin side of that test; scripts/reports/ncb_atac_tf_activity_validation.R
# turns it into TF activities and compares them with ours.
#
# External cohort: Sarker et al., "A sex-resolved single-cell multi-omic atlas of mouse liver
# ageing", Nat Cell Biol (2026), doi:10.1038/s41556-026-02138-w, CC BY 4.0. GEO GSE328206.
# Only the YOUNG group is used - 3 months, n = 4 per sex, C57BL/6JN, one batch - to match our
# 12-week cohorts, exactly as in scripts/reports/ncb_young_multiome_crossval.R. The ageing arm
# is out of scope (James, 21 Dec 2026).
#
# THE LIMIT THAT MATTERS, and it is the same one as for the RNA arm: their mice are gonadally
# intact, so their male-versus-female contrast mixes gonadal and chromosomal sex. In wild-type
# mice the two coincide, which is why the comparison with our gonadal contrast is legitimate
# at all; but nothing computed here can be cited as support for the gonadal attribution, which
# only the FCG design separates.
#
# What is done:
#   1. Hepatocyte nuclei and their zone are re-derived by the procedure of
#      ncb_young_multiome_crossval.R, unchanged and with the same seed, and the per-sample
#      zone counts are checked against the tracked result of that script. Nothing is re-tuned.
#   2. The peak sets differ between libraries - CellRanger called peaks per library, and two
#      libraries share only 68 peak names out of ~130,000 - so a common feature space is built
#      first: GenomicRanges::reduce() over the union of all eight peak sets. Reduce, rather
#      than a fixed-width recentring, because every called peak then lies wholly inside
#      exactly one consensus region, so counts are redistributed without loss and without a
#      width choice that would have to be defended.
#   3. Peak counts are pseudobulked per sample and zone over those same hepatocyte nuclei
#      (16 profiles), one library at a time to keep memory bounded.
#   4. limma-voom male-versus-female contrasts on accessibility, mirroring the RNA design of
#      the crossval script: overall with zone in the model, and within each zone.
#   5. Each consensus peak is annotated with width and GC content (mm10), because motif-
#      containing peaks differ systematically in both and the downstream motif test has to
#      adjust for it.
#
# Usage: Rscript scripts/reports/ncb_multiome_atac_sex_contrast.R [h5_dir] [output_dir]

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(UCell); library(limma); library(edgeR)
  library(GenomicRanges); library(Rsamtools); library(Biostrings)
})
set.seed(123)

args <- commandArgs(trailingOnly = TRUE)
h5_dir <- if (length(args) >= 1) args[[1]] else "../misc/data/ncb_liver_multiome"
out_dir <- if (length(args) >= 2) args[[2]] else
  "results/current/05_sex_polarised_zonation_gene_lipid_interactions/external_validation/ncb_liver_multiome"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MIN_GENES <- 200          # as in ncb_young_multiome_crossval.R
MAX_PCT_MT <- 5
CLUSTER_RES <- 0.5
MIN_CELLS_PER_ZONE <- 10
GENOME_FA <- Sys.getenv("NCB_MM10_FASTA", unset = "/omics/odcf/reference_data/legacy/ngs_share/assemblies/mm10/sequence/mm10_UCSC/mm10_1-19_X_Y_M.fa")
RNA_REF <- paste0("results/current/04_pericentral_and_periportal_hepatocyte_bias/",
                  "external_validation/ncb_young_multiome/zone_counts_per_sample.csv")

samples <- data.frame(
  gsm = c("GSM9674958", "GSM9674959", "GSM9674960", "GSM9674961",
          "GSM9674962", "GSM9674963", "GSM9674964", "GSM9674965"),
  label = c("YM1", "YM2", "YM3", "YM4", "YF1", "YF2", "YF3", "YF4"),
  sex = c(rep("male", 4), rep("female", 4)), stringsAsFactors = FALSE)
samples$file <- file.path(h5_dir, sprintf("%s_%s_filtered_feature_bc_matrix.h5",
                                          samples$gsm, samples$label))
stopifnot(all(file.exists(samples$file)), file.exists(GENOME_FA), file.exists(RNA_REF))

# --- 1. hepatocyte nuclei and zone, reproduced from the RNA half -----------------------------
message("[1/5] re-deriving hepatocyte nuclei and zones from the RNA half")
mats <- lapply(seq_len(nrow(samples)), function(i) {
  m <- Read10X_h5(samples$file[i])
  gex <- m[["Gene Expression"]]
  colnames(gex) <- paste0(samples$label[i], "_", colnames(gex))
  gex
})
genes <- Reduce(intersect, lapply(mats, rownames))
stopifnot(length(genes) > 15000)
counts <- do.call(cbind, lapply(mats, function(m) m[genes, , drop = FALSE]))
rm(mats); invisible(gc())

meta <- data.frame(row.names = colnames(counts),
  sample = sub("_.*", "", colnames(counts)), stringsAsFactors = FALSE)
meta$sex <- samples$sex[match(meta$sample, samples$label)]
stopifnot(!anyNA(meta$sex))

so <- CreateSeuratObject(counts, meta.data = meta, min.cells = 3, min.features = MIN_GENES)
so[["percent_mt"]] <- PercentageFeatureSet(so, pattern = "^mt-")
so <- subset(so, subset = percent_mt < MAX_PCT_MT)
rm(counts); invisible(gc())

so <- NormalizeData(so, verbose = FALSE)
so <- FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = 30, verbose = FALSE)
so <- FindNeighbors(so, dims = 1:30, verbose = FALSE)
so <- FindClusters(so, resolution = CLUSTER_RES, verbose = FALSE)

celltype_markers <- list(
  hepatocyte = c("Alb", "Ttr", "Apoa1", "Apoa2", "Serpina1a", "Serpina1b", "Trf", "Ahsg"),
  endothelial = c("Stab2", "Kdr", "Aqp1", "Pecam1", "Ptprb"),
  myeloid = c("Ptprc", "Adgre1", "Clec4f", "Csf1r", "Itgam"),
  lymphoid = c("Cd3e", "Skap1", "Ms4a1", "Nkg7", "Themis"),
  stellate = c("Dcn", "Col1a1", "Col3a1", "Rbms3", "Pdgfrb"),
  cholangiocyte = c("Epcam", "Krt19", "Krt7", "Sox9", "Spp1"))
celltype_markers <- lapply(celltype_markers, intersect, rownames(so))
stopifnot(all(lengths(celltype_markers) >= 3))
so <- AddModuleScore_UCell(so, features = celltype_markers, assay = "RNA", name = "_ct", ncores = 1)
ct_cols <- paste0(names(celltype_markers), "_ct")
cluster_means <- t(sapply(split(so[[]][, ct_cols], so$seurat_clusters), colMeans))
cluster_label <- sub("_ct$", "", colnames(cluster_means)[max.col(cluster_means)])
names(cluster_label) <- rownames(cluster_means)
so$cell_type <- unname(cluster_label[as.character(so$seurat_clusters)])

heps <- subset(so, subset = cell_type == "hepatocyte")
rm(so); invisible(gc())
stopifnot(ncol(heps) > 5000)
message("  hepatocyte nuclei: ", ncol(heps))

zon <- read.csv("data/RNA/zonation/current/Zonation_Genes.csv", stringsAsFactors = FALSE)
names(zon)[1:2] <- c("gene", "zone")
pc <- intersect(zon$gene[zon$zone == "Pericentral"], rownames(heps))
pp <- intersect(zon$gene[zon$zone == "Periportal"], rownames(heps))
stopifnot(length(intersect(pc, pp)) == 0)
cm <- GetAssayData(heps, assay = "RNA", layer = "counts")
det <- Matrix::rowMeans(cm[c(pc, pp), , drop = FALSE] > 0)
keep_marker <- det >= 0.05 & det <= 0.95
pc <- intersect(pc, names(det)[keep_marker])
pp <- intersect(pp, names(det)[keep_marker])
stopifnot(length(pc) >= 3, length(pp) >= 3)

genes_detected <- Matrix::colSums(cm > 0)
ucell_max_rank <- max(1000, round(stats::median(genes_detected)))
heps <- AddModuleScore_UCell(heps, features = list(PC = pc, PP = pp), assay = "RNA",
                             maxRank = ucell_max_rank, name = "_UCell", ncores = 1)
n_pc <- Matrix::colSums(cm[pc, , drop = FALSE] > 0)
n_pp <- Matrix::colSums(cm[pp, , drop = FALSE] > 0)
heps$scorable <- n_pc > 0 & n_pp > 0
standardise <- function(x) (x - mean(x)) / sd(x)
heps$PC_z <- standardise(heps$PC_UCell)
heps$PP_z <- standardise(heps$PP_UCell)
heps$zonation_score <- heps$PC_z - heps$PP_z
heps$zonation_score[!heps$scorable] <- NA_real_
heps$zone <- ifelse(is.na(heps$zonation_score), NA_character_,
                    ifelse(heps$zonation_score > 0, "Pericentral", "Periportal"))

zone_tab <- table(heps$sample, heps$zone, useNA = "ifany")
zc <- as.data.frame.matrix(zone_tab)
ref <- read.csv(RNA_REF, row.names = 1, check.names = FALSE)
common <- intersect(rownames(zc), rownames(ref))
cmp <- data.frame(sample = common,
  pericentral_now = zc[common, "Pericentral"], pericentral_rna = ref[common, "Pericentral"],
  periportal_now = zc[common, "Periportal"], periportal_rna = ref[common, "Periportal"])
cmp$identical <- cmp$pericentral_now == cmp$pericentral_rna &
                 cmp$periportal_now == cmp$periportal_rna
write.csv(cmp, file.path(out_dir, "zone_assignment_reproduction_check.csv"), row.names = FALSE)
if (!all(cmp$identical)) {
  warning("zone counts differ from the tracked RNA run; see zone_assignment_reproduction_check.csv")
} else message("  zone counts reproduce the tracked RNA run exactly")

assign_tab <- data.frame(barcode = colnames(heps), sample = heps$sample,
                         sex = heps$sex, zone = heps$zone, stringsAsFactors = FALSE)
write.csv(assign_tab, gzfile(file.path(out_dir, "hepatocyte_zone_assignment.csv.gz")),
          row.names = FALSE)
rm(heps, cm); invisible(gc())

# --- 2. a common peak space ------------------------------------------------------------------
message("[2/5] building the consensus peak space")
peak_names <- lapply(samples$file, function(f) {
  h <- hdf5r::H5File$new(f, mode = "r")
  on.exit(h$close_all())
  ft <- h[["matrix/features/feature_type"]][]
  h[["matrix/features/name"]][][ft == "Peaks"]
})
names(peak_names) <- samples$label
per_sample_peaks <- vapply(peak_names, length, integer(1))
all_gr <- GRanges(unique(unlist(peak_names, use.names = FALSE)))
consensus <- reduce(sort(all_gr))
consensus <- consensus[as.character(seqnames(consensus)) %in% paste0("chr", c(1:19, "X", "Y"))]
consensus$peak_id <- sprintf("%s:%d-%d", seqnames(consensus), start(consensus), end(consensus))
message("  per-library peaks: ", paste(per_sample_peaks, collapse = ", "))
message("  consensus regions: ", length(consensus))

# --- 3. pseudobulk accessibility, one library at a time --------------------------------------
message("[3/5] pseudobulking peak counts per sample and zone")
zone_of <- setNames(assign_tab$zone, assign_tab$barcode)
profiles <- list()
for (i in seq_len(nrow(samples))) {
  lab <- samples$label[i]
  m <- Read10X_h5(samples$file[i])[["Peaks"]]
  colnames(m) <- paste0(lab, "_", colnames(m))
  keep <- colnames(m) %in% names(zone_of)[!is.na(zone_of)]
  m <- m[, keep, drop = FALSE]
  z <- factor(zone_of[colnames(m)], levels = c("Pericentral", "Periportal"))
  gr <- GRanges(rownames(m))
  ov <- findOverlaps(gr, consensus, select = "first")
  ok <- !is.na(ov)
  m <- m[ok, , drop = FALSE]; ov <- ov[ok]
  R <- sparseMatrix(i = ov, j = seq_len(nrow(m)), x = 1,
                    dims = c(length(consensus), nrow(m)))
  C <- sparseMatrix(i = seq_along(z), j = as.integer(z), x = 1,
                    dims = c(length(z), nlevels(z)))
  pbi <- as.matrix(R %*% (m %*% C))
  colnames(pbi) <- paste(lab, levels(z), sep = "__")
  profiles[[lab]] <- pbi
  message("  ", lab, ": ", ncol(m), " nuclei, ", sum(ok), "/", length(gr), " peaks mapped")
  rm(m, R, C, gr, ov, pbi); invisible(gc())
}
pb <- do.call(cbind, profiles)
rownames(pb) <- consensus$peak_id
rm(profiles); invisible(gc())

pb_meta <- data.frame(profile = colnames(pb),
  sample = sub("__.*", "", colnames(pb)), zone = sub(".*__", "", colnames(pb)),
  stringsAsFactors = FALSE)
pb_meta$sex <- factor(samples$sex[match(pb_meta$sample, samples$label)],
                      levels = c("female", "male"))
pb_meta$zone <- factor(pb_meta$zone, levels = c("Periportal", "Pericentral"))
pb_meta$n_nuclei <- as.integer(table(paste(assign_tab$sample, assign_tab$zone, sep = "__"))[
  pb_meta$profile])
stopifnot(!anyNA(pb_meta$sex), nrow(pb_meta) == 16,
          all(pb_meta$n_nuclei >= MIN_CELLS_PER_ZONE))
write.csv(pb_meta, file.path(out_dir, "atac_pseudobulk_roster.csv"), row.names = FALSE)

# --- 4. sex contrasts on accessibility --------------------------------------------------------
message("[4/5] limma-voom sex contrasts on accessibility")
fit_contrast <- function(cols, design_fun, coef) {
  y <- DGEList(pb[, cols, drop = FALSE])
  y <- calcNormFactors(y[filterByExpr(y), , keep.lib.sizes = FALSE])
  d <- design_fun(pb_meta[cols, , drop = FALSE])
  f <- eBayes(lmFit(voom(y, d, adaptive.span = FALSE), d))
  topTable(f, coef = coef, number = Inf, sort.by = "none")
}
res_overall <- fit_contrast(seq_len(ncol(pb)),
  function(m) model.matrix(~ zone + sex, data = m), "sexmale")
res_pc <- fit_contrast(which(pb_meta$zone == "Pericentral"),
  function(m) model.matrix(~ sex, data = m), "sexmale")
res_pp <- fit_contrast(which(pb_meta$zone == "Periportal"),
  function(m) model.matrix(~ sex, data = m), "sexmale")

# --- 5. peak annotation: width and GC ---------------------------------------------------------
message("[5/5] annotating consensus peaks with width and GC")
fa <- FaFile(GENOME_FA)
if (!file.exists(paste0(GENOME_FA, ".fai"))) stop("no .fai beside the genome fasta")
open(fa)
seqs <- getSeq(fa, consensus)
close(fa)
af <- alphabetFrequency(seqs, baseOnly = TRUE)
gc <- (af[, "G"] + af[, "C"]) / pmax(1, rowSums(af[, c("A", "C", "G", "T")]))
peak_ann <- data.frame(peak_id = consensus$peak_id,
  chr = as.character(seqnames(consensus)), start = start(consensus), end = end(consensus),
  width = width(consensus), gc = as.numeric(gc), stringsAsFactors = FALSE)
write.csv(peak_ann, gzfile(file.path(out_dir, "consensus_peaks.csv.gz")), row.names = FALSE)
# The sequences themselves are not saved: 46 MB of mm10 that the coordinates above regenerate in
# under a minute. ncb_atac_tf_activity_validation.R re-reads them from the genome.

for (nm in c("overall", "pc", "pp")) {
  r <- get(paste0("res_", nm)); r$peak_id <- rownames(r)
  write.csv(r[, c("peak_id", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")],
    gzfile(file.path(out_dir, sprintf("atac_sex_contrast_%s.csv.gz", nm))), row.names = FALSE)
}

sig <- function(r) c(n = nrow(r), fdr05 = sum(r$adj.P.Val < 0.05),
                     male = sum(r$adj.P.Val < 0.05 & r$logFC > 0),
                     female = sum(r$adj.P.Val < 0.05 & r$logFC < 0))
tested <- rbind(overall = sig(res_overall), pericentral = sig(res_pc), periportal = sig(res_pp))
write.csv(data.frame(contrast = rownames(tested), tested),
          file.path(out_dir, "atac_sex_contrast_summary.csv"), row.names = FALSE)
print(tested)

writeLines(c(
  "# Sex-differential chromatin accessibility in the Sarker et al. 2026 young liver multiome",
  "",
  "Produced by `scripts/reports/ncb_multiome_atac_sex_contrast.R`.",
  "External data: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0,",
  "GEO GSE328206, the eight 3-month multiome libraries (four per sex). The ATAC half of these",
  "libraries had not been used before; the RNA arm is in",
  "`04_pericentral_and_periportal_hepatocyte_bias/external_validation/ncb_young_multiome/`.",
  "",
  "## Common feature space",
  sprintf("CellRanger called peaks per library (%s), and the sets barely overlap by name, so a",
          paste(per_sample_peaks, collapse = ", ")),
  sprintf("common space was built as GenomicRanges::reduce() over the union of all eight: %d",
          length(consensus)),
  "consensus regions on chr1-19, X and Y. Every called peak then lies wholly inside exactly one",
  "consensus region, so counts are redistributed without loss and without choosing a width.",
  "",
  "## Pseudobulk and contrasts",
  "The same hepatocyte nuclei and the same zone assignment as the RNA arm (re-derived with the",
  "unchanged procedure and seed of `ncb_young_multiome_crossval.R`; per-sample zone counts",
  "checked in `zone_assignment_reproduction_check.csv`). 16 profiles, 8 per zone. limma-voom,",
  "male versus female, overall with zone in the model and within each zone.",
  "",
  sprintf("Peaks tested and significant at FDR < 0.05: overall %d of %d (%d male, %d female);",
          tested["overall", "fdr05"], tested["overall", "n"],
          tested["overall", "male"], tested["overall", "female"]),
  sprintf("pericentral %d of %d; periportal %d of %d.",
          tested["pericentral", "fdr05"], tested["pericentral", "n"],
          tested["periportal", "fdr05"], tested["periportal", "n"]),
  "",
  "## The limit that matters",
  "Their mice are gonadally intact, so this male-versus-female contrast mixes gonadal and",
  "chromosomal sex. In wild-type mice the two coincide, which is what makes the comparison with",
  "our gonadal contrast meaningful; but nothing here supports the gonadal attribution, which",
  "only the FCG design separates.",
  "",
  "## Files",
  "`consensus_peaks.csv.gz` (peak_id, coordinates, width, GC),",
  "`atac_sex_contrast_{overall,pc,pp}.csv.gz`, `atac_sex_contrast_summary.csv`,",
  "`atac_pseudobulk_roster.csv`, `hepatocyte_zone_assignment.csv.gz`,",
  "`zone_assignment_reproduction_check.csv`."
), file.path(out_dir, "README_atac_sex_contrast.md"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_atac_sex_contrast.txt"))
message("Wrote ", out_dir)
