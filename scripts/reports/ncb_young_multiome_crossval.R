# Does the hepatocyte sex bias, and its zonal structure, reappear in independent young mice?
#
# External cohort: Sarker et al., "A sex-resolved single-cell multi-omic atlas of mouse liver
# ageing", Nat Cell Biol (2026), doi:10.1038/s41556-026-02138-w, CC BY 4.0. GEO GSE328206.
# Only the YOUNG group is used - 3 months, n = 4 per sex, C57BL/6JN, one batch - because our
# cohorts are 12 weeks (83-87 days). The four older groups are deliberately ignored: ageing is
# out of scope for this paper.
#
# Their mice are gonadally intact, so their male-versus-female contrast mixes gonadal and
# chromosomal sex. It can therefore corroborate the sex bias we report, but says nothing about
# the gonadal/chromosomal split, which only the FCG design separates. Every statement derived
# here must respect that.
#
# Zonation is assigned by exactly the procedure of scripts/workflows/00d_wdsd_zonation_preprocessing.R:
# the tracked zonation marker panel, markers detected in 5-95% of nuclei, a UCell score per pole
# with maxRank taken from the data, standardisation of both poles, and zonation_score = PC_z - PP_z.
# No per-cohort tuning.
#
# Comparison target: TableS10_zonation_all_gene_t_statistics.csv, whose columns give our
# hepatocyte gonadal sex contrast overall (testes_vs_ova) and within each zone
# (centraltestes_vs_centralova, portaltestes_vs_portalova).
#
# Usage: Rscript scripts/reports/ncb_young_multiome_crossval.R [h5_dir] [output_dir]

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(UCell); library(limma); library(edgeR)
})
set.seed(123)

args <- commandArgs(trailingOnly = TRUE)
h5_dir <- if (length(args) >= 1) args[[1]] else "../misc/data/ncb_liver_multiome"
out_dir <- if (length(args) >= 2) args[[2]] else
  "results/current/04_pericentral_and_periportal_hepatocyte_bias/external_validation/ncb_young_multiome"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MIN_GENES <- 200
MAX_PCT_MT <- 5
CLUSTER_RES <- 0.5
MIN_CELLS_PER_ZONE <- 10  # ZONATION_SETTINGS$min_cells_per_zone

samples <- data.frame(
  gsm = c("GSM9674958", "GSM9674959", "GSM9674960", "GSM9674961",
          "GSM9674962", "GSM9674963", "GSM9674964", "GSM9674965"),
  label = c("YM1", "YM2", "YM3", "YM4", "YF1", "YF2", "YF3", "YF4"),
  sex = c(rep("male", 4), rep("female", 4)), stringsAsFactors = FALSE)
samples$file <- file.path(h5_dir, sprintf("%s_%s_filtered_feature_bc_matrix.h5",
                                          samples$gsm, samples$label))
stopifnot(all(file.exists(samples$file)))

# --- load the RNA half of each multiome library --------------------------------------------
message("Reading ", nrow(samples), " multiome matrices")
mats <- lapply(seq_len(nrow(samples)), function(i) {
  m <- Read10X_h5(samples$file[i])
  gex <- if (is.list(m)) m[["Gene Expression"]] else m   # peaks are not used here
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
message("nuclei after QC: ", ncol(so))

so <- NormalizeData(so, verbose = FALSE)
so <- FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = 30, verbose = FALSE)
so <- FindNeighbors(so, dims = 1:30, verbose = FALSE)
so <- FindClusters(so, resolution = CLUSTER_RES, verbose = FALSE)

# --- label clusters by cell type, then keep hepatocytes --------------------------------------
# Canonical liver markers; the hepatocyte panel deliberately excludes zonation markers so that
# cell-type calling cannot bias the zone assignment that follows.
celltype_markers <- list(
  hepatocyte = c("Alb", "Ttr", "Apoa1", "Apoa2", "Serpina1a", "Serpina1b", "Trf", "Ahsg"),
  endothelial = c("Stab2", "Kdr", "Aqp1", "Pecam1", "Ptprb"),
  myeloid = c("Ptprc", "Adgre1", "Clec4f", "Csf1r", "Itgam"),
  lymphoid = c("Cd3e", "Skap1", "Ms4a1", "Nkg7", "Themis"),
  stellate = c("Dcn", "Col1a1", "Col3a1", "Rbms3", "Pdgfrb"),
  cholangiocyte = c("Epcam", "Krt19", "Krt7", "Sox9", "Spp1"))
celltype_markers <- lapply(celltype_markers, intersect, rownames(so))
stopifnot(all(lengths(celltype_markers) >= 3))

so <- AddModuleScore_UCell(so, features = celltype_markers, assay = "RNA",
                           name = "_ct", ncores = 1)
ct_cols <- paste0(names(celltype_markers), "_ct")
cluster_means <- t(sapply(split(so[[]][, ct_cols], so$seurat_clusters), colMeans))
cluster_label <- sub("_ct$", "", colnames(cluster_means)[max.col(cluster_means)])
names(cluster_label) <- rownames(cluster_means)
# unname(): the lookup carries cluster ids as names, and Seurat matches metadata names
# against cell barcodes, so a named vector here is rejected outright.
so$cell_type <- unname(cluster_label[as.character(so$seurat_clusters)])
write.csv(data.frame(cluster = rownames(cluster_means), label = cluster_label, cluster_means),
          file.path(out_dir, "cluster_celltype_scores.csv"), row.names = FALSE)
message("cell types: ", paste(names(table(so$cell_type)), table(so$cell_type),
                              sep = "=", collapse = ", "))

heps <- subset(so, subset = cell_type == "hepatocyte")
stopifnot(ncol(heps) > 5000)
message("hepatocyte nuclei: ", ncol(heps))

# --- zonation, exactly as in workflow 00d ------------------------------------------------------
zon <- read.csv("data/RNA/zonation/current/Zonation_Genes.csv", stringsAsFactors = FALSE)
names(zon)[1:2] <- c("gene", "zone")
pc <- intersect(zon$gene[zon$zone == "Pericentral"], rownames(heps))
pp <- intersect(zon$gene[zon$zone == "Periportal"], rownames(heps))
stopifnot(length(intersect(pc, pp)) == 0)

cm <- GetAssayData(heps, assay = "RNA", layer = "counts")
det <- Matrix::rowMeans(cm[c(pc, pp), , drop = FALSE] > 0)
det_tab <- data.frame(gene = names(det), detection = as.numeric(det),
  zone = ifelse(names(det) %in% pc, "Pericentral", "Periportal"))
det_tab$kept <- det_tab$detection >= 0.05 & det_tab$detection <= 0.95
write.csv(det_tab[order(det_tab$zone, -det_tab$detection), ],
          file.path(out_dir, "zonation_marker_detection.csv"), row.names = FALSE)
pc <- det_tab$gene[det_tab$zone == "Pericentral" & det_tab$kept]
pp <- det_tab$gene[det_tab$zone == "Periportal" & det_tab$kept]
stopifnot(length(pc) >= 3, length(pp) >= 3)
message("markers used - pericentral: ", length(pc), ", periportal: ", length(pp))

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
write.csv(as.data.frame.matrix(zone_tab), file.path(out_dir, "zone_counts_per_sample.csv"))
message("zones: ", paste(names(table(heps$zone)), table(heps$zone), sep = "=", collapse = ", "))

# --- pseudobulk and the sex contrast -------------------------------------------------------------
keep_cell <- !is.na(heps$zone)
pb_key <- paste(heps$sample[keep_cell], heps$zone[keep_cell], sep = "__")
cm_h <- GetAssayData(heps, assay = "RNA", layer = "counts")[, keep_cell, drop = FALSE]
ok <- names(which(table(pb_key) >= MIN_CELLS_PER_ZONE))
sel <- pb_key %in% ok
# Sum counts within each sample-zone profile. rowsum() does not take sparse input, so the
# aggregation is done as a matrix product with a nucleus-by-profile indicator.
grp <- factor(pb_key[sel], levels = sort(ok))
ind <- Matrix::sparseMatrix(i = seq_along(grp), j = as.integer(grp),
                            x = 1, dims = c(length(grp), nlevels(grp)),
                            dimnames = list(NULL, levels(grp)))
pb <- as.matrix(cm_h[, sel, drop = FALSE] %*% ind)
stopifnot(!anyNA(pb), ncol(pb) == nlevels(grp))
pb_meta <- data.frame(profile = colnames(pb),
  sample = sub("__.*", "", colnames(pb)), zone = sub(".*__", "", colnames(pb)),
  stringsAsFactors = FALSE)
pb_meta$sex <- factor(samples$sex[match(pb_meta$sample, samples$label)],
                      levels = c("female", "male"))
pb_meta$zone <- factor(pb_meta$zone, levels = c("Periportal", "Pericentral"))
stopifnot(!anyNA(pb_meta$sex), nrow(pb_meta) >= 12)
write.csv(pb_meta, file.path(out_dir, "pseudobulk_roster.csv"), row.names = FALSE)

fit_contrast <- function(cols, design_fun, coef) {
  y <- DGEList(pb[, cols, drop = FALSE])
  y <- calcNormFactors(y[filterByExpr(y), , keep.lib.sizes = FALSE])
  d <- design_fun(pb_meta[cols, , drop = FALSE])
  f <- eBayes(lmFit(voom(y, d, adaptive.span = FALSE), d))
  topTable(f, coef = coef, number = Inf, sort.by = "none")
}
# Overall: both zones, sex adjusted for zone. Within zone: that zone only.
all_cols <- seq_len(ncol(pb))
res_overall <- fit_contrast(all_cols, function(m) model.matrix(~ zone + sex, data = m), "sexmale")
res_pc <- fit_contrast(which(pb_meta$zone == "Pericentral"),
                       function(m) model.matrix(~ sex, data = m), "sexmale")
res_pp <- fit_contrast(which(pb_meta$zone == "Periportal"),
                       function(m) model.matrix(~ sex, data = m), "sexmale")

# --- agreement with our FCG gonadal contrast ------------------------------------------------------
ours <- read.csv(
  "results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv",
  stringsAsFactors = FALSE)
stopifnot(all(c("gene", "testes_vs_ova", "centraltestes_vs_centralova",
                "portaltestes_vs_portalova") %in% names(ours)))

compare <- function(res, our_col, label) {
  res$gene <- rownames(res)
  m <- merge(res, ours[, c("gene", our_col)], by = "gene")
  m <- m[is.finite(m[[our_col]]), ]
  strong <- m[abs(m[[our_col]]) > 5.4, ]   # the |t| > 5.4 cut used for Figure S6F (old Figure 2J until 28 Dec 2026)
  sig <- m[m$adj.P.Val < 0.05, ]
  agree <- function(d) if (nrow(d)) mean(sign(d$logFC) == sign(d[[our_col]])) else NA_real_
  bt <- if (nrow(strong)) binom.test(sum(sign(strong$logFC) == sign(strong[[our_col]])),
                                     nrow(strong), 0.5) else NULL
  data.frame(comparison = label, n_matched = nrow(m),
    rho_all = cor(m$logFC, m[[our_col]], method = "spearman"),
    n_ours_strong = nrow(strong), agree_ours_strong = agree(strong),
    agree_strong_p = if (is.null(bt)) NA_real_ else bt$p.value,
    n_theirs_sig = nrow(sig), agree_theirs_sig = agree(sig),
    rho_theirs_sig = if (nrow(sig) > 2) cor(sig$logFC, sig[[our_col]], method = "spearman") else NA_real_,
    stringsAsFactors = FALSE)
}
agreement <- rbind(
  compare(res_overall, "testes_vs_ova", "hepatocytes, both zones"),
  compare(res_pc, "centraltestes_vs_centralova", "pericentral"),
  compare(res_pp, "portaltestes_vs_portalova", "periportal"))
print(agreement, row.names = FALSE, digits = 3)

for (nm in c("overall", "pc", "pp")) {
  r <- get(paste0("res_", nm)); r$gene <- rownames(r)
  write.csv(r[order(r$P.Value), c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")],
            file.path(out_dir, sprintf("ncb_young_sex_contrast_%s.csv", nm)), row.names = FALSE)
}
write.csv(agreement, file.path(out_dir, "agreement_with_fcg.csv"), row.names = FALSE)
saveRDS(list(zone_tab = zone_tab, agreement = agreement, pb_meta = pb_meta),
        file.path(out_dir, "summary.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Wrote ", out_dir)
