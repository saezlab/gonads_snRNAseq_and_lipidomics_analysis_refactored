library(DESeq2)
library(edgeR)
library(ggplot2)
library(umap)

# Set wd
setwd("/omics/odcf/analysis/OE0538_projects/DO-0012/primary_heps_rnaseq/20250319transfections")

# Import merged counts matrix
counts <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/primary_heps_rnaseq/20250319transfections/merged_counts_matrix_20250319transfections_with_gene_symbols.csv")
rownames(counts) <- counts[[1]]
counts <- counts[, -1]

# metadata
metadata <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/primary_heps_rnaseq/20250319transfections/metadata.csv")

# Create DGEList object if you want to use edgeR
design <- model.matrix(~ target, data = metadata)
dge <- DGEList(counts = counts, group = metadata$target)

# Create DESeqDataSet object if you want to use DESeq2
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = metadata,
                              design = ~ target)

# Plot expression of gene of interest
plotCounts(dds, gene = "Cyp2d9", intgroup = "target")
