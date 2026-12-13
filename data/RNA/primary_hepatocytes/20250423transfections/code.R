library(DESeq2)
library(edgeR)
library(ggplot2)
library(umap)
library(tidyverse)
library(ggpubr)
library(dplyr)


# Set wd
setwd("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcgl_primary_heps_rnaseq/20250423transfections")





# Import manually generated plot dataframe
data <- read.delim("rnai_kd_efficiency_raw_data.tsv")

# Long format
data_long <- data %>%
  pivot_longer(everything(), names_to = "group", values_to = "expression") %>%
  separate(group, into = c("gene", "treatment"), sep = "\\.") %>%
  mutate(treatment = factor(treatment, levels = c("Ctrl", "KD"))) %>%
  group_by(gene) %>%
  mutate(norm_expression = pmin(expression / max(expression, na.rm = TRUE), 1)) %>%
  ungroup()

genes <- unique(data_long$gene)

comparisons <- list(c("Ctrl", "KD"))  # groups to compare

plots <- setNames(
  lapply(genes, function(g) {
    ggplot(filter(data_long, gene == g),
           aes(x = treatment, y = norm_expression)) +
      geom_boxplot(fill = "#1c75bc", alpha = 0.7, width = 0.6, outlier.shape = NA) +
      geom_jitter(width = 0.1, size = 1.8) +
      theme_minimal() +
      labs(title = NULL, x = NULL, y = "Gene expression (normalized to max = 1)") +
      scale_y_continuous(limits = c(0, 1.1),breaks = c(0, 0.5, 1)) +
      stat_compare_means(
        method = "wilcox.test",
        comparisons = comparisons,
        label = "p.format",
        bracket.size = 0.3,
        tip.length = 0,
        hide.ns = TRUE
      )
  }),
  genes
)

for (g in genes) {
  ggsave(paste0("expression_", g, "_normalized.pdf"),
         plot = plots[[g]], width = 2, height = 4, dpi = 300)
}

