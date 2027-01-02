#!/usr/bin/env Rscript
# Review sensitivity for Workflow 35: does the Task 1 conclusion survive a
# class-preserving permutation null?
#
# Why this exists. Workflow 35's null permutes lipid labels freely. Lipids of
# the same class are correlated in both the in vivo r vector and the knockdown
# t vector, so a free permutation destroys that structure and can make the null
# narrower than it should be -- which would make the one-sided p values
# anti-conservative. This script repeats the same test with the permutation
# restricted to within lipid class (class = the token before "("), which keeps
# the class structure intact, and reports the two nulls side by side.
#
# Nine of the 26 classes hold a single lipid; those lipids are fixed points
# under the class-preserving permutation, which is the conservative behaviour.
#
# Run from the repository root:
#   Rscript scripts/workflows/35b_cross_scoring_class_preserving_null.R \
#     [--output=results/revision_controls/task01_knockdown_cross_scoring] \
#     [--permutations=10000] [--seed=20261219]
#
# Writes sensitivity_class_preserving_null.csv into --output, beside the
# Workflow 35 results it checks. Changes nothing else.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/task01_knockdown_cross_scoring")
NPERM <- as.integer(opt("permutations", "10000"))
SEED <- as.integer(opt("seed", "20261219"))

KD <- c("cyp2b9", "cyp2c38", "cyp2d9", "mtmr11", "sult3a1")
KD_GENE <- c(cyp2b9 = "Cyp2b9", cyp2c38 = "Cyp2c38", cyp2d9 = "Cyp2d9",
             mtmr11 = "Mtmr11", sult3a1 = "Sult3a1")
DESIGN <- c(Cyp2b9 = "global", Cyp2c38 = "global", Cyp2d9 = "global",
            Mtmr11 = "zonal", Sult3a1 = "zonal")
CONTEXT <- c("Ovaries pericentral" = "ova_central", "Ovaries periportal" = "Ovaries_portal",
             "Testes pericentral" = "testes_central", "Testes periportal" = "testes_portal")
P_ZDIR <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"

t_table <- utils::read.csv("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv",
                           check.names = FALSE)
LIPID <- t_table$ID
Y <- as.matrix(t_table[, KD, drop = FALSE]); rownames(Y) <- LIPID
NL <- nrow(Y)
CLASS <- sub("[(].*$", "", LIPID)
cat(sprintf("%d lipids in %d classes; %d classes hold a single lipid\n",
            NL, length(unique(CLASS)), sum(table(CLASS) == 1L)))

weights_from_sif <- function(sif, genes, value_column) {
  sif <- sif[sif$node1 %in% genes & grepl("[(]", sif$node2), ]
  W <- matrix(0, nrow = length(genes), ncol = NL, dimnames = list(genes, LIPID))
  ig <- match(sif$node1, genes); il <- match(sif$node2, LIPID); keep <- !is.na(il)
  W[cbind(ig[keep], il[keep])] <- sif[[value_column]][keep]
  W
}
t13 <- utils::read.csv("results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv")
gene_context <- stats::setNames(CONTEXT[t13$category], t13$gene)
W_zonal <- matrix(0, nrow = nrow(t13), ncol = NL, dimnames = list(t13$gene, LIPID))
for (ctx in unique(gene_context)) {
  genes <- names(gene_context)[gene_context == ctx]
  W_zonal[genes, ] <- weights_from_sif(
    utils::read.csv(file.path(P_ZDIR, sprintf("cormat_%s_full_SIF.csv", ctx))), genes, "weight")
}
sif_g <- utils::read.csv("results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv")
glob_genes <- sort(unique(sif_g$node1[grepl("[(]", sif_g$node2)]))
W_global <- weights_from_sif(sif_g, glob_genes, "mor")

ulm_scores <- function(W, Y) {
  n <- ncol(W)
  Wc <- W - rowMeans(W); Yc <- Y - rep(colMeans(Y), each = nrow(Y))
  Sxx <- rowSums(Wc * Wc); Syy <- colSums(Yc * Yc); Sxy <- Wc %*% Yc
  beta <- Sxy / Sxx
  rss <- rep(Syy, each = nrow(W)) - beta * Sxy
  beta / sqrt((rss / (n - 2)) / Sxx)
}
double_centre <- function(S) S - rowMeans(S)[row(S)] - colMeans(S)[col(S)] + mean(S)

# Observed residuals, identical to Workflow 35.
R_zonal <- t(double_centre(ulm_scores(W_zonal, Y)))
R_global <- t(double_centre(ulm_scores(W_global, Y)))

by_class <- split(seq_len(NL), CLASS)
perm_free <- function() sample.int(NL)
perm_class <- function() {
  idx <- seq_len(NL)
  for (g in by_class) if (length(g) > 1L) idx[g] <- g[sample.int(length(g))]
  idx
}

run_null <- function(W, arms, nperm, permuter) {
  genes <- names(arms); kds <- unname(arms)
  null <- matrix(NA_real_, nperm, length(genes), dimnames = list(NULL, genes))
  for (i in seq_len(nperm)) {
    Rp <- t(double_centre(ulm_scores(W, Y[permuter(), , drop = FALSE])))
    null[i, ] <- Rp[cbind(match(kds, rownames(Rp)), match(genes, colnames(Rp)))]
  }
  null
}
arms_z <- stats::setNames(names(KD_GENE)[match(names(DESIGN)[DESIGN == "zonal"], KD_GENE)],
                          names(DESIGN)[DESIGN == "zonal"])
arms_g <- stats::setNames(names(KD_GENE)[match(names(DESIGN)[DESIGN == "global"], KD_GENE)],
                          names(DESIGN)[DESIGN == "global"])

set.seed(SEED)
cat(sprintf("Running %d draws per null, two nulls per network\n", NPERM))
nz_free  <- run_null(W_zonal,  arms_z, NPERM, perm_free)
nz_class <- run_null(W_zonal,  arms_z, NPERM, perm_class)
ng_free  <- run_null(W_global, arms_g, NPERM, perm_free)
ng_class <- run_null(W_global, arms_g, NPERM, perm_class)

collect <- function(R_t, arms, nfree, nclass, network) {
  do.call(rbind, lapply(names(arms), function(gene) {
    kd <- arms[[gene]]; obs <- R_t[kd, gene]
    f <- nfree[, gene]; c2 <- nclass[, gene]
    data.frame(network = network, knockdown = KD_GENE[[kd]], own_gene = gene,
      own_residual = obs,
      free_null_sd = stats::sd(f), class_null_sd = stats::sd(c2),
      null_sd_ratio_class_over_free = stats::sd(c2) / stats::sd(f),
      perm_p_free = (sum(f <= obs) + 1) / (length(f) + 1),
      perm_p_class_preserving = (sum(c2 <= obs) + 1) / (length(c2) + 1),
      n_permutations = NPERM, stringsAsFactors = FALSE)
  }))
}
out <- rbind(collect(R_global, arms_g, ng_free, ng_class, "global (Figure 3)"),
             collect(R_zonal,  arms_z, nz_free, nz_class, "zonal (Figure 5)"))
out$BH_q_free <- stats::p.adjust(out$perm_p_free, "BH")
out$BH_q_class_preserving <- stats::p.adjust(out$perm_p_class_preserving, "BH")
out$same_verdict_at_0.05 <- (out$BH_q_free < 0.05) == (out$BH_q_class_preserving < 0.05)
out <- out[order(out$network, out$own_gene), ]

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(out, file.path(OUT, "sensitivity_class_preserving_null.csv"), row.names = FALSE)
print(out, row.names = FALSE, digits = 4)
cat("\nWritten to ", file.path(OUT, "sensitivity_class_preserving_null.csv"), "\n", sep = "")
