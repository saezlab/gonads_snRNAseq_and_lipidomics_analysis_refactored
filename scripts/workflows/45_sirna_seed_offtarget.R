#!/usr/bin/env Rscript
# Workflow 45 - siRNA seed-match test of the arm-specific knockdown response.
#
# Reviewer 2 point 5 asks whether the lipid shifts after a CYP knockdown are
# direct or indirect. The discriminator is the siRNA guide seed: Silencer Select
# duplexes silence off-targets the way a microRNA does, through guide positions
# 2-8 pairing with a 3'UTR. If an arm's down-regulated arm-specific genes carry
# that duplex's seed match, they are off-targets of the chemistry; if they do
# not, they are downstream of losing the intended target.
#
# PLAN AND DECISION RULE, FIXED BEFORE ANY RESULT WAS PRINTED
#   Guide           = antisense strand; seed = guide positions 2-8.
#   7mer-m8 site    = reverse complement of the seed (DNA). 8mer = site + "A".
#   Seed-matched    = any GENCODE 3'UTR of that gene contains the 7mer-m8 site.
#   Arm-specific    = BH FDR < 0.05 and |log2FC - shared| > 1, where shared is
#                     the mean log2FC over the five April arms. Down = below shared.
#   1 PRIMARY       Fisher exact, one-sided for enrichment, (arm-specific-down)
#                   x (seed-matched), over tested genes with a 3'UTR. BH over arms.
#   2 LENGTH        3'UTR length is the obvious confounder. Logistic regression of
#                   seed-match on arm-specific-down with log10(max 3'UTR length).
#   3 CONTINUOUS    Wilcoxon rank-sum of the residual log2FC, matched vs not,
#                   over every tested gene. No threshold.
#   4 SPECIFICITY   Every arm's gene list scored against all eleven duplex seeds;
#                   the arm's own seed must stand out from the other ten.
#   DECISION        An arm is called seed-driven if its own-seed Fisher q < 0.05
#                   AND its own seed gives a higher odds ratio than at least 9 of
#                   the other 10 duplex seeds on the same gene list.
#
# The duplexes are tracked at data/RNA/primary_hepatocytes/sirna_duplexes.csv.
# James confirmed on 19 December 2026 that the April 2025 round reused the same
# Silencer Select duplexes as the March rounds for the five shared targets.
#
# The GENCODE vM34 protein-coding transcript FASTA (the release the bulk RNA-seq
# was quantified against) is a public download and is not tracked. The derived
# per-gene seed-match matrix IS tracked, so every statistic below is reproducible
# from the repository alone; --gencode only has to be given to rebuild it.
#
#   Rscript scripts/workflows/45_sirna_seed_offtarget.R \
#     [--gencode=<gencode.vM34.pc_transcripts.fa.gz>] [--output=<dir>]

suppressPackageStartupMessages(library(Biostrings))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NA_character_) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT <- opt("output", "results/revision_controls/sirna_seed_offtarget")
GENCODE <- opt("gencode")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

P_DUP <- "data/RNA/primary_hepatocytes/sirna_duplexes.csv"
P_CLS <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                   "knockdown_shared_response/FigureS17A_classifications.csv.gz")
P_MAT <- file.path(OUT, "seed_match_matrix.csv")
# A run into another --output reads the tracked matrix; --gencode builds a new one there.
P_MAT_TRACKED <- "results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv"
if (!file.exists(P_MAT) && is.na(GENCODE) && file.exists(P_MAT_TRACKED)) stopifnot(file.copy(P_MAT_TRACKED, P_MAT))
APRIL <- c("Cyp2b9", "Cyp2c38", "Cyp2d9", "Sult3a1", "Mtmr11")

stopifnot(file.exists(P_DUP), file.exists(P_CLS))
dup <- utils::read.csv(P_DUP, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(dup$gene_symbol), nrow(dup) == 11L)

# ---------------------------------------------------- seeds from the duplexes
seed_site <- function(antisense) {
  guide <- DNAString(gsub("U", "T", antisense))
  as.character(reverseComplement(subseq(guide, 2L, 8L)))
}
dup$seed_guide_2_8 <- substr(gsub("T", "U", dup$antisense_5to3), 2L, 8L)
dup$site_7mer_m8 <- vapply(dup$antisense_5to3, seed_site, "")
dup$site_8mer <- paste0(dup$site_7mer_m8, "A")
# Self-check: the 7mer-m8 site must occur in the duplex's own sense strand.
sense_dna <- gsub("U", "T", dup$sense_5to3)
stopifnot(mapply(grepl, dup$site_7mer_m8, sense_dna, fixed = TRUE))
message("All ", nrow(dup), " duplexes self-validate (site present in own sense strand).")

# ------------------------------------------------- 3'UTRs and the match matrix
if (!file.exists(P_MAT)) {
  if (is.na(GENCODE) || !file.exists(GENCODE))
    stop("Need --gencode=<gencode.vM34.pc_transcripts.fa.gz> to build ", P_MAT)
  fa <- readDNAStringSet(GENCODE)
  f <- strsplit(names(fa), "|", fixed = TRUE)
  sym <- vapply(f, `[`, "", 6L)
  u3 <- vapply(f, function(x) { h <- grep("^UTR3:", x, value = TRUE)
                                if (length(h)) h[[1L]] else NA_character_ }, "")
  keep <- !is.na(u3)
  rng <- do.call(rbind, lapply(strsplit(sub("^UTR3:", "", u3[keep]), "-"), as.integer))
  utr <- subseq(fa[keep], rng[, 1L], rng[, 2L])
  sym <- sym[keep]
  ok <- width(utr) >= 10L
  utr <- utr[ok]; sym <- sym[ok]
  message(length(unique(sym)), " genes with a 3'UTR of at least 10 nt")
  hits <- vapply(dup$site_7mer_m8, function(s) vcountPattern(s, utr) > 0L, logical(length(utr)))
  agg <- function(v) tapply(v, sym, any)
  mat <- as.data.frame(lapply(seq_len(ncol(hits)), function(i) as.logical(agg(hits[, i]))))
  names(mat) <- dup$gene_symbol
  mat$gene <- names(agg(hits[, 1L]))
  mat$max_utr3_len <- as.integer(tapply(width(utr), sym, max))
  mat <- mat[c("gene", "max_utr3_len", dup$gene_symbol)]
  utils::write.csv(mat, P_MAT, row.names = FALSE)
  message("wrote ", P_MAT)
}
mat <- utils::read.csv(P_MAT, stringsAsFactors = FALSE)
rownames(mat) <- mat$gene

# ------------------------------------------------- the April arm-specific sets
cls <- utils::read.csv(gzfile(P_CLS), stringsAsFactors = FALSE)
cls <- cls[cls$contrast %in% APRIL, ]
wide <- function(col) {
  m <- tapply(cls[[col]], list(cls$gene_name, cls$contrast), identity)
  m[, APRIL, drop = FALSE]
}
lfc <- wide("logFC"); fdr <- wide("adj.P.Val")
stopifnot(!anyNA(lfc), !anyNA(fdr))
shared <- rowMeans(lfc)
resid <- lfc - shared
genes <- intersect(rownames(lfc), mat$gene)
message(nrow(lfc), " genes tested; ", length(genes), " have an annotated 3'UTR")
L <- log10(mat[genes, "max_utr3_len"])

rows <- list(); cross <- list()
for (kd in APRIL) {
  down <- fdr[genes, kd] < .05 & resid[genes, kd] < -1
  ors <- vapply(dup$gene_symbol, function(k) {
    h <- mat[genes, k]
    stats::fisher.test(table(factor(down, c(FALSE, TRUE)), factor(h, c(FALSE, TRUE))),
                       alternative = "greater")$estimate
  }, 0)
  own <- stats::fisher.test(table(factor(down, c(FALSE, TRUE)),
                                  factor(mat[genes, kd], c(FALSE, TRUE))), alternative = "greater")
  fit <- stats::glm(mat[genes, kd] ~ down + L, family = stats::binomial())
  cs <- summary(fit)$coefficients["downTRUE", ]
  h <- mat[genes, kd]
  w <- stats::wilcox.test(resid[genes, kd][h], resid[genes, kd][!h], alternative = "less")
  rows[[kd]] <- data.frame(arm = kd, site = dup$site_7mer_m8[match(kd, dup$gene_symbol)],
    n_down = sum(down), n_down_seed_matched = sum(down & h),
    rate_in_down = mean(h[down]), rate_background = mean(h),
    odds_ratio = unname(own$estimate), ci_low = own$conf.int[1L], p_fisher = own$p.value,
    own_seed_beats = sum(ors[dup$gene_symbol != kd] < ors[[kd]]), other_seeds = nrow(dup) - 1L,
    adjusted_odds_ratio = exp(cs[["Estimate"]]), p_length_adjusted = cs[["Pr(>|z|)"]] / 2,
    median_resid_matched = stats::median(resid[genes, kd][h]),
    median_resid_unmatched = stats::median(resid[genes, kd][!h]),
    p_wilcoxon = w$p.value, stringsAsFactors = FALSE)
  cross[[kd]] <- data.frame(gene_list = kd, duplex = dup$gene_symbol, odds_ratio = unname(ors))
}
burden <- do.call(rbind, rows)
burden$q_fisher <- stats::p.adjust(burden$p_fisher, "BH")
burden$seed_driven <- burden$q_fisher < .05 & burden$own_seed_beats >= 9L
rownames(burden) <- NULL

named <- data.frame(
  arm = c(rep("Cyp2c38", 7), rep("Cyp2d9", 10)),
  gene = c("Fabp2", "Slc51b", "Hmgcs2", "Akr1c6", "Rdh7", "Cyp2c29", "Cyp2c37",
           "Acsl6", "Acacb", "Lipc", "Etnk2", "Plaat1", "Pdk4", "Hmgcs2", "Cyp4a31", "Cyp2j5", "Cyb5a"),
  stringsAsFactors = FALSE)
named$utr3_len <- mat[named$gene, "max_utr3_len"]
named$seed_matched <- mapply(function(a, g) mat[g, a], named$arm, named$gene)

utils::write.csv(dup, file.path(OUT, "duplex_seeds.csv"), row.names = FALSE)
utils::write.csv(burden, file.path(OUT, "seed_enrichment.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, cross), file.path(OUT, "cross_seed_odds_ratios.csv"), row.names = FALSE)
utils::write.csv(named, file.path(OUT, "genes_quoted_in_the_letter.csv"), row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))

cat("\n=== seed enrichment among arm-specific down genes ===\n")
print(burden[c("arm", "site", "n_down", "n_down_seed_matched", "rate_in_down", "rate_background",
               "odds_ratio", "q_fisher", "own_seed_beats", "adjusted_odds_ratio",
               "p_length_adjusted", "seed_driven")], row.names = FALSE, digits = 3)
cat("\n=== genes quoted in the reviewer letter ===\n")
print(named, row.names = FALSE)
