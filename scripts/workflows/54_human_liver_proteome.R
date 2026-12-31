#!/usr/bin/env Rscript
# Workflow 54 - the sex bias of the lipid-enzyme panel in the human liver proteome.
#
# GTEx liver proteome of Fang et al. 2026 (130 donors: 89 men, 41 women). Two contrasts:
#   sex  men against women, all donors, adjusted for age decade and ventilator death (Hardy 0)
#   age  women aged 50 and over (28) against under 50 (13), adjusted for ventilator death.
#        GTEx records age by decade and no menopausal status, so 50 stands for menopause.
# The deposited values are rank-normalised per protein: t-statistics are meaningful, fold
# changes are not. Group and enrichment p-values come from shuffling the donor labels within
# strata of the covariates, because co-regulated enzymes are not independent observations.
#
#   Rscript scripts/workflows/54_human_liver_proteome.R [--output=DIR] [--source-data=DIR]
#
# Plan: docs/workflow_plans/54_human_liver_proteome.md
args <- commandArgs(TRUE)
opt <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[1L]) else default
}
setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
SEC <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/"
OUT <- opt("output", "results/revision_controls/human_liver_proteome")
SRC <- opt("source-data", paste0(SEC, "enzyme_panel/source_data"))
B <- 5000L
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SRC, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------- inputs --
DAT <- "data/external/fang_2026/"
m <- utils::read.delim(gzfile(paste0(DAT, "pQTL_Input.Liver_20250215.protein_normalized.tsv.gz")),
                       check.names = FALSE)
Y <- as.matrix(m[, -(1:5)])
rownames(Y) <- m$gene_name
d <- utils::read.csv(paste0(DAT, "liver_proteome_donors.csv"))
stopifnot("the donor table does not match the proteome's columns" = identical(d$sample_id, colnames(Y)),
          "a protein is listed twice" = !anyDuplicated(rownames(Y)),
          "the cohort is no longer 89 men and 41 women" =
            sum(d$sex == "male") == 89L && sum(d$sex == "female") == 41L)
d$male <- as.numeric(d$sex == "male")
d$age <- as.numeric(substr(d$age_decade, 1L, 2L)) / 10
d$vent <- as.numeric(d$hardy_scale %in% 0)
d$post <- as.numeric(d$age >= 5)

grp <- utils::read.csv(paste0(SEC, "enzyme_panel_expanded/source_data/enzyme_sex_bias_by_group.csv"))
tmt <- utils::read.csv(paste0("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/",
                              "pseudobulk/proteomics_differential_results.csv"))
stopifnot("the enzyme panel is no longer 324 genes" = nrow(grp) == 324L)
map <- babelgene::orthologs(grp$gene, species = "mouse", human = FALSE)
map <- map[order(-map$support_n), ]
map <- map[!duplicated(map$human_symbol), c("symbol", "human_symbol", "support_n")]
names(map) <- c("mouse", "human", "ortholog_support")
map$group <- grp$group[match(map$mouse, grp$gene)]
map$mouse_t <- tmt$t[match(map$mouse, tmt$ID)]
groups <- sort(unique(grp$group))

# ------------------------------------------------- one contrast, with shuffles --
# Every protein is fitted on the donors that have it. fit() returns the ordinary t-statistic of
# the contrast for any number of label vectors at once.
contrast <- function(k, covariates, v, strata, shuffles = B) {
  Z <- cbind(1, covariates); y <- Y[, k]; M <- !is.na(y) * 1
  ok <- rowSums(M[, v == 1]) >= 10 & rowSums(M[, v == 0]) >= 10
  ok <- ok & apply(M, 1L, function(r) qr(cbind(Z, v)[r == 1, , drop = FALSE])$rank == ncol(Z) + 1L)
  y <- y[ok, ]; M <- M[ok, ]; y[is.na(y)] <- 0
  K <- seq_len(ncol(Z)); df <- rowSums(M) - ncol(Z) - 1
  A <- aperm(simplify2array(lapply(seq_len(nrow(M)), function(i) solve(crossprod(Z * M[i, ])))),
             c(3L, 1L, 2L))
  zy <- y %*% Z; yy <- rowSums(y^2)
  for (i in K) for (j in K) yy <- yy - zy[, i] * A[, i, j] * zy[, j]
  fit <- function(X) {
    a <- lapply(K, function(j) M %*% (Z[, j] * X)); xx <- M %*% X^2; xy <- y %*% X
    for (i in K) for (j in K) {
      xx <- xx - a[[i]] * A[, i, j] * a[[j]]
      xy <- xy - a[[i]] * (A[, i, j] * zy[, j])
    }
    xx[xx < 1e-6] <- NA                      # a shuffle that leaves the contrast inestimable
    b <- xy / xx; t <- b / sqrt((yy - b * xy) / df / xx)
    t[!is.finite(t)] <- 0
    t
  }
  gene <- rownames(y); panel <- gene %in% map$human
  drawn <- map$human[!is.na(map$mouse_t)]     # measured in both species: the points of old Figure 3H
  S <- sapply(groups, function(g) gene %in% intersect(drawn, map$human[map$group == g])) * 1
  N <- nrow(S); cut <- stats::qt(.975, df)
  # Group score: the univariate linear model of Figure 1J, membership against the whole proteome.
  stat <- function(T) {
    h <- (abs(T) > cut) * 1
    a <- colSums(h[panel, , drop = FALSE]); cc <- colSums(h[!panel, , drop = FALSE])
    r <- stats::cor(T, S)
    cbind(log_odds = log((a + .5) * (sum(!panel) - cc + .5) / ((sum(panel) - a + .5) * (cc + .5))),
          r * sqrt((N - 2) / (1 - r^2)))
  }
  t0 <- fit(matrix(v))[, 1L]; s0 <- stat(matrix(t0))[1L, ]
  p <- rep(NA_real_, length(s0))
  if (shuffles > 0L) {
    set.seed(1)
    X <- replicate(shuffles, {
      x <- v
      for (s in split(seq_along(v), strata, drop = TRUE)) x[s] <- v[s][sample.int(length(s))]
      x
    })
    P <- do.call(rbind, lapply(split(seq_len(shuffles), ceiling(seq_len(shuffles) / 250)),
                               function(b) stat(fit(X[, b]))))
    p <- (1 + colSums(abs(P) >= rep(abs(s0), each = shuffles))) / (shuffles + 1)
  }
  h <- abs(t0) > cut
  f <- stats::fisher.test(table(factor(panel, c(TRUE, FALSE)), factor(h, c(TRUE, FALSE))))
  list(
    t = data.frame(gene = gene, t = t0, p = 2 * stats::pt(-abs(t0), df), n = rowSums(M)),
    enrichment = data.frame(proteins = N, panel_hit = sum(h & panel), panel_total = sum(panel),
      panel_pct = 100 * mean(h[panel]), other_hit = sum(h & !panel), other_total = sum(!panel),
      other_pct = 100 * mean(h[!panel]), odds_ratio = unname(f$estimate), ci_low = f$conf.int[1L],
      ci_high = f$conf.int[2L], fisher_p = f$p.value, label_shuffle_p = p[1L],
      panel_hit_up = sum(h & panel & t0 > 0), panel_hit_down = sum(h & panel & t0 < 0)),
    groups = data.frame(group = groups, n = colSums(S), score = s0[-1L], p = p[-1L],
      q = stats::p.adjust(p[-1L], "BH"), row.names = NULL))
}
all <- rep(TRUE, nrow(d)); women <- d$sex == "female"
sex <- contrast(all, cbind(d$age, d$vent), d$male, interaction(d$post, d$vent))
age <- contrast(women, d$vent[women], d$post[women], d$vent[women])
# Sensitivity: ischaemic time (117 donors with a liver sample), and 60 and over against under 50.
isc <- !is.na(d$liver_ischaemic_min); old <- women & (d$age < 5 | d$age >= 6)
sens <- list(sex_ischaemia = contrast(isc, cbind(d$age, d$vent, d$liver_ischaemic_min / 1000)[isc, ],
                                      d$male[isc], NULL, 0L),
             women_60_vs_50 = contrast(old, d$vent[old], d$post[old], NULL, 0L))
runs <- c(list(sex = sex, women_50 = age), sens)
enrichment <- do.call(rbind, lapply(names(runs), function(n) cbind(contrast = n, runs[[n]]$enrichment)))
print(enrichment, digits = 3)

# The mouse column: the same score on the committed TMT differential table, nominal p.
drawn <- map[!is.na(map$mouse_t) & map$human %in% sex$t$gene, ]
mouse_score <- sapply(groups, function(g) {
  r <- stats::cor(tmt$t, tmt$ID %in% drawn$mouse[drawn$group == g]); r * sqrt((nrow(tmt) - 2) / (1 - r^2))
})
mouse_p <- 2 * stats::pt(-abs(mouse_score), nrow(tmt) - 2)
tests <- rbind(
  data.frame(contrast = "mouse", group = groups, n = as.integer(table(factor(drawn$group, groups))),
             score = mouse_score, p = mouse_p, q = stats::p.adjust(mouse_p, "BH"), p_from = "linear model"),
  cbind(contrast = "human_sex", sex$groups, p_from = "label shuffle"),
  cbind(contrast = "human_women_age", age$groups, p_from = "label shuffle"))
print(tests, digits = 3, row.names = FALSE)
i <- match(drawn$human, sex$t$gene); j <- match(drawn$human, age$t$gene)
drawn$human_sex_t <- sex$t$t[i]; drawn$human_sex_p <- sex$t$p[i]
drawn$human_women_age_t <- age$t$t[j]; drawn$human_women_age_p <- age$t$p[j]
drawn <- drawn[order(drawn$group, drawn$mouse), ]
cat(sprintf("%d enzymes in both species (%d in the age column); %d share the direction of their sex bias\n",
            nrow(drawn), sum(!is.na(drawn$human_women_age_t)), sum(drawn$mouse_t * drawn$human_sex_t > 0)))

w <- function(x, dir, name) utils::write.csv(x, file.path(dir, name), row.names = FALSE)
w(enrichment, OUT, "enrichment.csv")
full <- merge(sex$t, age$t[c("gene", "t", "p", "n")], by = "gene", all = TRUE, suffixes = c("_sex", "_women_age"))
full$sex_q <- stats::p.adjust(full$p_sex, "BH"); full$in_panel <- full$gene %in% map$human
w(full, OUT, "all_proteins.csv")
w(drawn, SRC, "old_Figure3H_human_proteome_points.csv")
w(tests, SRC, "old_Figure3H_human_proteome_group_tests.csv")
