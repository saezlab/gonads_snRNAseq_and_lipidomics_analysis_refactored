#!/usr/bin/env Rscript
# Workflow 57: donor-level test of the human-mouse agreement in hepatocyte sex bias (Figures S6E, S6F
# and S6H, Table S14).
#
# Workflow 19 reports the share of mouse sex-biased genes (|t| > 5.4) that keep their direction in human
# hepatocytes. Genes are co-regulated, so they are not independent observations, and a binomial test
# across genes is far too small. The unit of replication is the donor. Here the sex labels are permuted
# between whole donors, both zones of a donor moving together, the complete Workflow 19 model is refitted
# for every relabelling, and every agreement and correlation is recomputed.
#   age_le50  every one of the choose(13, 4) = 715 ways to call four donors male (exact)
#   age_gt50  a random sample of the choose(22, 11) ways
#   zonation  the positive control: pericentral and periportal swapped at random within a donor
# p, one-sided: share of relabellings at least as high as observed. p, two-sided: share at least as far
# from 50% (agreement) or from zero (correlation). A sampled null adds the observed value to both counts.
#
# Run from the repository root, in parts (an LSF array) and then the summary:
#   Rscript scripts/workflows/57_human_donor_permutation.R --part=1/10 --draws=<dir> [--cores=16]
#   Rscript scripts/workflows/57_human_donor_permutation.R --summarise --draws=<dir> [--output=<dir>]
# Optional, the same in every call: --relabellings=1000 --seed=20270101
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/core/followup_pseudobulk.R")
source("scripts/core/cell_type_counts.R")
source("scripts/reports/cohort_panels_human.R")

HP_INPUT <- "data/external/GSE210077"
HP_OUTPUT <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077"
HP_SAVED <- file.path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables",
  "TableS14_concordance_summary.csv")
HP_SEX <- c("sex_overall", "sex_in_pc", "sex_in_pp", "fcg_gonadal", "fcg_chromosomal")

hp_value <- function(args, key, default) {
  x <- args[startsWith(args, paste0(key, "="))]
  if (length(x)) sub("^[^=]*=", "", x) else default
}

hp_inputs <- function() {
  roster <- cohort_csv("support/human_gse210077_donors.csv")
  input <- ctc_counts_and_metadata(file.path(HP_INPUT, "zone_pseudobulk/counts.csv"))
  meta <- data.frame(group = input$metadata$profile_id, input$metadata[names(input$metadata) != "profile_id"])
  s2 <- "02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv"
  s10 <- "04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv"
  list(bundle = list(counts = input$counts, meta = meta), roster = roster,
    orth = human_reciprocal_pairs(cohort_csv(file.path(HP_INPUT, "human_rahman_orthologs_resolved.csv"))),
    whole = cohort_csv(analysis_current(s2)), zones = cohort_csv(analysis_current(s10)))
}

hp_statistics <- function(bundle, roster, inp, run, donors = NULL) {
  fit <- suppressMessages(human_donor_fit(bundle, roster, run))
  stopifnot("The fit and the plan use different donors" = is.null(donors) || setequal(fit$roster$donor_id, donors))
  s <- human_concordance_summary(human_pair_tables(stats::setNames(list(fit), run), inp$orth, inp$whole, inp$zones))
  data.frame(contrast = s$contrast, n_genes = s$n_mouse_biased, n_same_direction = s$n_same_direction,
    agreement = s$agreement, spearman_rho = s$spearman_rho)
}

# The donors of a run and every relabelling to be fitted, one row each; row 0 is the observed labelling.
hp_plan <- function(inp, n_random, seed) {
  set.seed(seed)
  plan <- lapply(c(age_le50 = "age_le50", age_gt50 = "age_gt50"), function(run) {
    # The profiles human_donor_fit() keeps, without paying for a fit; hp_summarise() checks the two agree.
    m <- human_join_roster(inp$bundle$meta, inp$roster)
    used <- m[m$n_cells >= 20L & (if (run == "age_le50") m$age_upper <= 50 else m$age_lower >= 51), ]
    donors <- sort(unique(used$donor_id))
    male <- inp$roster$sex[match(donors, inp$roster$donor_id)] == "male"
    both <- vapply(donors, function(d) sum(used$donor_id == d) == 2L, logical(1L))
    pick <- if (run == "age_le50") utils::combn(length(donors), sum(male)) else
      replicate(n_random, sort(sample.int(length(donors), sum(male))))
    list(run = run, donors = donors, n_male = sum(male), exact = run == "age_le50", pick = pick,
      swap = if (run == "age_le50") replicate(n_random, stats::runif(length(donors)) < .5 & both))
  })
  stopifnot("The donors of the age groups have changed" = length(plan$age_le50$donors) == 13L &&
    plan$age_le50$n_male == 4L && length(plan$age_gt50$donors) == 22L && plan$age_gt50$n_male == 11L)
  tasks <- rbind(data.frame(test = "sex", run = "age_le50", draw = seq_len(ncol(plan$age_le50$pick))),
    data.frame(test = "sex", run = "age_gt50", draw = seq_len(ncol(plan$age_gt50$pick))),
    data.frame(test = "zonation", run = "age_le50", draw = seq_len(ncol(plan$age_le50$swap))))
  list(groups = plan, tasks = tasks)
}

hp_relabel <- function(inp, group, test, draw) {
  bundle <- inp$bundle; roster <- inp$roster
  if (test == "sex") {
    i <- match(group$donors, roster$donor_id)
    roster$sex[i] <- ifelse(seq_along(group$donors) %in% group$pick[, draw], "male", "female")
    bundle$meta$sex <- roster$sex[match(bundle$meta$donor_id, roster$donor_id)]
  } else {
    z <- bundle$meta$donor_id %in% group$donors[group$swap[, draw]]
    bundle$meta$zonation_type[z] <- ifelse(bundle$meta$zonation_type[z] == "Pericentral", "Periportal", "Pericentral")
  }
  list(bundle = bundle, roster = roster)
}

hp_part <- function(inp, plan, part, n_parts, cores, draws) {
  mine <- plan$tasks[(seq_len(nrow(plan$tasks)) - 1L) %% n_parts == part - 1L, ]
  out <- parallel::mclapply(seq_len(nrow(mine)), function(k) {
    t <- mine[k, ]
    x <- hp_relabel(inp, plan$groups[[t$run]], t$test, t$draw)
    # A swap can leave a zone without a group of three; the fit then stops, and the draw is lost on record.
    s <- tryCatch(hp_statistics(x$bundle, x$roster, inp, t$run), error = function(e) {
      data.frame(contrast = NA_character_, n_genes = NA, n_same_direction = NA, agreement = NA, spearman_rho = NA)
    })
    data.frame(t, s, row.names = NULL)
  }, mc.cores = cores, mc.preschedule = FALSE)
  stopifnot("A relabelling returned no table" = all(vapply(out, is.data.frame, logical(1L))))
  dir.create(draws, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(do.call(rbind, out), file.path(draws, sprintf("part_%03d.csv", part)), row.names = FALSE)
}

hp_p <- function(null, observed, exact, centre = NULL) {
  hit <- if (is.null(centre)) null >= observed - 1e-9 else abs(null - centre) >= abs(observed - centre) - 1e-9
  if (exact) mean(hit) else (1 + sum(hit)) / (1 + length(null))
}

hp_summarise <- function(inp, plan, draws, output) {
  d <- do.call(rbind, lapply(list.files(draws, "^part_[0-9]+\\.csv$", full.names = TRUE), utils::read.csv))
  key <- unique(d[c("test", "run", "draw")])
  stopifnot("Not every relabelling has been fitted" = nrow(key) == nrow(plan$tasks),
    "A relabelling could not be fitted" = !anyNA(d$contrast))
  saved <- utils::read.csv(HP_SAVED)
  rows <- list()
  add <- function(test, run, contrast, statistic, n_genes, observed, null, exact, centre) {
    rows[[length(rows) + 1L]] <<- data.frame(test = test, run = run, contrast = contrast, statistic = statistic,
      n_genes = n_genes, observed = observed, null_mean = mean(null), null_q025 = stats::quantile(null, .025, names = FALSE),
      null_q975 = stats::quantile(null, .975, names = FALSE), p_one_sided = hp_p(null, observed, exact),
      p_two_sided = hp_p(null, observed, exact, centre), relabellings = length(null), exact = exact)
  }
  for (run in names(plan$groups)) {
    o <- hp_statistics(inp$bundle, inp$roster, inp, run, plan$groups[[run]]$donors)
    s <- saved[saved$run == run, ]; m <- match(o$contrast, s$contrast)
    stopifnot("The observed fit no longer reproduces Table S14" = identical(as.integer(o$n_same_direction),
      as.integer(s$n_same_direction[m])) && isTRUE(all.equal(o$spearman_rho, s$spearman_rho[m], tolerance = 1e-8)))
    for (test in unique(plan$tasks$test[plan$tasks$run == run])) {
      exact <- test == "sex" && plan$groups[[run]]$exact
      x <- d[d$test == test & d$run == run, ]
      for (k in if (test == "sex") HP_SEX else "zonation") {
        n <- x[x$contrast == k, ]; ob <- o[o$contrast == k, ]
        # Five chromosomal genes pass |t| > 5.4, too few for a share.
        if (k != "fcg_chromosomal") add(test, run, k, "agreement", ob$n_genes, ob$agreement, n$agreement, exact, .5)
        add(test, run, k, "spearman_rho", NA, ob$spearman_rho, n$spearman_rho, exact, 0)
      }
      if (test == "sex") {
        gap <- function(t, v) {
          g <- t[t$contrast == "fcg_gonadal", ]; k <- t[t$contrast == "fcg_chromosomal", ]
          if (v) g$spearman_rho - k$spearman_rho[match(g$draw, k$draw)] else g$spearman_rho - k$spearman_rho
        }
        add(test, run, "fcg_gonadal minus fcg_chromosomal", "spearman_rho", NA, gap(o, FALSE), gap(x, TRUE), exact, 0)
      }
    }
  }
  out <- do.call(rbind, rows)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(out, file.path(output, "human_donor_permutation_summary.csv"), row.names = FALSE)
  d <- d[(d$test == "sex" & d$contrast %in% HP_SEX) | (d$test == "zonation" & d$contrast == "zonation"), ]
  d <- d[order(d$test, d$run, d$draw, match(d$contrast, c(HP_SEX, "zonation"))), ]
  d$agreement <- signif(d$agreement, 8); d$spearman_rho <- signif(d$spearman_rho, 8)
  utils::write.csv(d, file.path(output, "human_donor_permutation_draws.csv"), row.names = FALSE)
  print(out, digits = 3, row.names = FALSE)
  invisible(out)
}

hp_run <- function(args = commandArgs(TRUE)) {
  draws <- hp_value(args, "--draws", NA)
  n_random <- as.integer(hp_value(args, "--relabellings", "1000"))
  seed <- as.integer(hp_value(args, "--seed", "20270101"))
  stopifnot("--draws=<dir> is required" = !is.na(draws), n_random >= 1L, is.finite(seed))
  inp <- hp_inputs()
  plan <- hp_plan(inp, n_random, seed)
  if ("--summarise" %in% args) return(hp_summarise(inp, plan, draws, hp_value(args, "--output", HP_OUTPUT)))
  part <- as.integer(strsplit(hp_value(args, "--part", "1/1"), "/")[[1L]])
  stopifnot(length(part) == 2L, part[1L] >= 1L, part[1L] <= part[2L])
  hp_part(inp, plan, part[1L], part[2L], as.integer(hp_value(args, "--cores", "1")), draws)
}

if (sys.nframe() == 0L) hp_run()
