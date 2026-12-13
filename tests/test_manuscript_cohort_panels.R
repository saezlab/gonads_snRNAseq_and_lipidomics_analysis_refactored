# Guard nucleus denominators, P14 rank bands, pump roster, donor eligibility and atlas summaries.
source("scripts/workflows/19_manuscript_cohort_panels.R")
for (cohort in c("atlas", "fcg", "gdx", "human", "p14")) {
  source(file.path("scripts/reports", paste0("cohort_panels_", cohort, ".R")))
}

export <- tempfile(fileext = ".csv")
utils::write.csv(data.frame(sample = "fixture", row.names = "nucleus1"), export)
saved <- cohort_csv(export)
stopifnot(identical(saved$row.names, "nucleus1"), identical(saved$sample, "fixture"))
unlink(export)

nuclei <- data.frame(sample_name = rep(paste0("fixture", 1:4), each = 5),
  gonadal_type = rep(c("Ovaries", "Testes"), each = 10),
  zonation_type_score = c("Pericentral", "Pericentral", "Periportal", NA, NA,
    "Pericentral", "Pericentral", "Pericentral", "Periportal", NA,
    "Pericentral", "Periportal", "Periportal", NA, NA,
    "Pericentral", "Pericentral", "Periportal", "Periportal", NA))
composition <- suppressWarnings(fcg_composition_panel(nuclei))
points <- composition$data$points
stopifnot(points$proportion[points$sample_name == "fixture1" & points$zone == "Pericentral"] == 2 / 5,
  composition$data$per_mouse$n_unassigned[1] == 2,
  sum(composition$data$wilcoxon$n_female) == 4)

cells <- data.frame(sample_name = rep(c("f1", "f2", "m1", "m2"), c(4, 2, 5, 3)),
  group = rep(c("XXO", "XYO", "XXT", "XYT"), c(4, 2, 5, 3)),
  gonadal_type = rep(c("Ovaries", "Testes"), c(6, 8)), allosome_type = rep(c("XX", "XY", "XX", "XY"), c(4, 2, 5, 3)),
  cell_type = c("Immune cells", rep("Hepatocytes", 3), "Immune cells", "Stellate cells",
    "Immune cells", rep("Hepatocytes", 4), rep("Endothelial cells", 3)),
  nCount_RNA = c(100, 200, 300, 400, 50, 70, 10, 20, 30, 40, 50, 5, 6, 7), nFeature_RNA = 5,
  percent_mt = 1, xist_counts = c(rep(3, 4), 0, 0, rep(3, 5), 0, 0, 0), chrY_counts = c(rep(0, 4), 2, 2, rep(0, 5), 1, 1, 1))
qc <- atlas_sample_qc(cells)
stopifnot(identical(as.character(qc$group), atlas_groups), identical(qc$n_nuclei, c(4L, 2L, 5L, 3L)),
  identical(qc$median_umis, c(250, 60, 30, 6)), identical(qc$chrY_counts, c(0, 4, 0, 3)))
immune <- atlas_immune_summary(cells, "fixture")
stopifnot(isTRUE(all.equal(immune$female, c(.375, .375, 1 / 3))), isTRUE(all.equal(immune$male, c(.1, .1, 1 / 8))),
  isTRUE(all.equal(immune$female_relative_to_male_percent[3L], 100 * (8 / 3 - 1))), all(immune$n_female_mice == 2L))
pooled <- atlas_composition_panel(cells)$data$proportions
stopifnot(all(abs(tapply(pooled$proportion, paste(pooled$axis, pooled$grp), sum) - 1) < 1e-12),
  isTRUE(all.equal(pooled$proportion[pooled$grp == "Ovaries" & pooled$cell_type == "Immune cells"], 1 / 3)))

gdx <- data.frame(sequencing_name = paste0("csb177_", seq_len(38L)),
  group = rep(names(gdx_hormone_group_sizes), gdx_hormone_group_sizes), pump_status = "yes")
stopifnot(sum(gdx_hormone_roster(gdx)$included) == 38L)
gdx$used_in_S8CD <- TRUE
gdx$used_in_S8CD[1L] <- FALSE
stopifnot(inherits(try(gdx_hormone_roster(gdx), silent = TRUE), "try-error"))
gdx$used_in_S8CD <- NULL
gdx$pump_status[1L] <- "no"
stopifnot(inherits(try(gdx_hormone_roster(gdx), silent = TRUE), "try-error"))

rank <- seq_len(21L)
effects <- data.frame(gene = paste0("gene", rank), gonad_dependent = rank != 21L,
  adult_logFC = c((20:1) * (-1)^rank[1:20], 100),
  adult_exceeds_nominal_threshold = rank %in% c(3, 4, 6, 8, 10, 12, 16, 19, 21),
  ci_excludes_adult = rank %in% c(1, 3, 5, 6, 10, 11, 12, 20, 21))
bands <- p14_interval_summary(effects[rev(rank), ])
stopifnot(identical(as.character(bands$band), c("Top 10%", "10–25%", "25–50%", "Bottom 50%")),
  identical(bands$n_genes, c(2L, 3L, 5L, 10L)),
  identical(bands$n_meeting_threshold, c(0L, 2L, 3L, 3L)),
  identical(bands$n_ci_excludes_adult, c(0L, 1L, 2L, 1L)),
  is.na(bands$pct_ci_excludes_adult[1L]), isTRUE(all.equal(bands$pct_meeting_threshold[2L], 200 / 3)),
  bands$pct_ci_excludes_adult[2L] == 50)

geo <- cohort_csv("support/human_gse210077_donors.csv")
eligible <- geo[geo$eligible, ]
stopifnot(nrow(geo) == 40L, nrow(eligible) == 36L,
  sum(eligible$sex == "male" & eligible$age_upper <= 50) == 5L)
stopifnot(nrow(human_join_roster(eligible, geo)) == 36L,
  inherits(try(human_join_roster(geo[!geo$eligible, ], geo), silent = TRUE), "try-error"))
cat("PASS: nucleus CSV identifiers and denominator, atlas per-mouse and immune summaries, GDX pump roster, P14 rank-band denominators and GEO donor eligibility.\n")
