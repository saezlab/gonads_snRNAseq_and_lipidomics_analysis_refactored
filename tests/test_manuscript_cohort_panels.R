# Guard nucleus denominators, P14 rank bands, pump roster and donor eligibility.
source("scripts/workflows/19_manuscript_cohort_panels.R")
for (cohort in c("fcg", "gdx", "human", "p14")) {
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
cat("PASS: nucleus CSV identifiers and denominator, GDX pump roster, P14 rank-band denominators and GEO donor eligibility.\n")
