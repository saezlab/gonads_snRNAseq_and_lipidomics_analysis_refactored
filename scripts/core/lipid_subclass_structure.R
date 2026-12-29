# Sub-class structure of the gonadal sex difference: ether linkage, chain length and double bonds.
#
# Beyene et al. (PLoS Biol 2020) break the human plasma lipidome down below the class, and this
# module asks the same questions of the mouse liver lipidomes in this repository. It supplies the
# numbers behind Figures S2B, S2C and S2F and nothing else; the drawing is in
# scripts/reports/cohort_panels_subclass.R.
#
# VOCABULARY (27 December 2026, following the manuscript). A LIPID FEATURE is one measured thing in
# an export, so FCG has 1,069 of them. A LIPID SPECIES is a class with its total carbons and double
# bonds, PC 34:1, which is the level mouse and human are matched at. A MOLECULAR SPECIES is chain
# resolved, PC 16:0_18:1 or Cer 18:1;O2/24:0, and is used here only where chain resolution is the
# point, which is the ceramides.
#
# WHAT IS COMPUTED, AND WHY IN THIS FORM
#
# 1. Ether minus diacyl (Figure S2B, cohort column). The score is ONE NUMBER PER MOUSE: the mean
#    over PC, PE, LPC and LPE of (mean ether minus mean diacyl log2 abundance). Males are compared
#    with females by permuting the sex labels within stratum, because the lipids are strongly
#    correlated and a test across lipids would overstate the evidence by treating them as
#    independent. A Fisher or Mann-Whitney test across lipids is never used for this column.
#    In FCG the stratum is the chromosomal complement (XX or XY), so the gonadal contrast is
#    permuted within it; the other cohorts have one stratum.
#    The effect is RELATIVE. Across the FCG features of these headgroups diacyl species average
#    +0.30 log2 in gonadal males and ether species -0.05, so the result is that ether species do
#    not share the male bias of diacyl species, not that ether lipids are higher in females.
#
# 2. Per-class chain length and double bonds (Figure S2C). Within a class, each mouse's log2
#    abundances are regressed on total chain length (in units of two carbons, an acyl unit) and
#    total double bonds, FITTED JOINTLY so that each term is adjusted for the other. The per-mouse
#    slopes are then compared between the sexes by Welch's t test, which gives the male minus
#    female slope with its 95% interval. The mouse is the unit of replication throughout.
#
# 3. Ceramides are fitted at the molecular-species level (Figure S2C, two rows). Cer 18:1;O2/24:0
#    names its sphingoid base and its N-acyl chain separately, so base and N-acyl carbons and
#    double bonds enter the model as four terms instead of two sums. The effect is in the N-acyl
#    chain; the summed model hides it by mixing the two.
#
# 4. The human (AusDiab) slopes are fitted the same way on Beyene's published per-species sex
#    effects: the log2 ratio of men to women regressed on the same two structural terms, with the
#    SPECIES as the unit, because no per-donor data are published. Its interval is therefore a
#    regression interval across species and the mouse intervals are across mice; the two are the
#    same estimand (male minus female log2 per structural unit) measured with different units of
#    replication, and the panel says so.
#
# WHAT IS NOT CLAIMED. Effect sizes are not comparable between cohorts: they are different
# batches, backgrounds and ages, and the plasma estimates are adjusted for cholesterol, HDL-C and
# triglycerides while the mouse ones are not. Direction is what replicates.

source("scripts/core/fcg_lipidome_reference.R", local = TRUE)

# The four headgroups measured in both an ether and a diacyl form in mouse liver and in AusDiab.
LSS_ETHER_HEADGROUPS <- c("PC", "PE", "LPC", "LPE")

# A class is fitted only with this many species behind it; two structural terms on fewer leaves the
# slopes almost unconstrained.
LSS_MIN_SPECIES <- 8L
# AusDiab carries more species per class than one mouse cohort does, so its bar is higher: a class
# below it is left blank rather than drawn with an interval wider than the panel. LPE (seven
# species) is the one row this excludes.
LSS_HUMAN_MIN_SPECIES <- 10L

# The replication cohorts, as experiment folder plus the column patterns that name the two sexes.
# CSB177 sham is carried because it is the one cohort in which the ether split is NOT seen, and a
# replication table that quietly drops its exception is not a replication table.
LSS_COHORTS <- list(
  list(label = "FCG", experiment = NA_character_, male = NA_character_, female = NA_character_),
  list(label = "B6 38 wk", experiment = "b6_38wk_liver_csb343", male = "_male$", female = "_female$"),
  list(label = "CF453 SD", experiment = "cf453_liver_diet_20260617", male = "M-SD$", female = "F-SD$"),
  list(label = "CF453 WD", experiment = "cf453_liver_diet_20260617", male = "M-WD$", female = "F-WD$"),
  list(label = "Cyp2c38 controls", experiment = "cyp2c38ko_liver_20260609", male = "M-Ctrl$", female = "F-Ctrl$"),
  list(label = "CSB177 sham", experiment = "gdx_hormone_csb177", male = "_m_s_v$", female = "_f_s_v$"))

lss_cohort_inputs <- function() {
  paths <- c(crosswalk = "data/metabolomics/lipid_crosswalk.csv")
  for (cohort in LSS_COHORTS) {
    if (is.na(cohort$experiment)) next
    paths[cohort$experiment] <- sprintf("data/metabolomics/%s/%s_lipids.csv", cohort$experiment, cohort$experiment)
  }
  paths[!duplicated(paths)]
}

# Class, headgroup, ether flag, total carbons and total double bonds from a lipid name. A plasmalogen
# (P-) carries its vinyl ether as one of the double bonds of the name, so it is added back, exactly
# as lipid_sum_composition() in fcg_lipidome_reference.R does.
lss_annotate <- function(names) {
  headgroup <- sub("[ (].*", "", names)
  body <- sub("^[A-Za-z0-9]+[ (]", "", names)
  ether <- grepl("^[OP]-", body)
  chains <- regmatches(body, gregexpr("[0-9]+:[0-9]+", body))
  carbons <- vapply(chains, function(x) sum(as.integer(sub(":.*", "", x))), numeric(1L))
  bonds <- vapply(chains, function(x) sum(as.integer(sub(".*:", "", x))), numeric(1L)) + grepl("^P-", body)
  data.frame(name = names, class = ifelse(ether, paste(headgroup, "O-"), headgroup),
    headgroup = headgroup, ether = ether, carbons = carbons, bonds = bonds,
    chains = lengths(chains), stringsAsFactors = FALSE)
}

# One cohort: the log2 abundance matrix, the annotation, the male indicator and the permutation
# stratum. Features are kept on the cohort's own QC rule (CV <= 30% and every value positive and
# finite), which is the rule its own release uses; names are harmonised through the crosswalk so a
# class means the same thing in every cohort.
lss_read_cohort <- function(path, crosswalk, experiment, male, female) {
  lipids <- utils::read.csv(path, check.names = FALSE)
  first <- which(names(lipids) == "n_features_merged") + 1L
  stopifnot(length(first) == 1L, first > 1L, first <= ncol(lipids))
  values <- as.matrix(lipids[, first:ncol(lipids)])
  keep <- lipids$qc_cv_percent <= 30 & rowSums(!is.finite(values) | values <= 0) == 0
  is_male <- grepl(male, colnames(values))
  is_female <- grepl(female, colnames(values))
  stopifnot(any(keep), !any(is_male & is_female), sum(is_male) >= 4L, sum(is_female) >= 4L)
  rows <- crosswalk[crosswalk$experiment == experiment, ]
  name <- rows$canonical_lipid[match(lipids$lipid[keep], rows$lipid)]
  blank <- is.na(name) | name == ""
  name[blank] <- lipids$lipid[keep][blank]
  columns <- is_male | is_female
  list(abundance = log2(values[keep, columns, drop = FALSE]), annotation = lss_annotate(name),
    male = as.integer(is_male[columns]), stratum = rep("one", sum(columns)))
}

lss_cohorts <- function(paths, fcg) {
  crosswalk <- utils::read.csv(paths[["crosswalk"]])
  abundance <- log2(fcg$raw)
  out <- list()
  for (cohort in LSS_COHORTS) {
    out[[cohort$label]] <- if (is.na(cohort$experiment)) {
      list(abundance = abundance, annotation = lss_annotate(rownames(abundance)),
        male = as.integer(fcg$roster$gonadal_type == "Testes"), stratum = substr(fcg$roster$group, 1L, 2L))
    } else {
      lss_read_cohort(paths[[cohort$experiment]], crosswalk, cohort$experiment, cohort$male, cohort$female)
    }
    z <- out[[cohort$label]]
    stopifnot(nrow(z$abundance) == nrow(z$annotation), ncol(z$abundance) == length(z$male),
      all(is.finite(z$abundance)))
  }
  out
}

# Male minus female for a per-mouse quantity, with Welch's interval. The stratum is removed first,
# so in FCG the gonadal difference is taken within the chromosomal complement.
lss_sex_difference <- function(values, male, stratum) {
  centred <- values - ave(values, stratum)
  test <- stats::t.test(centred[male == 1L], centred[male == 0L])
  data.frame(estimate = unname(-diff(test$estimate)), lower = test$conf.int[1L],
    upper = test$conf.int[2L], p_welch = test$p.value)
}

# The permutation null for the ether score: sex labels shuffled within stratum, two-sided on the
# absolute difference. 5,000 draws give a resolution of 2e-4, which is finer than any p reported.
lss_permutation_p <- function(values, male, stratum, draws = 5000L, seed = 1L) {
  centred <- values - ave(values, stratum)
  difference <- function(labels) mean(centred[labels == 1L]) - mean(centred[labels == 0L])
  observed <- difference(male)
  set.seed(seed)
  null <- replicate(draws, {
    shuffled <- male
    for (level in unique(stratum)) {
      inside <- stratum == level
      shuffled[inside] <- male[inside][sample.int(sum(inside))]
    }
    difference(shuffled)
  })
  (1 + sum(abs(null) >= abs(observed) - 1e-12)) / (draws + 1)
}

# Per-mouse ether-minus-diacyl score, averaged over the headgroups that carry both forms.
lss_ether_score <- function(cohort, headgroups = LSS_ETHER_HEADGROUPS) {
  annotation <- cohort$annotation
  parts <- vapply(headgroups, function(h) {
    ether <- annotation$headgroup == h & annotation$ether
    diacyl <- annotation$headgroup == h & !annotation$ether
    colMeans(cohort$abundance[ether, , drop = FALSE]) - colMeans(cohort$abundance[diacyl, , drop = FALSE])
  }, numeric(ncol(cohort$abundance)))
  rowMeans(parts)
}

lss_ether_by_cohort <- function(cohorts, headgroups = LSS_ETHER_HEADGROUPS) {
  out <- lapply(names(cohorts), function(label) {
    z <- cohorts[[label]]
    counts <- vapply(headgroups, function(h) c(
      diacyl = sum(z$annotation$headgroup == h & !z$annotation$ether),
      ether = sum(z$annotation$headgroup == h & z$annotation$ether)), numeric(2L))
    if (any(counts < 1L)) {
      message("lipid_subclass: ", label, " lacks one form of a headgroup and has no pooled score.")
      return(NULL)
    }
    score <- lss_ether_score(z, headgroups)
    cbind(data.frame(cohort = label, mice_male = sum(z$male == 1L), mice_female = sum(z$male == 0L),
      n_diacyl_features = sum(counts["diacyl", ]), n_ether_features = sum(counts["ether", ])),
      lss_sex_difference(score, z$male, z$stratum),
      data.frame(p_permutation = lss_permutation_p(score, z$male, z$stratum)))
  })
  do.call(rbind, out)
}

# Mean log2 abundance of each form in each sex, which is what makes the score a relative statement.
lss_ether_levels <- function(cohort, headgroups = LSS_ETHER_HEADGROUPS) {
  annotation <- cohort$annotation
  inside <- annotation$headgroup %in% headgroups
  grand <- mean(cohort$abundance[inside, , drop = FALSE])
  per_form <- function(ether, male) {
    rows <- inside & annotation$ether == ether
    mean(cohort$abundance[rows, cohort$male == male, drop = FALSE]) - grand
  }
  data.frame(form = rep(c("diacyl", "ether"), each = 2L), sex = rep(c("female", "male"), 2L),
    mean_log2_centred = c(per_form(FALSE, 0L), per_form(FALSE, 1L), per_form(TRUE, 0L), per_form(TRUE, 1L)))
}

# Per-mouse slopes on chain length (per two carbons) and double bonds, fitted jointly inside one
# class, then compared between the sexes. A class with too few species, or whose design matrix is
# rank deficient (every species the same length, say), is not fitted at all.
lss_class_slopes <- function(cohort, class_name) {
  rows <- which(cohort$annotation$class == class_name & cohort$annotation$carbons > 0)
  if (length(rows) < LSS_MIN_SPECIES) return(NULL)
  annotation <- cohort$annotation[rows, ]
  design <- cbind(1, annotation$carbons / 2, annotation$bonds)
  if (qr(design)$rank < ncol(design)) return(NULL)
  slopes <- solve(crossprod(design), t(design)) %*% cohort$abundance[rows, , drop = FALSE]
  terms <- c("per 2 carbons", "per double bond")
  do.call(rbind, lapply(seq_along(terms), function(i) cbind(
    data.frame(row = class_name, term = terms[[i]], n_species = length(rows)),
    lss_sex_difference(slopes[i + 1L, ], cohort$male, cohort$stratum))))
}

# Ceramides named as molecular species: Cer 18:1;O2/24:0 in this repository's vocabulary, and
# Cer(d18:1/24:0) in Beyene's. Base and N-acyl carbons and double bonds are four separate terms.
LSS_CER_PATTERNS <- c("^Cer[ (]([0-9]+):([0-9]+);O2/([0-9]+):([0-9]+)\\)?$",
  "^Cer\\(d([0-9]+):([0-9]+)/([0-9]+):([0-9]+)\\)$")
LSS_CER_ROWS <- c(base = "Cer, sphingoid base", acyl = "Cer, N-acyl")

lss_cer_chains <- function(names) {
  for (pattern in LSS_CER_PATTERNS) {
    hit <- regmatches(names, regexec(pattern, names))
    rows <- which(lengths(hit) == 5L)
    if (length(rows) >= LSS_MIN_SPECIES) {
      numbers <- t(vapply(hit[rows], function(x) as.numeric(x[2:5]), numeric(4L)))
      return(list(rows = rows, base_carbons = numbers[, 1L], base_bonds = numbers[, 2L],
        acyl_carbons = numbers[, 3L], acyl_bonds = numbers[, 4L]))
    }
  }
  NULL
}

lss_cer_slopes <- function(cohort) {
  chains <- lss_cer_chains(cohort$annotation$name)
  if (is.null(chains)) return(NULL)
  design <- cbind(1, chains$base_carbons / 2, chains$acyl_carbons / 2, chains$base_bonds, chains$acyl_bonds)
  if (qr(design)$rank < ncol(design)) return(NULL)
  slopes <- solve(crossprod(design), t(design)) %*% cohort$abundance[chains$rows, , drop = FALSE]
  key <- data.frame(index = 2:5, row = unname(LSS_CER_ROWS[c("base", "acyl", "base", "acyl")]),
    term = rep(c("per 2 carbons", "per double bond"), each = 2L))
  do.call(rbind, lapply(seq_len(nrow(key)), function(i) cbind(
    data.frame(row = key$row[[i]], term = key$term[[i]], n_species = length(chains$rows)),
    lss_sex_difference(slopes[key$index[[i]], ], cohort$male, cohort$stratum))))
}

lss_slopes_by_cohort <- function(cohorts, classes) {
  out <- lapply(names(cohorts), function(label) {
    z <- cohorts[[label]]
    rows <- c(lapply(classes, function(k) lss_class_slopes(z, k)), list(lss_cer_slopes(z)))
    rows <- do.call(rbind, rows[!vapply(rows, is.null, logical(1L))])
    if (is.null(rows)) return(NULL)
    cbind(data.frame(cohort = label, unit = "mice", mice_male = sum(z$male == 1L),
      mice_female = sum(z$male == 0L)), rows)
  })
  do.call(rbind, out)
}

# The AusDiab arm. Beyene publish one sex effect per molecular species and no per-donor data, so
# the slope is a regression and its interval is a regression interval: the unit of replication is
# the species, not the donor. The class rows are fitted on LIPID SPECIES, averaging the molecular
# species that collapse onto one of them exactly as beyene_match_lipidomes() does, so that a
# headgroup whose isomers are resolved in the published table does not count the same species
# several times over and report an interval it has not earned. The ceramide rows are fitted on the
# molecular species, which is the whole point of them.
lss_human_slopes <- function(human, classes) {
  resolved <- human[!is.na(human$lipid), ]
  resolved$sex_log2 <- log2(1 + resolved$sex_pct / 100)
  species <- stats::aggregate(sex_log2 ~ lipid, resolved, mean)
  annotation <- lss_annotate(species$lipid)
  species$class <- annotation$class
  species$carbons <- annotation$carbons
  species$bonds <- annotation$bonds
  fit <- function(response, design, term_rows, n) {
    model <- stats::lm(response ~ design + 0)
    interval <- stats::confint(model)
    coefficients <- summary(model)$coefficients
    do.call(rbind, lapply(seq_len(nrow(term_rows)), function(i) {
      j <- term_rows$index[[i]]
      data.frame(cohort = "AusDiab", unit = "species", mice_male = NA_integer_, mice_female = NA_integer_,
        row = term_rows$row[[i]], term = term_rows$term[[i]], n_species = n,
        estimate = coefficients[j, 1L], lower = interval[j, 1L], upper = interval[j, 2L],
        p_welch = coefficients[j, 4L])
    }))
  }
  out <- lapply(classes, function(k) {
    rows <- which(species$class == k & species$carbons > 0)
    if (length(rows) < LSS_HUMAN_MIN_SPECIES) return(NULL)
    design <- cbind(1, species$carbons[rows] / 2, species$bonds[rows])
    if (qr(design)$rank < ncol(design)) return(NULL)
    fit(species$sex_log2[rows], design,
      data.frame(index = 2:3, row = k, term = c("per 2 carbons", "per double bond")), length(rows))
  })
  chains <- lss_cer_chains(resolved$beyene_name)
  if (!is.null(chains)) {
    design <- cbind(1, chains$base_carbons / 2, chains$acyl_carbons / 2, chains$base_bonds, chains$acyl_bonds)
    if (qr(design)$rank == ncol(design)) {
      out[[length(out) + 1L]] <- fit(resolved$sex_log2[chains$rows], design,
        data.frame(index = 2:5, row = unname(LSS_CER_ROWS[c("base", "acyl", "base", "acyl")]),
          term = rep(c("per 2 carbons", "per double bond"), each = 2L)), length(chains$rows))
    }
  }
  do.call(rbind, out[!vapply(out, is.null, logical(1L))])
}

# The ether and diacyl split of the matched human species, headgroup by headgroup and pooled. The
# test is Fisher's exact on form against the sign of the menopause effect; Fisher rather than a
# proportion test because LPE O- holds three species. No correction is applied across the four
# headgroups and the pooled test is not independent of them, so the pooled p is the one to quote.
lss_human_ether_tests <- function(matched, pairs) {
  species <- matched[matched$class %in% c(unname(pairs), names(pairs)), ]
  stopifnot(nrow(species) > 0L, !anyNA(species$human_meno_log2), !anyNA(species$human_sex_log2))
  species$headgroup <- ifelse(species$class %in% names(pairs), pairs[species$class], species$class)
  species$form <- ifelse(species$class %in% names(pairs), "ether", "diacyl")
  both <- names(which(tapply(species$form, species$headgroup, function(f) length(unique(f))) == 2L))
  dropped <- setdiff(unique(species$headgroup), both)
  if (length(dropped)) message("lipid_subclass: human headgroup with only one form matched: ",
    paste(dropped, collapse = ", "), ".")
  species <- species[species$headgroup %in% both, ]
  table_of <- function(d) table(factor(d$form, c("diacyl", "ether")),
    factor(d$human_meno_log2 > 0, c(FALSE, TRUE)))
  tests <- do.call(rbind, lapply(sort(both), function(h) {
    d <- species[species$headgroup == h, ]
    p <- stats::fisher.test(table_of(d))$p.value
    do.call(rbind, lapply(c("diacyl", "ether"), function(f) {
      e <- d[d$form == f, ]
      data.frame(headgroup = h, form = f, n = nrow(e), n_post = sum(e$human_meno_log2 > 0),
        pct_post = 100 * mean(e$human_meno_log2 > 0),
        n_female_and_post = sum(e$human_sex_log2 < 0 & e$human_meno_log2 > 0),
        median_sex = stats::median(e$human_sex_log2), median_meno = stats::median(e$human_meno_log2),
        p_fisher_within_headgroup = p)
    }))
  }))
  pooled <- stats::fisher.test(table_of(species))
  tests$p_fisher_pooled <- pooled$p.value
  tests$odds_ratio_pooled <- unname(pooled$estimate)
  list(species = species, tests = tests, pooled = pooled)
}

# ---------------------------------------------------------------------------------------------
# The Figure 1E and 1H exceptions, tested in every cohort (Figure S2F, 28 December 2026).
#
# James rewrote the Results sentence himself: "...except for species with 48-54 carbons and up to
# six double bonds, which were shifted toward females (Figure 1H), also in three other independent
# C57BL6/J cohorts (Supp)." The sentence it replaced said the replication cohorts do NOT reproduce
# the exception and cited Figure S2C. That was wrong, and wrong for a structural reason: S2C fits a
# linear slope of log2 abundance on chain length and on double bonds, and a POCKET of species - a
# bounded region of the carbon/double-bond plane - is invisible to a slope. It needs its own test.
#
# The test is the one S2B's cohort column already uses, so the two read the same way: one number
# per mouse, male minus female, with the 95% interval and the individual mice drawn. The number is
# the mean log2 abundance of the pocket's species minus the mean log2 abundance of the other
# species of the same class, so it is a RELATIVE statement and is not moved by a cohort's overall
# level. In FCG the TG pocket is near zero in absolute terms (+0.18) and female-biased only
# relative to the other triglycerides (+1.05); that is the claim, and this is the quantity for it.
#
# The pockets are defined in FCG, where Figure 1H found them, and tested unchanged elsewhere. FCG's
# own p is therefore CIRCULAR for TG and is reported as such rather than dropped: the panel's
# argument is the five other cohorts. Species are matched to FCG at the carbon:double-bond level
# with isomers averaged on the log2 scale, because the replication cohorts resolve isomers
# differently from FCG and a species present in one as two isomers and in the other as one would
# otherwise leave the comparison.
LSS_POCKETS <- list(
  list(block = "TG", class_name = "TG", chains = 3L, carbons = c(48L, 54L), bonds = c(0L, 6L),
       label = "TG, 48\u201354 C, \u2264 6 DB"),
  list(block = "SM", class_name = "SM", chains = NA_integer_, carbons = c(39L, 41L), bonds = c(1L, 3L),
       label = "SM, 39\u201341 C, 1\u20133 DB"))

# One cohort's class matrix, collapsed to carbons:double-bonds with isomers averaged on the log2
# scale. Modified species (";O2" and the like) are dropped for TG, which is a plain class; SM
# carries its ";O2" in every name, so for SM the whole class is kept.
lss_species_matrix <- function(cohort, pocket) {
  annotation <- cohort$annotation
  keep <- annotation$class == pocket$class_name
  if (pocket$class_name != "SM") {
    keep <- keep & !grepl(";O[0-9]*\\)?$", annotation$name)
    if (!is.na(pocket$chains)) keep <- keep & annotation$chains == pocket$chains
  }
  if (sum(keep) < LSS_MIN_SPECIES) return(NULL)
  species <- paste0(annotation$carbons[keep], ":", annotation$bonds[keep])
  summed <- rowsum(cohort$abundance[keep, , drop = FALSE], species)
  summed / as.vector(table(species)[rownames(summed)])
}

lss_pocket_rows <- function(species) {
  carbons <- as.integer(sub(":.*", "", species))
  bonds <- as.integer(sub(".*:", "", species))
  list(carbons = carbons, bonds = bonds)
}

# The per-mouse score for one cohort and one pocket: mean log2 inside the pocket minus mean log2
# outside it, over the species the cohort shares with FCG.
lss_pocket_score <- function(matrix_cohort, shared, pocket) {
  inside_species <- lss_pocket_rows(shared)
  inside <- inside_species$carbons >= pocket$carbons[1L] & inside_species$carbons <= pocket$carbons[2L] &
    inside_species$bonds >= pocket$bonds[1L] & inside_species$bonds <= pocket$bonds[2L]
  stopifnot("A lipid pocket of Figure S2F is empty in a cohort" = sum(inside) >= 2L,
    "A lipid pocket of Figure S2F leaves no species outside it" = sum(!inside) >= 2L)
  values <- matrix_cohort[shared, , drop = FALSE]
  list(score = colMeans(values[inside, , drop = FALSE]) - colMeans(values[!inside, , drop = FALSE]),
       n_inside = sum(inside), n_outside = sum(!inside))
}

# Every cohort, both pockets: the per-mouse scores and the male-minus-female test of each.
lss_pocket_shift <- function(cohorts, pockets = LSS_POCKETS, reference = "FCG") {
  stopifnot(reference %in% names(cohorts))
  summary <- list()
  mice <- list()
  for (pocket in pockets) {
    reference_matrix <- lss_species_matrix(cohorts[[reference]], pocket)
    stopifnot("The reference cohort has no species for a Figure S2F pocket" = !is.null(reference_matrix))
    for (label in names(cohorts)) {
      cohort <- cohorts[[label]]
      matrix_cohort <- lss_species_matrix(cohort, pocket)
      if (is.null(matrix_cohort)) {
        message("lipid_subclass: ", label, " has too few ", pocket$block, " species for the pocket test.")
        next
      }
      shared <- sort(intersect(rownames(matrix_cohort), rownames(reference_matrix)))
      scored <- lss_pocket_score(matrix_cohort, shared, pocket)
      # Centred within stratum, as the test is, then set on the female mean: the two group means of
      # `relative` are 0 and the estimate, so the points and the interval drawn over them agree.
      centred <- scored$score - ave(scored$score, cohort$stratum)
      relative <- centred - mean(centred[cohort$male == 0L])
      difference <- lss_sex_difference(scored$score, cohort$male, cohort$stratum)
      summary[[length(summary) + 1L]] <- cbind(
        data.frame(block = pocket$block, pocket = pocket$label, cohort = label,
          circular = label == reference, mice_male = sum(cohort$male == 1L),
          mice_female = sum(cohort$male == 0L), n_shared_species = length(shared),
          n_inside = scored$n_inside, n_outside = scored$n_outside),
        difference,
        data.frame(p_permutation = lss_permutation_p(scored$score, cohort$male, cohort$stratum)))
      mice[[length(mice) + 1L]] <- data.frame(block = pocket$block, cohort = label,
        mouse = colnames(matrix_cohort), sex = ifelse(cohort$male == 1L, "Male", "Female"),
        score = unname(scored$score), relative = unname(relative))
    }
  }
  list(summary = do.call(rbind, summary), mice = do.call(rbind, mice))
}
