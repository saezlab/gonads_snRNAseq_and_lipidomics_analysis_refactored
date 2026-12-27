# Match published Beyene plasma effects to the FCG liver lipidomics by sum composition.
source("scripts/core/fcg_lipidome_reference.R", local = TRUE)

beyene_species_key <- function(name) {
  sphingolipids <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "GM3", "SHexCer", "SM")
  alternatives <- strsplit(name, "\\s*/\\s*(?=[A-Za-z]+\\s*\\()", perl = TRUE)[[1L]]
  keys <- unique(vapply(alternatives, function(part) {
    part <- sub("(\\s*(\\[[^]]*\\]|\\((a|b|c|n3|n6)\\)))*\\s*$", "", trimws(part), perl = TRUE)
    if (!grepl("(", part, fixed = TRUE)) return(NA_character_)
    lipid_class <- trimws(sub("\\(.*$", "", part))
    aliases <- c(dhCer = "Cer", Sulfatide = "SHexCer")
    if (lipid_class %in% names(aliases)) lipid_class <- aliases[[lipid_class]]
    if (!lipid_class %in% c(sphingolipids, "PC", "PE", "PI", "PS", "PG", "LPC", "LPE", "LPI", "CE", "DG", "TG")) {
      return(NA_character_)
    }
    body <- gsub(" ", "", sub("^[^(]*\\((.*)\\)$", "\\1", part), fixed = TRUE)
    body <- gsub("15-MHDA", "17:0", body, fixed = TRUE)
    if (lipid_class %in% sphingolipids) {
      body <- sub("^d([0-9]+:[0-9]+):?/", "\\1;O2/", body)
      body <- sub("\\(OH\\)$", "(2OH)", body)
      if (!grepl(";O2", body, fixed = TRUE)) body <- paste0(body, ";O2")
    } else {
      body <- gsub("/", "_", body, fixed = TRUE)
    }
    lipid_sum_composition(lipid_class, body)
  }, character(1L)))
  if (length(keys) == 1L) keys else NA_character_
}

# AusDiab only since 27 December 2026. Until then the human side was the 563 species the S5 Table
# reports for BOTH published cohorts, and Busselton and the meta-analysis rode along as extra
# columns even though every value drawn came from AusDiab. Busselton is gone entirely, filter
# included, so the human side is now every species AusDiab measured: the 746 sex effects tabulated
# for Beyene's Figure 1B-D, plus PC(28:0), which the S5 Table carries but those sheets do not, and
# the menopause effects for the same 747 species from the Fig 6 sheet's 40-60 window.
beyene_read_effects <- function(sex_effects, figure_data) {
  # Labels guard the published cohort, direction and nominal p-value columns.
  s5 <- readxl::read_excel(sex_effects, sheet = "Table S5", col_names = FALSE, .name_repair = "minimal")
  f6 <- readxl::read_excel(figure_data, sheet = "Fig 6", col_names = FALSE, .name_repair = "minimal")
  stopifnot(s5[[2L]][3L] == "Lipid species", s5[[3L]][2L] == "AusDiab cohort",
    grepl("men relative to women", s5[[3L]][3L]),
    s5[[6L]][3L] == "p-value", f6[[2L]][3L] == "Lipid species",
    f6[[8L]][2L] == "(Women 40-60 years old)", grepl("post relative to pre", f6[[8L]][3L]),
    f6[[11L]][3L] == "p-value")
  s5 <- s5[-(1:3), ]
  f6 <- f6[-(1:3), ]
  stopifnot(nrow(s5) == 563L, nrow(f6) == 747L, !anyNA(s5[[2L]]), !anyNA(f6[[2L]]),
    !anyDuplicated(s5[[2L]]), !anyDuplicated(f6[[2L]]))

  # The AusDiab sex effects behind Beyene's Figure 1B-D: sphingolipids, phospholipids, and
  # glycerolipids with the fatty acyls. Each sheet is titled, then a header row, then the species.
  f1 <- dplyr::bind_rows(lapply(c("Fig 1B", "Fig 1C", "Fig 1D"), function(sheet) {
    columns <- readxl::read_excel(figure_data, sheet = sheet, col_names = FALSE, .name_repair = "minimal")
    stopifnot(columns[[2L]][2L] == "Lipid species", grepl("men relative to women", columns[[3L]][2L]),
      columns[[6L]][2L] == "p-value")
    data.frame(beyene_name = columns[[2L]][-(1:2)], sex_pct = as.numeric(columns[[3L]][-(1:2)]),
      sex_p = as.numeric(columns[[6L]][-(1:2)]))
  }))
  stopifnot(nrow(f1) == 746L, !anyNA(f1$beyene_name), !anyDuplicated(f1$beyene_name))
  # PC(28:0) is the one species of the S5 Table that the Figure 1 sheets leave out, and it is
  # measured in AusDiab, so it is taken from the S5 Table's AusDiab columns.
  only_in_s5 <- s5[!s5[[2L]] %in% f1$beyene_name, ]
  stopifnot(nrow(only_in_s5) == 1L, only_in_s5[[2L]] == "PC(28:0)")
  f1 <- rbind(f1, data.frame(beyene_name = only_in_s5[[2L]][1L],
    sex_pct = as.numeric(only_in_s5[[3L]][1L]), sex_p = as.numeric(only_in_s5[[6L]][1L])))
  # The S5 Table's AusDiab columns are the same numbers for the 562 species both sources carry.
  crosscheck <- match(s5[[2L]], f1$beyene_name)
  stopifnot(!anyNA(crosscheck),
    max(abs(as.numeric(s5[[3L]]) - f1$sex_pct[crosscheck])) < 1e-8,
    max(abs(as.numeric(s5[[6L]]) - f1$sex_p[crosscheck])) < 1e-8)

  menopause_rows <- match(f1$beyene_name, f6[[2L]])
  stopifnot(nrow(f1) == 747L, !anyNA(menopause_rows))
  effects <- data.frame(beyene_name = f1$beyene_name, sex_pct = f1$sex_pct, sex_p = f1$sex_p,
    meno_pct = as.numeric(f6[[8L]][menopause_rows]), meno_p = as.numeric(f6[[11L]][menopause_rows]))
  percent <- as.matrix(effects[c("sex_pct", "meno_pct")])
  pvalues <- as.matrix(effects[c("sex_p", "meno_p")])
  stopifnot(all(is.finite(percent)), all(percent > -100), all(pvalues >= 0 & pvalues <= 1))
  effects$lipid <- vapply(effects$beyene_name, beyene_species_key, character(1L), USE.NAMES = FALSE)
  effects
}

beyene_match_lipidomes <- function(fcg_fit, human) {
  human_by_lipid <- human |>
    dplyr::filter(!is.na(lipid)) |>
    dplyr::group_by(lipid) |>
    dplyr::summarise(beyene_names = paste(beyene_name, collapse = "; "), n_beyene = dplyr::n(),
      human_sex_log2 = mean(log2(1 + sex_pct / 100)),
      human_sex_p = if (dplyr::n() == 1L) sex_p else NA_real_,
      human_meno_log2 = mean(log2(1 + meno_pct / 100)),
      human_meno_p = if (dplyr::n() == 1L) meno_p else NA_real_, .groups = "drop")
  matched <- dplyr::inner_join(fcg_fit, human_by_lipid, by = "lipid", relationship = "one-to-one") |>
    dplyr::transmute(lipid, class = sub("^(\\S+)( O-)?.*$", "\\1\\2", lipid), n_fcg_features, fcg_log2FC,
      fcg_t, fcg_p, beyene_names, n_beyene, human_sex_log2, human_sex_pct = 100 * (2^human_sex_log2 - 1),
      human_sex_p, human_meno_log2, human_meno_pct = 100 * (2^human_meno_log2 - 1), human_meno_p,
      agree_sex = sign(fcg_log2FC) == sign(human_sex_log2),
      agree_meno = sign(fcg_log2FC) == sign(human_meno_log2)) |>
    dplyr::arrange(class, lipid)
  # 305 sum compositions in 22 classes since the AusDiab-only change of 27 December 2026 (270 in 21
  # when a species had to be measured in Busselton too). TG O- is the class that appears with it.
  stopifnot(nrow(matched) == 305L, length(unique(matched$class)) == 22L,
    !anyDuplicated(matched$lipid), !anyNA(matched$agree_sex), !anyNA(matched$agree_meno))
  matched
}
