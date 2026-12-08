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

beyene_read_effects <- function(sex_effects, figure_data) {
  # Labels guard the published cohort, direction and nominal p-value columns.
  s5 <- readxl::read_excel(sex_effects, sheet = "Table S5", col_names = FALSE, .name_repair = "minimal")
  f6 <- readxl::read_excel(figure_data, sheet = "Fig 6", col_names = FALSE, .name_repair = "minimal")
  stopifnot(s5[[2L]][3L] == "Lipid species", s5[[3L]][2L] == "AusDiab cohort",
    s5[[8L]][2L] == "Busselton cohort", grepl("^Meta-Analysis", s5[[13L]][2L]),
    all(vapply(c(3L, 8L, 13L), function(i) grepl("men relative to women", s5[[i]][3L]), logical(1L))),
    s5[[6L]][3L] == "p-value", f6[[2L]][3L] == "Lipid species",
    f6[[8L]][2L] == "(Women 40-60 years old)", grepl("post relative to pre", f6[[8L]][3L]),
    f6[[11L]][3L] == "p-value")
  s5 <- s5[-(1:3), ]
  f6 <- f6[-(1:3), ]
  menopause_rows <- match(s5[[2L]], f6[[2L]])
  stopifnot(nrow(s5) == 563L, nrow(f6) == 747L, !anyNA(s5[[2L]]), !anyNA(f6[[2L]]),
    !anyDuplicated(s5[[2L]]), !anyDuplicated(f6[[2L]]), !anyNA(menopause_rows))
  effects <- data.frame(beyene_name = s5[[2L]], sex_pct = as.numeric(s5[[3L]]),
    sex_p = as.numeric(s5[[6L]]), busselton_pct = as.numeric(s5[[8L]]),
    meta_pct = as.numeric(s5[[13L]]), meno_pct = as.numeric(f6[[8L]][menopause_rows]),
    meno_p = as.numeric(f6[[11L]][menopause_rows]))
  percent <- as.matrix(effects[c("sex_pct", "busselton_pct", "meta_pct", "meno_pct")])
  pvalues <- as.matrix(effects[c("sex_p", "meno_p")])
  stopifnot(all(is.finite(percent)), all(percent > -100), all(pvalues >= 0 & pvalues <= 1))

  # Independently check the AusDiab effects tabulated for Beyene's Figure 1.
  f1 <- dplyr::bind_rows(lapply(c("Fig 1B", "Fig 1C", "Fig 1D"), function(sheet) {
    columns <- suppressMessages(readxl::read_excel(figure_data, sheet = sheet, skip = 1L))
    data.frame(beyene_name = columns[[2L]], percent = columns[[3L]])
  }))
  crosscheck <- match(effects$beyene_name, f1$beyene_name)
  has_crosscheck <- !is.na(crosscheck)
  stopifnot(!anyDuplicated(f1$beyene_name), sum(has_crosscheck) == 562L,
    max(abs(effects$sex_pct[has_crosscheck] - f1$percent[crosscheck[has_crosscheck]])) < 1e-8)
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
      human_meno_p = if (dplyr::n() == 1L) meno_p else NA_real_,
      human_sex_busselton_log2 = mean(log2(1 + busselton_pct / 100)),
      human_sex_meta_log2 = mean(log2(1 + meta_pct / 100)), .groups = "drop")
  matched <- dplyr::inner_join(fcg_fit, human_by_lipid, by = "lipid", relationship = "one-to-one") |>
    dplyr::transmute(lipid, class = sub("^(\\S+)( O-)?.*$", "\\1\\2", lipid), n_fcg_features, fcg_log2FC,
      fcg_t, fcg_p, beyene_names, n_beyene, human_sex_log2, human_sex_pct = 100 * (2^human_sex_log2 - 1),
      human_sex_p, human_meno_log2, human_meno_pct = 100 * (2^human_meno_log2 - 1), human_meno_p,
      human_sex_busselton_log2, human_sex_meta_log2,
      agree_sex = sign(fcg_log2FC) == sign(human_sex_log2),
      agree_meno = sign(fcg_log2FC) == sign(human_meno_log2)) |>
    dplyr::arrange(class, lipid)
  stopifnot(nrow(matched) == 270L, length(unique(matched$class)) == 21L,
    !anyDuplicated(matched$lipid), !anyNA(matched$agree_sex), !anyNA(matched$agree_meno))
  matched
}
