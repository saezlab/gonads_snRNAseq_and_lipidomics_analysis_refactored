#' Acyl-chain decomposition and per-chain statistics, for any lipidomics cohort
#'
#' The parsing rules and the two per-chain tests are those of the published FCG
#' analysis in `scripts/figures/figure_s11.R` (supplementary panels S11A/B).
#' This module only generalises the input: figure_s11.R reads one fixed t-table
#' (`ttop_full_list`, "Testes vs Ovaries"), whereas these functions take any
#' table of lipid id, moderated t and adjusted p. Workflow 34 checks the
#' generalisation by reproducing the published FCG chain table exactly.
#'
#' Chains are read from molecular-species names only: names resolving at least
#' two chains, `_` between glycerolipid chains and `/` between a sphingoid base
#' and its N-acyl chain. Cardinalipins need four tokens. Modifiers (";O2", ";O",
#' "(2OH)") and ether prefixes ("O-", "P-") are stripped to the carbon:double-
#' bond core, so O-22:1 counts as 22:1. Sum-composition names, lyso species, FA
#' and CE carry no chain-level information and are excluded. A species counts
#' once per distinct chain it carries.
#'
#' Two cohort differences the FCG export never presented, both of which would
#' otherwise put non-acyl tokens into a position set:
#'
#'   SE, SL   Sterol esters ("SE 28:1/18:1") have a sterol backbone as their
#'            first token, not an acyl chain; sulfonolipids ("SL 17:0;O/14:0")
#'            have base/N-acyl architecture that the FCG reference never
#'            assigned to a position set. Both classes are dropped.
#'   > 26 C   Later MS-DIAL exports annotate TG estolides as plain molecular
#'            species, e.g. TG(16:0_28:0_18:1), where the long token is an
#'            esterified branch rather than one acyl chain. Such tokens are
#'            dropped from the glycerolipid set while the species' genuine
#'            chains are kept. Sphingolipid positions are not filtered: C27-C30
#'            N-acyl and sphingoid chains are real.
#'
#' Neither affects the FCG lipidome (it has no SE or SL, and one > 26 C token,
#' in a sphingolipid), so the published result is reproduced either way.
#'
#' Base R only, as `scripts/core/lipid_classes.R`, which supplies the class
#' vocabulary used here.

CHAIN_SPHINGO <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")
CHAIN_SINGLE <- c("LPA", "LPC", "LPE", "LPG", "LPI", "LPS", "FA", "CE")
CHAIN_DROP_CLASSES <- c("SE", "SL")
CHAIN_MAX_GLYC_CARBONS <- 26L
CHAIN_MIN_SPECIES <- 5L

#' Canonical "CLASS(structure)" label from an MS-DIAL metabolite name.
#'
#' Identical to `wp1_canonical_lipid()` in scripts/core/cyp2c38_reference.R:
#' keep the final pipe segment (the molecular species, where the export gives
#' both a shorthand and a molecular species) and bracket the structure.
#' Already-canonical FCG names pass through unchanged.
chain_canonical_lipid <- function(raw_name) {
  label <- trimws(as.character(raw_name))
  label <- trimws(sub("^.*\\|", "", label))
  sub("^([^[:space:]()]+)[[:space:]]+(.+)$", "\\1(\\2)", label)
}

#' Strip modifiers and ether prefixes to the carbon:double-bond core.
chain_token_core <- function(x) sub("^[OP]-", "", sub("\\(.*$", "", sub(";.*$", "", x)))

#' Total carbons and double bonds of a species, summed over annotated chains.
#'
#' For a sum-composition name the single token already is the total, so this
#' matches `parse_lipid_name()` in scripts/core/structural_analysis.R.
chain_total_cd <- function(ids) {
  canon <- chain_canonical_lipid(ids)
  inner <- ifelse(grepl("\\(", canon), sub("^[^(]*\\((.*)\\)$", "\\1", canon), "")
  t(vapply(strsplit(inner, "[_/]"), function(x) {
    x <- chain_token_core(x[x != "0:0"])
    x <- x[grepl("^[0-9]+:[0-9]+$", x)]
    if (!length(x)) return(c(C = NA_real_, DB = NA_real_))
    c(C = sum(as.numeric(sub(":.*", "", x))), DB = sum(as.numeric(sub(".*:", "", x))))
  }, c(C = 0, DB = 0)))
}

#' Decompose a t-table into one row per (species, chain).
#'
#' @param ids Lipid names, raw or canonical.
#' @param t Moderated t per species.
#' @param fdr Adjusted p per species; carried through for point colouring only.
#' @param drop_classes Classes removed before decomposition.
#' @param max_glyc_carbons Longest token accepted as one glycerolipid chain.
#' @return list(long, species, counts, n_estolide_tokens_dropped).
chain_decompose <- function(ids, t, fdr = NA_real_,
                            drop_classes = CHAIN_DROP_CLASSES,
                            max_glyc_carbons = CHAIN_MAX_GLYC_CARBONS) {
  d <- data.frame(raw = as.character(ids), t = as.numeric(t), fdr = as.numeric(fdr),
                  stringsAsFactors = FALSE)
  d$ID <- chain_canonical_lipid(d$raw)
  d$cls <- sub("\\(.*$", "", d$ID)
  d$inner <- ifelse(grepl("\\(", d$ID), sub("^[^(]*\\((.*)\\)$", "\\1", d$ID), "")
  tok <- lapply(strsplit(d$inner, "[_/]"), function(x) x[x != "0:0"])
  d$n_tok <- lengths(tok)

  d$status <- ifelse(
    d$cls %in% drop_classes, "class excluded",
    ifelse(d$n_tok >= 2 & !(d$cls == "CL" & d$n_tok < 4), "chain-resolved",
           ifelse(d$n_tok == 1 & d$cls %in% CHAIN_SINGLE, "single chain", "no chain info")))

  keep <- d$status == "chain-resolved"
  res <- d[keep, ]
  tr <- tok[keep]
  long <- do.call(rbind, lapply(seq_len(nrow(res)), function(i) {
    is_sl <- res$cls[i] %in% CHAIN_SPHINGO
    data.frame(ID = res$ID[i], cls = res$cls[i], t = res$t[i], fdr = res$fdr[i],
               raw = tr[[i]], chain = chain_token_core(tr[[i]]),
               position = if (is_sl) c("sphingoid base", "N-acyl")
                          else rep("glycerolipid chain", length(tr[[i]])),
               stringsAsFactors = FALSE)
  }))
  stopifnot(all(grepl("^[0-9]+:[0-9]+$", long$chain)))

  n_before <- nrow(long)
  too_long <- long$position == "glycerolipid chain" &
    as.integer(sub(":.*", "", long$chain)) > max_glyc_carbons
  long <- long[!too_long, ]
  list(long = long, species = d, counts = table(d$status),
       n_estolide_tokens_dropped = n_before - nrow(long))
}

#' Per-chain rank-sum and signed-rank statistics within one position set.
#'
#' For each chain: two-sided Wilcoxon rank-sum of the t of species carrying it
#' against all other species in the set, one-sample Wilcoxon signed-rank of
#' those t against zero, and BH FDR over the chains of the set.
chain_stats <- function(long, set_name) {
  ref <- unique(long[, c("ID", "cls", "t")])
  out <- do.call(rbind, lapply(sort(unique(long$chain)), function(cc) {
    ids <- unique(long$ID[long$chain == cc])
    s <- ref[ref$ID %in% ids, ]
    o <- ref$t[!ref$ID %in% ids]
    data.frame(set = set_name, chain = cc, n_species = nrow(s),
               n_classes = length(unique(s$cls)),
               classes = paste(sort(unique(s$cls)), collapse = ";"),
               median_t = median(s$t), pct_female_biased = 100 * mean(s$t < 0),
               n_reference = nrow(ref),
               p_ranksum_vs_other = if (nrow(s) >= 2 && length(o) >= 2) wilcox.test(s$t, o)$p.value else NA,
               p_signedrank_vs_0 = if (nrow(s) >= 2) wilcox.test(s$t, mu = 0)$p.value else NA,
               stringsAsFactors = FALSE)
  }))
  out$fdr_ranksum <- p.adjust(out$p_ranksum_vs_other, "BH")
  out$fdr_signedrank <- p.adjust(out$p_signedrank_vs_0, "BH")
  out
}

#' All four position sets for one contrast, ordered as in figure_s11.R.
chain_table <- function(long, contrast = NA_character_) {
  st <- rbind(
    chain_stats(long, "any position"),
    chain_stats(long[long$position == "glycerolipid chain", ], "glycerolipid chain"),
    chain_stats(long[long$position == "N-acyl", ], "N-acyl"),
    chain_stats(long[long$position == "sphingoid base", ], "sphingoid base"))
  st$carbons <- as.integer(sub(":.*", "", st$chain))
  st$double_bonds <- as.integer(sub(".*:", "", st$chain))
  st <- st[order(st$set, st$carbons, st$double_bonds), ]
  if (!is.na(contrast)) st <- cbind(contrast = contrast, st)
  st
}
