#!/usr/bin/env Rscript
# Build the expanded lipid-structure enzyme panel from Gene Ontology.
#
#   Rscript scripts/maintenance/build_enzyme_panel_expanded.R            # writes the tracked files
#   Rscript scripts/maintenance/build_enzyme_panel_expanded.R --check    # rebuilds and compares only
#
# WHAT THIS PANEL IS, AND WHAT IT IS NOT.
# The 97-gene panel in enzyme_panel_97_list.csv was fixed before the analysis and the manuscript
# describes it that way. The expanded panel written here was defined afterwards, from a rule
# chosen in the knowledge of the results, in order to cover lipid-structure genes the 97 leave
# out - Sgms1, one of the five knockdown arms of Figure 3, among them. It is therefore not a
# prespecified list and must never be reported as one. Every row carries `in_original_97`, so any
# statistic can be read for the original panel, for the genes added here, or for the union.
#
# WHAT THE PANEL HAS TO EXPLAIN. The rule admits any enzyme that could feasibly have contributed to
# the structural sex differences of Figure 1, read off the repository rather than off the figure:
#   - Class abundance, Figure 1D (lipid_class_enrichment_gonadal.csv): TG, PI, PE and LPE higher
#     with testes (p 9.3e-06, 2.8e-05, 2.4e-04, 0.046) and Cer, HexCer, SM and ST higher with
#     ovaries (7.3e-18, 2.2e-11, 3.2e-10, 3.0e-05); the whole ranking is served, not only the
#     classes that clear a cut, because the criterion is feasibility.
#   - Within-class structure, Figures 1E-1H: total acyl chain length and double-bond number in SM,
#     BMP, PG and TG. PG's class-level enrichment is not significant (p = 0.40) and it is plotted
#     all the same, so the structural axes are served independently of class abundance.
# EP_BP_TERMS names the process terms that reach those features and records which feature each one
# serves. The bar is "could feasibly have contributed", not "is known to contribute": nothing is
# pruned on effect size, sex bias or expression, and expression is reported in the output table as
# a column rather than used as an entry criterion.
#
# THE INCLUSION RULE. A gene joins the expanded panel if either
#   (a) it is one of the 97 genes of the original panel (kept unconditionally, with its published
#       group), or
#   (b) it is annotated, in the mouse-native Gene Ontology sets of MSigDB collection M5, to at
#       least one of the biological-process terms of EP_BP_TERMS below, and, when that term is a
#       broad parent (more than EP_SPECIFIC_MAX annotated mouse genes), it also carries at least
#       one molecular-function annotation naming a lipid- or acyl-substrate catalytic or lipid-
#       transport activity. The molecular-function screen is what keeps the tricarboxylic-acid,
#       AMP-kinase and glutathione-transferase genes that the broad parents also carry out of a
#       panel of lipid enzymes; terms at or below EP_SPECIFIC_MAX are specific enough to stand
#       without it.
# A gene takes the group of the SMALLEST listed biological-process term it belongs to, ties broken
# by the lower GO identifier, so that a specific step always decides over a parent. The 97 keep
# their published group instead, which the rule would change for 26 of them: both conventions are
# visible through `in_original_97`.
#
# The molecular-function screen is itself a rule over term names rather than a typed list: a term
# qualifies when its name contains a lipid or acyl substrate word and an enzyme-class word, is not
# a binding, regulator, receptor or protein-acylation term, and is annotated to at most
# EP_MF_MAX mouse genes, which excludes parents such as acyltransferase activity (734 genes) that
# would otherwise admit the protein acyltransferases. The qualifying terms are written out beside
# the panel so the screen can be read rather than re-derived.
#
# The annotation release is recorded in both output files. Packages: msigdbr.

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))

EP_DIR <- "data/RNA/enzyme_panel"
EP_ORIGINAL <- file.path(EP_DIR, "enzyme_panel_97_list.csv")
EP_OUT_LIST <- file.path(EP_DIR, "enzyme_panel_expanded_list.csv")
EP_OUT_TERMS <- file.path(EP_DIR, "enzyme_panel_expanded_go_terms.csv")

EP_SPECIFIC_MAX <- 25L
EP_MF_MAX <- 60L

# The biological-process terms, the structural property each one assigns a gene to, and the
# feature of Figure 1 it is in the panel to reach.
EP_BP_TERMS <- rbind(
  data.frame(go = "GO:0006633", group = "De novo synthesis",
             feature = "1D, 1E-1H: the acyl chains every measured class is built from"),
  data.frame(go = c("GO:0030497", "GO:0019367", "GO:0042761", "GO:0000038"),
             group = "Elongation cycle",
             feature = "1E-1H: total acyl chain length in SM, BMP, PG and TG"),
  data.frame(go = "GO:0006636", group = "Desaturation",
             feature = "1E-1H: double-bond number in SM, BMP, PG and TG"),
  data.frame(go = c("GO:0006637", "GO:0071616"), group = "Acyl-CoA pool",
             feature = "1E-1H: which activated acyl chain is available to every esterification"),
  data.frame(go = c("GO:0030148", "GO:0030149", "GO:0046513", "GO:0046514", "GO:0006678",
                    "GO:0006682", "GO:0046477"),
             group = "Sphingoid base and N-acyl length",
             feature = "1D: Cer, HexCer and SM abundance; 1E: SM chain length and saturation"),
  data.frame(go = c("GO:0006661", "GO:0006646", "GO:0006656", "GO:0006658", "GO:0006655",
                    "GO:0046471", "GO:0046473", "GO:0006686", "GO:0006685", "GO:0046474",
                    "GO:0046485"),
             group = "Head group and backbone",
             feature = "1D: PI, PE, PC, PS and SM abundance; 1F-1G: PG and the route from PG to BMP"),
  data.frame(go = c("GO:0046460", "GO:0046461", "GO:0019433", "GO:0006640", "GO:0052651"),
             group = "Storage and mobilisation",
             feature = "1D: TG abundance; 1H: TG chain length and saturation"),
  data.frame(go = c("GO:0036151", "GO:0036152", "GO:0036150", "GO:0035965", "GO:0046475",
                    "GO:0034638"),
             group = "Phospholipid remodelling",
             feature = "1D: LPE abundance; 1E-1H: within-class acyl composition set by reacylation"))

EP_MF_SUBSTRATE <- paste0("(ACYL|FATTY|LIPID|CERAMIDE|SPHING|PHOSPHATIDY|GLYCERO|CHOLINE_PHOSPH",
                          "|PALMITOY|STEAROY|OLEOY|CARDIOLIPIN|CDP_ALCOHOL|GALACTOSYLTRANSFERASE",
                          "|GLUCOSYLTRANSFERASE|THIOLESTER|THIOESTER)")
EP_MF_ENZYME <- paste0("(TRANSFERASE|HYDROLASE|OXIDOREDUCTASE|LYASE|LIGASE|ISOMERASE|SYNTHASE",
                       "|SYNTHETASE|KINASE_ACTIVITY|PHOSPHATASE|REDUCTASE|DESATURASE|ESTERASE",
                       "|LIPASE|CYCLASE|DEHYDROGENASE|OXIDASE|DEHYDRATASE|HYDRATASE|AMIDOHYDROLASE",
                       "|PHOSPHODIESTERASE|ELONGASE|CARBOXYLASE|PHOSPHOTRANSFERASE",
                       "|TRANSPORTER_ACTIVITY)")
EP_MF_EXCLUDE <- paste0("(BINDING|INHIBITOR|ACTIVATOR|REGULATOR|RECEPTOR|PROTEIN_CYSTEINE",
                        "|PROTEIN_N_ACYL|AMINOACYL|TRNA|DEACYLASE_ACTIVITY$|HISTONE|LYSINE)")
# Three further activity classes, added because the elongation-cycle reductases, the sphingolipid
# and plasmanyl desaturases and the acetyl-CoA carboxylases of the original panel carry no term
# that names their lipid substrate; without them the screen would admit no analogue of Tecr,
# Degs1 or Acaca.
EP_MF_EXTRA <- c(
  paste0("GOMF_OXIDOREDUCTASE_ACTIVITY_ACTING_ON_PAIRED_DONORS_WITH_OXIDATION_OF_A_PAIR_OF_",
         "DONORS_RESULTING_IN_THE_REDUCTION_OF_MOLECULAR_OXYGEN_TO_TWO_MOLECULES_OF_WATER"),
  "GOMF_OXIDOREDUCTASE_ACTIVITY_ACTING_ON_THE_CH_CH_GROUP_OF_DONORS_NAD_OR_NADP_AS_ACCEPTOR",
  "GOMF_LIGASE_ACTIVITY_FORMING_CARBON_CARBON_BONDS")

ep_msigdb <- function(subcollection) {
  d <- msigdbr::msigdbr(species = "Mus musculus", db_species = "MM", collection = "M5",
                        subcollection = subcollection)
  as.data.frame(d[, c("gene_symbol", "gs_name", "gs_exact_source", "db_version")],
                stringsAsFactors = FALSE)
}

ep_build <- function() {
  bp <- ep_msigdb("GO:BP")
  mf <- ep_msigdb("GO:MF")
  release <- unique(c(bp$db_version, mf$db_version))
  stopifnot("the two Gene Ontology sub-collections are from different releases" = length(release) == 1L)

  mf_size <- tapply(mf$gene_symbol, mf$gs_name, function(x) length(unique(x)))
  named <- names(mf_size)
  qualifies <- grepl(EP_MF_SUBSTRATE, named) & grepl(EP_MF_ENZYME, named) &
    !grepl(EP_MF_EXCLUDE, named)
  mf_keep <- sort(union(named[qualifies & mf_size <= EP_MF_MAX], EP_MF_EXTRA))
  stopifnot("a named extra molecular-function term is not in this release" = all(EP_MF_EXTRA %in% named))
  lipid_enzyme <- unique(mf$gene_symbol[mf$gs_name %in% mf_keep])

  terms <- EP_BP_TERMS
  bp_rows <- unique(bp[bp$gs_exact_source %in% terms$go, c("gene_symbol", "gs_name", "gs_exact_source")])
  stopifnot("a listed biological-process term is not in this release" =
              setequal(unique(bp_rows$gs_exact_source), terms$go))
  size <- table(bp_rows$gs_exact_source)
  terms$term_genes <- as.integer(size[terms$go])
  terms$term_name <- bp_rows$gs_name[match(terms$go, bp_rows$gs_exact_source)]
  terms$specific <- terms$term_genes <= EP_SPECIFIC_MAX

  bp_rows$term_genes <- terms$term_genes[match(bp_rows$gs_exact_source, terms$go)]
  bp_rows$specific <- bp_rows$term_genes <= EP_SPECIFIC_MAX
  bp_rows$group <- terms$group[match(bp_rows$gs_exact_source, terms$go)]
  bp_rows <- bp_rows[bp_rows$specific | bp_rows$gene_symbol %in% lipid_enzyme, ]
  bp_rows <- bp_rows[order(bp_rows$gene_symbol, bp_rows$term_genes, bp_rows$gs_exact_source), ]
  chosen <- bp_rows[!duplicated(bp_rows$gene_symbol), ]
  chosen$group <- terms$group[match(chosen$gs_exact_source, terms$go)]

  original <- utils::read.csv(EP_ORIGINAL, stringsAsFactors = FALSE)
  stopifnot(nrow(original) == 97L, !anyDuplicated(original$gene))

  genes <- sort(union(original$gene, chosen$gene_symbol))
  in_original <- genes %in% original$gene
  group <- ifelse(in_original, original$group[match(genes, original$gene)],
                  chosen$group[match(genes, chosen$gene_symbol)])
  k <- match(genes, chosen$gene_symbol)

  panel <- data.frame(
    gene = genes,
    group = group,
    in_original_97 = in_original,
    selection = ifelse(in_original, "original panel",
                       ifelse(chosen$specific[k], "GO specific term", "GO parent term with lipid enzyme activity")),
    go_term = ifelse(in_original, NA_character_, chosen$gs_exact_source[k]),
    go_term_name = ifelse(in_original, NA_character_, chosen$gs_name[k]),
    go_term_genes = ifelse(in_original, NA_integer_, chosen$term_genes[k]),
    lipid_enzyme_activity = genes %in% lipid_enzyme,
    annotation_release = release,
    stringsAsFactors = FALSE)

  stopifnot("the expanded panel lost a gene of the original 97" = sum(panel$in_original_97) == 97L,
            "Sgms1 is missing from the expanded panel" = "Sgms1" %in% panel$gene,
            !anyDuplicated(panel$gene), !anyNA(panel$group))

  terms$kind <- "biological process"
  terms$role <- ifelse(terms$specific, "admits its genes on its own",
                       "admits only genes with a lipid enzyme activity")
  mf_tab <- data.frame(go = NA_character_, group = NA_character_,
                       term_genes = as.integer(mf_size[mf_keep]), term_name = mf_keep,
                       specific = NA, kind = "molecular function",
                       feature = "screen only: admits a gene from a broad process term",
                       role = "lipid enzyme activity screen", stringsAsFactors = FALSE)
  mf_tab$go <- unique(mf[, c("gs_name", "gs_exact_source")])$gs_exact_source[
    match(mf_keep, unique(mf[, c("gs_name", "gs_exact_source")])$gs_name)]
  cols <- c("kind", "go", "term_name", "term_genes", "group", "figure1_feature", "role")
  terms$figure1_feature <- terms$feature
  mf_tab$figure1_feature <- mf_tab$feature
  out_terms <- rbind(terms[cols], mf_tab[cols])
  out_terms$annotation_release <- release
  out_terms <- out_terms[order(out_terms$kind, out_terms$term_genes, out_terms$go), ]
  list(panel = panel, terms = out_terms, release = release)
}

ep_write <- function(built, check) {
  report <- function(path, value) {
    tmp <- tempfile(fileext = ".csv")
    utils::write.csv(value, tmp, row.names = FALSE, na = "")
    same <- file.exists(path) && identical(readLines(tmp, warn = FALSE), readLines(path, warn = FALSE))
    if (check) {
      message(sprintf("%s: %s", path, if (same) "unchanged" else "WOULD CHANGE"))
    } else if (!same) {
      file.copy(tmp, path, overwrite = TRUE)
      message("Wrote ", path)
    } else {
      message(path, ": unchanged")
    }
    unlink(tmp)
    same
  }
  same <- c(report(EP_OUT_LIST, built$panel), report(EP_OUT_TERMS, built$terms))
  invisible(all(same))
}

run_build_enzyme_panel_expanded <- function(args = commandArgs(TRUE)) {
  check <- identical(args, "--check")
  if (!check && length(args) > 0L)
    stop("Rscript scripts/maintenance/build_enzyme_panel_expanded.R [--check]", call. = FALSE)
  built <- ep_build()
  message(sprintf("MSigDB mouse Gene Ontology release %s", built$release))
  message(sprintf("Expanded panel: %d genes, of which %d are the original panel and %d are new",
                  nrow(built$panel), sum(built$panel$in_original_97), sum(!built$panel$in_original_97)))
  print(table(built$panel$group, ifelse(built$panel$in_original_97, "original", "added")))
  same <- ep_write(built, check)
  if (check && !same) stop("The tracked expanded panel is not what the rule now produces.", call. = FALSE)
  invisible(built)
}

if (sys.nframe() == 0L) run_build_enzyme_panel_expanded()
