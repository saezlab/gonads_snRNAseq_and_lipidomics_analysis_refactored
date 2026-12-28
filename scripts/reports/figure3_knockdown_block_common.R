# Shared readers and the block preview page for the Figure 3 knockdown-block candidates.
#
# The candidate scripts figure3_knockdown_block_*.R each draw one alternative arrangement of the
# material Figure 3 carries in panels D, E, F and G. They are candidates: nothing here is referenced
# by the manuscript index or by the main-figure layout, and the live Figure 3 panels are untouched.
#
# WHAT THIS FILE PROVIDES.
#   fkb_arms()        the siRNA arms, the gene each one depletes, and that gene's gonadal colour.
#   fkb_effects()     the per-lipid knockdown t of every arm, over the lipid classes the figure
#                     draws, with the named set memberships attached.
#   fkb_tests()       the named rank-sum tests, as the release table saves them.
#   fkb_efficiency()  the target-expression read-out behind the knockdown efficiency panel.
#   fkb_chain()       the median knockdown effect by N-acyl chain length, per arm.
#   fkb_abundance()   the abundance of the sphingolipids of each N-acyl length, per well.
#   fkb_block()       a preview page: several panels placed at absolute page points with their
#                     letters, so that a candidate can be judged over the whole area D-G occupies
#                     rather than one panel at a time.
#
# EVERY VALUE IS READ FROM THE RELEASE TABLES. Set membership is rebuilt from the saved member list
# and asserted against the set sizes the same table records, so a candidate cannot mark a different
# set from the one its p value belongs to.
#
# THE ARM NAMES. The arm ordered against Elovl3 depletes Elovl1 and is reported as an Elovl1
# knockdown; the readers below carry both names and the panels print only the reported one.

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

FKB_S02 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression"
FKB_S03 <- "results/current/03_gonadal_sex_biased_regulatory_circuitry"
FKB_KD  <- file.path(FKB_S03, "in_vitro_validation/enzyme_knockdown")
FKB_CS  <- file.path(FKB_S03, "in_vitro_validation/chain_specificity/tables")

FKB_FEMALE <- unname(GONADAL_COLORS[["Ovaries"]])
FKB_MALE   <- unname(GONADAL_COLORS[["Testes"]])
FKB_GREY   <- "grey55"      # an arm whose gene carries no hepatocyte gonadal bias
FKB_BG     <- "grey82"      # the background cloud
FKB_MIN_SPECIES <- 5L       # a lipid class is drawn when it carries at least this many species

# ordered name -> reported name, in the order the panels read
FKB_ARMS <- c(Cers6 = "Cers6", Elovl3 = "Elovl1", Sgms1 = "Sgms1", Scd1 = "Scd1",
              Elovl6 = "Elovl6")

# The lipid sets, named exactly as prespecified_chain_tests.csv names their tests.
FKB_TEST <- c(
  "C16:0 N-acyl sphingolipids vs other N-acyl-resolved sphingolipids",
  "SM vs all other lipids",
  "Chain-resolved glycerolipids carrying 16:1 or 18:1 vs other chain-resolved glycerolipids",
  "C24+ N-acyl sphingolipids vs other N-acyl-resolved sphingolipids")
# short names for the page, and the line breaks they take in a strip
FKB_SET_SHORT <- c("C16:0 N-acyl sphingolipid", "Sphingomyelin",
                   "Glycerolipid with 16:1 or 18:1", "C24+ N-acyl sphingolipid")
names(FKB_SET_SHORT) <- FKB_TEST

## ---- the arms ---------------------------------------------------------------

# The gonadal colour of an arm is the sign of the depleted gene's own hepatocyte gonadal logFC, read
# from the saved fit, as Figures 3D to 3F read it. A gene with no significant bias is drawn grey.
fkb_arms <- function(arms = FKB_ARMS, dir_S02 = FKB_S02) {
  ttop <- utils::read.csv(file.path(dir_S02, "pseudobulk/ttop_full_long.csv"),
                          stringsAsFactors = FALSE)
  ttop <- ttop[ttop$cell_type == "Hepatocytes" & ttop$contrast == "Testes vs Ovaries" &
                 ttop$gene %in% unname(arms), ]
  ttop <- ttop[match(unname(arms), ttop$gene), ]
  stopifnot("an arm has no hepatocyte gonadal fit" = nrow(ttop) == length(arms))
  biased <- !is.na(ttop$adj.P.Val) & ttop$adj.P.Val < .05
  out <- data.frame(ordered = names(arms), reported = unname(arms), logFC = ttop$logFC,
                    adj.P.Val = ttop$adj.P.Val, sex_biased = biased,
                    colour = ifelse(!biased, FKB_GREY,
                                    ifelse(ttop$logFC < 0, FKB_FEMALE, FKB_MALE)),
                    stringsAsFactors = FALSE)
  out$reported <- factor(out$reported, levels = unname(arms))
  out
}

## ---- the lipid effects -------------------------------------------------------

# The member lists are written "; "-separated. Several lipid names carry a semicolon of their own
# (the ";O2" of a sphingoid base), so the separator is the semicolon AND the space, and the rebuilt
# membership is asserted against the set size the same row records.
fkb_members <- function(text, n_set) {
  members <- trimws(strsplit(text, "; ", fixed = TRUE)[[1L]])
  stopifnot("a set member list does not hold the number of members its row records" =
              length(members) == n_set)
  members
}

# The table tests every arm against every set, and the C16:0 set is claimed by two targets -
# Cers6, which makes that species, and Sgms1, which does not and is expected to leave it alone. So
# the table is five arms by five (set, target) cells, not by four sets. A cell is "own" where the
# arm is the set's target; of the five own cells four were named with the design and the C24+ set
# of the Elovl1 arm came later, and the table's own `prespecified` column says which is which. That
# column is the saved table's own field name and is left as it stands; the prose does not repeat the
# claim, because several of this paper's choices were revised once the results were in.
fkb_tests <- function(dir_kd = FKB_KD, model = "primary_blocked") {
  pre <- utils::read.csv(file.path(dir_kd, "tables/prespecified_chain_tests.csv"),
                         stringsAsFactors = FALSE)
  pre <- pre[pre$model == model, ]
  cells <- unique(pre[c("test", "test_target")])
  stopifnot("the chain-test table is not every arm by every set" =
              nrow(pre) == length(FKB_ARMS) * nrow(cells),
            "the chain-test table names a test this file does not know" =
              setequal(pre$test, FKB_TEST),
            "an arm of the chain-test table is not one of the knockdown arms" =
              setequal(pre$sirna, names(FKB_ARMS)),
            "a set of the chain-test table has no target among the arms" =
              all(cells$test_target %in% names(FKB_ARMS)))
  pre$reported <- factor(unname(FKB_ARMS[pre$sirna]), levels = unname(FKB_ARMS))
  pre$target <- factor(unname(FKB_ARMS[pre$test_target]), levels = unname(FKB_ARMS))
  pre$set <- unname(FKB_SET_SHORT[pre$test])
  pre$own <- pre$sirna == pre$test_target
  pre$shift <- pre$median_t_set - pre$median_t_reference
  pre[order(pre$reported, match(pre$test, FKB_TEST)), ]
}

# Every arm's per-lipid knockdown t over the classes the figure draws, with one logical column per
# named set. Table S15 is the fit; the classes drawn are those carrying FKB_MIN_SPECIES
# species or more, which is the rule the saved enzyme_knockdown_class_survey point file already follows.
fkb_effects <- function(dir_kd = FKB_KD) {
  s15 <- utils::read.csv(file.path(dir_kd, "tables/TableS15_enzyme_knockdown_lipid_effects.csv"),
                         stringsAsFactors = FALSE)
  msp_require(s15, c("lipid", "sirna", "t", "lipid_class"))
  stopifnot("Table S15 does not hold the five knockdown arms" =
              setequal(s15$sirna, names(FKB_ARMS)),
            "Table S15 does not test every lipid in every arm" =
              length(unique(table(s15$sirna))) == 1L)
  per_class <- table(s15$lipid_class[s15$sirna == names(FKB_ARMS)[1L]])
  drawn <- names(per_class)[per_class >= FKB_MIN_SPECIES]
  d <- s15[s15$lipid_class %in% drawn, c("lipid", "sirna", "t", "lipid_class")]
  d$reported <- factor(unname(FKB_ARMS[d$sirna]), levels = unname(FKB_ARMS))
  ## classes ordered by the number of species they carry, as the class survey orders them
  d$lipid_class <- factor(d$lipid_class, levels = names(sort(per_class[drawn], decreasing = TRUE)))

  pre <- fkb_tests(dir_kd)
  for (test in FKB_TEST) {
    row <- pre[pre$test == test, ][1L, ]
    members <- fkb_members(row$set_members, row$n_set)
    d[[unname(FKB_SET_SHORT[test])]] <- d$lipid %in% members
  }
  ## The sets are defined over all 758 fitted lipids; a member in a class too small to draw is not
  ## drawn, so the drawn count is reported rather than assumed equal to the tested count.
  attr(d, "drawn_classes") <- levels(d$lipid_class)
  attr(d, "species") <- length(unique(d$lipid))
  d
}

## ---- set and reference membership --------------------------------------------

# The four tests, as the rules that build them: which species are in the set and which are in the
# reference it was compared with. The predicates are those of ekd_tests() in
# scripts/core/validation_enzyme_kd.R, written over the chain annotation that script's own
# ekd_chains() produces, and every set and reference built here is checked against the size,
# median and p the saved table records. A drift in either copy therefore stops the run rather than
# drawing an interval against a reference the p does not belong to.
FKB_SPECS <- list(
  list(test = FKB_TEST[1L],
       set = function(a) a$n_acyl_resolved & a$n_acyl_chain == "16:0",
       reference = function(a) a$n_acyl_resolved & a$n_acyl_chain != "16:0"),
  list(test = FKB_TEST[2L],
       set = function(a) a$lipid_class == "SM",
       reference = function(a) a$lipid_class != "SM"),
  list(test = FKB_TEST[3L],
       set = function(a) a$glycerolipid_chains_resolved & a$carries_16_1_or_18_1,
       reference = function(a) a$glycerolipid_chains_resolved & !a$carries_16_1_or_18_1),
  list(test = FKB_TEST[4L],
       set = function(a) a$n_acyl_resolved & a$n_acyl_carbons >= 24L,
       reference = function(a) a$n_acyl_resolved & a$n_acyl_carbons < 24L))

fkb_memberships <- function(dir_kd = FKB_KD) {
  if (!exists("ekd_chains", mode = "function")) source("scripts/core/validation_enzyme_kd.R")
  s15 <- utils::read.csv(file.path(dir_kd, "tables/TableS15_enzyme_knockdown_lipid_effects.csv"),
                         stringsAsFactors = FALSE)
  lipids <- unique(s15$lipid)
  a <- ekd_chains(lipids)
  saved <- fkb_tests(dir_kd)
  out <- do.call(rbind, lapply(FKB_SPECS, function(spec) {
    in_set <- spec$set(a) %in% TRUE
    in_ref <- spec$reference(a) %in% TRUE
    stopifnot("a species is in both a set and its reference" = !any(in_set & in_ref))
    do.call(rbind, lapply(names(FKB_ARMS), function(arm) {
      e <- s15[s15$sirna == arm, ]
      e <- e[match(lipids, e$lipid), ]
      row <- saved[saved$sirna == arm & saved$test == spec$test, ][1L, ]
      stopifnot("a rebuilt set is not the size the test table records" =
                  sum(in_set) == row$n_set && sum(in_ref) == row$n_reference,
                "a rebuilt set does not have the median the test table records" =
                  abs(stats::median(e$t[in_set]) - row$median_t_set) < 1e-9 &&
                  abs(stats::median(e$t[in_ref]) - row$median_t_reference) < 1e-9)
      data.frame(sirna = arm, reported = row$reported, test = spec$test, set = row$set,
                 lipid = c(lipids[in_set], lipids[in_ref]),
                 t = c(e$t[in_set], e$t[in_ref]),
                 role = rep(c("set", "reference"), c(sum(in_set), sum(in_ref))),
                 stringsAsFactors = FALSE)
    }))
  }))
  out$set <- factor(out$set, levels = unname(FKB_SET_SHORT))
  out
}

# The drawn species arranged by named set: one row per species per set it belongs to, per
# arm, and a pooled column for the species in none of the sets. A species in two sets appears in
# both, which is what the tests do with it.
FKB_POOLED <- "All other lipids"

fkb_set_long <- function(effects = fkb_effects(), order = c(unname(FKB_SET_SHORT), FKB_POOLED)) {
  sets <- intersect(order, names(effects))
  in_any <- Reduce(`|`, effects[sets])
  d <- do.call(rbind, c(lapply(sets, function(s) {
      rows <- effects[effects[[s]], c("lipid", "reported", "t", "lipid_class")]
      rows$set <- s
      rows
    }), list({
      rows <- effects[!in_any, c("lipid", "reported", "t", "lipid_class")]
      rows$set <- FKB_POOLED
      rows
    })))
  d$set <- factor(d$set, levels = order)
  d
}

## ---- the other two read-outs -------------------------------------------------

# Target expression per arm, max-normalised, as Figure 3D reads it.
fkb_efficiency <- function(arms = FKB_ARMS) {
  rna <- assay_csb_counts(
    "data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv",
    ## the conditions in the order the count matrix's replicate blocks run
    "CSB334", c("Neg2", sort(names(arms))))
  cpm <- t(t(rna$counts) / colSums(rna$counts)) * 1e6
  out <- dplyr::bind_rows(lapply(names(arms), function(ordered) {
    gene <- unname(arms[[ordered]])
    row <- which(rna$gene == gene)
    stopifnot("an arm's reported gene is not in the CSB334 matrix" = length(row) == 1L)
    selected <- rna$metadata$condition %in% c("Neg2", ordered)
    stopifnot("an arm is not four control and four knockdown wells" = sum(selected) == 8L)
    values <- as.numeric(cpm[row, selected])
    data.frame(reported = factor(gene, levels = unname(arms)),
               group = factor(ifelse(rna$metadata$condition[selected] == "Neg2", "Ctrl", "KD"),
                              levels = c("Ctrl", "KD")),
               cpm = values, scaled = values / max(values), stringsAsFactors = FALSE)
  }))
  out
}

fkb_chain <- function(dir_cs = FKB_CS) {
  chain <- utils::read.csv(file.path(dir_cs, "knockdown_sex_effect_by_nacyl_chain.csv"),
                           stringsAsFactors = FALSE)
  msp_require(chain, c("C", "sirna", "median_t", "n"))
  stopifnot("the chain-length table does not hold the five knockdown arms" =
              setequal(chain$sirna, names(FKB_ARMS)),
            "a chain length is drawn from fewer than three species" = all(chain$n >= 3))
  chain$reported <- factor(unname(FKB_ARMS[chain$sirna]), levels = unname(FKB_ARMS))
  chain
}

# Sphingolipid abundance by N-acyl chain length, one value per well: the mean log2 TIC-normalised
# abundance of the species of that length, over the lengths that carry FKB_CHAIN_MIN_SPECIES species
# or more. The wells are those of the control siRNA and of the arms asked for. The lipid matrix, its
# exclusions and the chain annotation are the ones Table S15 was fitted on, and the difference between
# an arm's mean and the control's is asserted against the mean logFC of the same species in that table:
# the design is balanced, so the two are the same number.
FKB_CHAIN_MIN_SPECIES <- 3L
FKB_CHAIN_LENGTHS <- c(14L, 16L, 18L, 20L, 22:26)
FKB_CHAIN_SPECIES <- c(3L, 11L, 6L, 9L, 18L, 5L, 31L, 4L, 9L)
FKB_WELLS <- 4L

fkb_abundance <- function(arms = FKB_ARMS, dir_kd = FKB_KD) {
  if (!exists("ekd_merge", mode = "function")) source("scripts/core/validation_enzyme_kd.R")
  paths <- ekd_inputs()
  samples <- utils::read.csv(paths[["samples"]], stringsAsFactors = FALSE)
  y <- ekd_merge(paths, samples)$y
  chains <- ekd_chains(rownames(y))
  carbons <- ifelse(chains$n_acyl_resolved, chains$n_acyl_carbons, NA_integer_)
  counts <- table(carbons)
  counts <- counts[counts >= FKB_CHAIN_MIN_SPECIES]
  stopifnot("the N-acyl lengths carrying three species or more have changed" =
              identical(as.integer(names(counts)), FKB_CHAIN_LENGTHS),
            "an N-acyl length no longer carries the number of species it did" =
              identical(as.integer(counts), FKB_CHAIN_SPECIES))
  s15 <- utils::read.csv(file.path(dir_kd, "tables/TableS15_enzyme_knockdown_lipid_effects.csv"),
                         stringsAsFactors = FALSE)
  selected <- samples[samples$sirna %in% c("Neg2", names(arms)), ]
  out <- do.call(rbind, lapply(FKB_CHAIN_LENGTHS, function(k) {
    species <- which(carbons == k)
    data.frame(sirna = selected$sirna,
      depleted_gene = ifelse(selected$sirna == "Neg2", "none", unname(arms[selected$sirna])),
      sample_id = selected$sample_id, replicate_block = selected$replicate_block,
      n_acyl_carbons = k, n_species = length(species),
      mean_log2_abundance = unname(colMeans(y[species, selected$sample_id, drop = FALSE])),
      stringsAsFactors = FALSE)
  }))
  stopifnot("an arm is not four wells at every N-acyl length" =
              all(table(out$sirna, out$n_acyl_carbons) == FKB_WELLS),
            "an arm of the abundance table is missing" =
              setequal(out$sirna, c("Neg2", names(arms))))
  means <- tapply(out$mean_log2_abundance, list(out$sirna, out$n_acyl_carbons), mean)
  for (arm in names(arms)) {
    e <- s15[s15$sirna == arm, ]
    fitted <- vapply(FKB_CHAIN_LENGTHS, function(k)
      mean(e$logFC[match(chains$lipid[which(carbons == k)], e$lipid)]), 0)
    stopifnot("an abundance difference is not the mean logFC of Table S15" =
                max(abs(means[arm, ] - means["Neg2", ] - fitted)) < 1e-6)
  }
  out
}

fkb_sex_chain <- function(dir_cs = FKB_CS) {
  chain <- utils::read.csv(file.path(dir_cs, "fcg_sex_effect_by_nacyl_chain.csv"),
                           stringsAsFactors = FALSE)
  stopifnot(identical(names(chain), c("C", "median_t", "n", "bias")), all(chain$n >= 3))
  chain
}

## ---- the preview page --------------------------------------------------------

FKB_LETTER_PT <- 12      # Arial Bold, as the main figures set their panel letters
FKB_LETTER_DROP <- 2.835 # pt from a panel's top edge down to its letter's baseline

# items: a list of list(plot, letter, x, y, w, h) in page points, the origin at the top left.
# The panels are passed through the same reference-line and type rules manuscript_panel_graphics()
# applies, so the preview prints what the panel PDFs print.
fkb_block <- function(items, file, width_pt, height_pt, bg = "white") {
  stopifnot(length(items) > 0L)
  for (it in items)
    stopifnot("a candidate panel runs past the block page" =
                it$x >= 0 && it$y >= 0 && it$x + it$w <= width_pt + 1e-9 &&
                it$y + it$h <= height_pt + 1e-9)
  manuscript_panel_pdf(file, width_pt / 72, height_pt / 72, bg = bg)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  for (it in items) {
    grid::pushViewport(grid::viewport(
      x = grid::unit(it$x, "bigpts"), y = grid::unit(height_pt - it$y, "bigpts"),
      width = grid::unit(it$w, "bigpts"), height = grid::unit(it$h, "bigpts"),
      just = c("left", "top")))
    drawn <- msp_reference_lines_on_top(it$plot)
    grid::grid.draw(if (inherits(drawn, "patchwork")) patchwork::patchworkGrob(drawn) else
      ggplot2::ggplotGrob(drawn))
    grid::popViewport()
    if (!is.null(it$letter) && nzchar(it$letter))
      grid::grid.text(it$letter, x = grid::unit(it$x, "bigpts"),
        y = grid::unit(height_pt - it$y - FKB_LETTER_DROP, "bigpts"),
        just = c("left", "bottom"),
        gp = grid::gpar(fontfamily = manuscript_panel_font, fontface = "bold",
                        fontsize = FKB_LETTER_PT))
  }
  invisible(file)
}

# The schematic Figure 3C draws, as a ggplot, so that a preview can show the block as a whole.
fkb_design_panel <- function() {
  ekds_panel(ekds_numbers())$plot
}

# The knockdown efficiency read-out, in the box idiom Figures 3D and 4E share. Rebuilt here from the
# same counts and the same shared helper rather than taken from the live panel, so that a candidate
# preview can show the whole block without reaching into another producer's script.
fkb_efficiency_panel <- function(arms = fkb_arms(), efficiency = fkb_efficiency()) {
  d <- efficiency[efficiency$reported %in% arms$reported, ]
  d$facet <- droplevels(factor(d$reported, levels = levels(arms$reported)))
  tests <- d |>
    dplyr::group_by(facet) |>
    dplyr::summarise(p_value = stats::wilcox.test(scaled ~ group, exact = FALSE)$p.value,
                     .groups = "drop") |>
    dplyr::mutate(label = sprintf("p = %.2f", p_value))
  colours <- stats::setNames(arms$colour, as.character(arms$reported))[levels(d$facet)]
  panel <- assay_scaled_box(d, tests, colours, "**Target** expression<br>(max-normalised)",
                            81.5, 67.0, italic = TRUE)
  panel$plot + msp_markdown_titles("y") +
    ggplot2::theme(strip.text = ggtext::element_markdown(
      size = 7, margin = ggplot2::margin(.5, 0, 0, 0, "mm")))
}

# The median knockdown effect by N-acyl chain length, with the in vivo gonadal sex effect over it,
# as the chain panel draws them. `named` is the arm drawn in colour; the rest go in pale grey.
fkb_chain_panel <- function(arms = fkb_arms(), named = "Cers6", chain = fkb_chain(),
                            sex = fkb_sex_chain()) {
  stopifnot("the highlighted chain arm is not one of the arms" = named %in% arms$reported)
  colour <- arms$colour[arms$reported == named]
  fs <- 7 / ggplot2::.pt
  x_range <- range(c(sex$C, chain$C))
  breaks <- seq(14, 26, 2)
  top <- ggplot2::ggplot(sex, ggplot2::aes(C, median_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey50") +
    ggplot2::geom_line(linewidth = .35, colour = "grey45") +
    ggplot2::geom_point(ggplot2::aes(colour = bias), shape = 16, size = 1.4) +
    ggplot2::scale_colour_manual(values = c(Male = FKB_MALE, Female = FKB_FEMALE), guide = "none") +
    ggplot2::annotate("text", x = 26, y = c(-14.2, -17.4), hjust = 1, size = fs,
      family = manuscript_panel_font, label = c("Male-biased", "Female-biased"),
      colour = c(FKB_MALE, FKB_FEMALE)) +
    ggplot2::scale_x_continuous(limits = x_range, breaks = breaks) +
    ggplot2::scale_y_continuous(limits = c(-18, 8), breaks = c(-15, -10, -5, 0, 5),
                                labels = msp_sparse_labels(c(-15, 0, 5))) +
    ggplot2::labs(x = NULL, y = "**Sex** effect in vivo<br>(median t)") +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(), axis.line.x = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, 2, .5, 2, "mm"))
  other <- chain[chain$reported != named, ]
  lead <- chain[chain$reported == named, ]
  bottom <- ggplot2::ggplot(chain, ggplot2::aes(C, median_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .3, colour = "grey35") +
    ggplot2::geom_line(data = other, ggplot2::aes(group = reported), linewidth = .3,
                       colour = "grey82") +
    ggplot2::geom_line(data = lead, linewidth = .45, colour = colour) +
    ggplot2::geom_point(data = lead, shape = 16, size = 1.4, colour = colour) +
    ggplot2::annotate("segment", x = 14.1, xend = 15.5, y = 15, yend = 15, colour = colour,
                      linewidth = .45) +
    ggplot2::annotate("text", x = 15.9, y = 15, hjust = 0, size = fs,
      family = manuscript_panel_font, colour = colour, fontface = "italic", label = named) +
    ggplot2::scale_x_continuous(limits = x_range, breaks = breaks) +
    ggplot2::scale_y_continuous(limits = c(-15, 16.5), breaks = seq(-10, 10, 5),
                                labels = msp_sparse_labels(c(-10, 0, 10))) +
    ggplot2::labs(x = "N-acyl chain length (carbons)", y = "**Knockdown** effect<br>(median t)") +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(plot.margin = ggplot2::margin(.5, 2, 2, 2, "mm"))
  top / bottom + patchwork::plot_layout(heights = c(1.3, 1))
}

# The output directory a candidate script writes to, and its page-size message.
fkb_output <- function(args, default = "results/figure_panels/_candidates") {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: [--output=DIRECTORY]", call. = FALSE)
  out <- if (length(args)) sub("^--output=", "", args) else default
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out
}

fkb_save <- function(plot, dir, stem, width_pt, height_pt, bg = "white") {
  manuscript_panel_graphics(plot, file.path(dir, stem), width_pt * 25.4 / 72, height_pt * 25.4 / 72,
                            bg = bg)
  message(sprintf("%s  %.0f x %.0f pt", stem, width_pt, height_pt))
  invisible(file.path(dir, paste0(stem, ".pdf")))
}
