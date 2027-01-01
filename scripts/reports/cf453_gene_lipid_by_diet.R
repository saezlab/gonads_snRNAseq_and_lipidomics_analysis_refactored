# Gene-lipid associations on each diet from genes selected in the diet cohort itself: the tables of Figures 6F to 6I.
#
# 1. Genes (Figure 6F). The rule of Figures 5A and 5B on all 28 CF453 mice together: z-scored expression of each gene
#    ~ sex-by-zone means + diet, the mouse as a block (limma, duplicateCorrelation, eBayes). A gene is selected when the
#    |t| of the sex-by-zonation interaction exceeds 4.4 and its zonation |t| in the other sex is below 1. 111 genes.
# 2. Lipid classes (Figure 6G). The rule of Figure 5C within one diet: a lipid is PC- (PP-) associated if any PC (PP)
#    gene of either sex passes, female genes in females and male genes in males, zone-specific expression against
#    whole-liver log2 lipid levels. |r| >= 0.94331961 at n = 7, which has the two-sided p of |r| = 0.65 at n = 21, the
#    rule of Figure 5C. The half of a lipid is the sign of its male-minus-female difference, the mean of the two diets.
#    Chance: all pairs of a female and a male reassignment of the lipid profiles (5,040 x 5,040). SD against WD: all
#    pairs of the 3,432 relabelings of the diets in each sex, group means removed.
# 3. Networks (Figures 6H and 6I). A stable link has an uncorrected p <= 0.05 on each diet with the same sign
#    (|r| >= 0.75449 at n = 7), the rule of cf453_gene_lipid_stability.R. The hub of a context is its gene with the most
#    stable links (ties: more links at p <= 0.05 over both diets, then the larger weaker |r|). Both networks show that
#    gene. Its stable links stand first and in the same slots, at most six; a context with fewer is filled up with
#    its strongest other links on that diet. Chance: all 5,040 reassignments of the lipid profiles.
# 4. Change of the drawn links: Fisher's z test of r on SD against r on WD for the links drawn on both diets.
#
# The same mice sort the lipids and give the correlations. The correlations use only deviations from the group means, so
# the sorting does not enter them; association_sorted_by_other_diet.csv sorts each diet by the mice of the other one.
#
# Usage: Rscript scripts/reports/cf453_gene_lipid_by_diet.R --output=FRESH_DIR [--cores=N] | --validate-only
# Run it through the cluster queue (32 cores, 60 GB). --validate-only makes the selection alone.
source("scripts/reports/cf453_gene_lipid_stability.R")   # gls_paths, gls_load, gls_unit; its own run is guarded

GLD_ROOT <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_by_diet"
GLD_T <- 4.4                                             # |t| of the interaction; |t| < 1 in the other sex
GLD_SHOWN <- 6L                                          # links drawn for a hub
gld_contexts <- data.frame(context = c("OPP", "OPC", "TPC", "TPP"), male = c(FALSE, FALSE, TRUE, TRUE),
  zone = c("Periportal", "Pericentral", "Pericentral", "Periportal"),
  category = c("Ovaries periportal", "Ovaries pericentral", "Testes pericentral", "Testes periportal"))

gld_p_of_r <- function(r, n) { t <- r * sqrt((n - 2) / (1 - r^2)); 2 * stats::pt(-t, n - 2) }
gld_r_of_p <- function(p, n) { u <- stats::qt(1 - p / 2, n - 2); u / sqrt(n - 2 + u^2) }
GLD_R_CLASS <- gld_r_of_p(gld_p_of_r(.65, 21), 7)
GLD_R_LINK <- gld_r_of_p(.05, 7)
stopifnot(abs(GLD_R_CLASS - .94331961) < 1e-7, abs(GLD_R_LINK - .75449223) < 1e-7)

gld_parallel <- function(n, f, cores) {
  out <- parallel::mclapply(seq_len(n), f, mc.cores = cores)
  stopifnot("A parallel task failed" = !any(vapply(out, function(x) is.null(x) || inherits(x, "try-error"), NA)))
  do.call(rbind, out)
}
gld_permutations <- function(v) if (length(v) == 1L) matrix(v, 1L, 1L) else
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], gld_permutations(v[-i]))))

## ---- Genes ---------------------------------------------------------------------

# Genes constant over all profiles stay in as zeros, as in the published run: dropping them changes the consensus
# correlation. They can never be selected, because their t is 0. A diet term that cannot be estimated is left out.
gld_zonation_t <- function(x, male, periportal, mouse, western = rep(FALSE, ncol(x))) {
  x <- t(scale(t(x))); x[is.na(x)] <- 0
  group <- factor(paste0(ifelse(male, "T", "O"), ifelse(periportal, "PP", "PC")), c("OPC", "OPP", "TPC", "TPP"))
  design <- stats::model.matrix(~0 + group); colnames(design) <- levels(group)
  contrasts <- limma::makeContrasts(female = OPP - OPC, male = TPP - TPC, interaction = TPP - TPC - OPP + OPC, levels = design)
  if (any(western) && !all(western)) { design <- cbind(design, diet = western - .5); contrasts <- rbind(contrasts, diet = 0) }
  rho <- limma::duplicateCorrelation(x, design, block = mouse)$consensus.correlation
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(x, design, block = mouse, correlation = rho), contrasts))
  out <- data.frame(gene = rownames(x), t_zonation_female = fit$t[, "female"], t_zonation_male = fit$t[, "male"],
    t_interaction = fit$t[, "interaction"], q_interaction = stats::p.adjust(fit$p.value[, "interaction"], "BH"), row.names = NULL)
  chosen <- abs(out$t_interaction) > GLD_T
  out$context <- ""
  female <- chosen & abs(out$t_zonation_male) < 1; of_male <- chosen & abs(out$t_zonation_female) < 1
  out$context[female] <- ifelse(out$t_zonation_female[female] < 0, "OPC", "OPP")
  out$context[of_male] <- ifelse(out$t_zonation_male[of_male] < 0, "TPC", "TPP")
  attr(out, "correlation") <- rho
  out
}
gld_counts <- function(t) table(factor(t$context, gld_contexts$context))

# The function returns the published FCG selection of Figures 5A and 5B, gene by gene.
gld_check_fcg <- function(paths) {
  root <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05"
  x <- as.matrix(pb_read(paths[["fcg_zonation"]])$layers$scale.data)
  profile <- data.frame(mouse = sub("_Peri.*", "", colnames(x)), periportal = grepl("_Periportal_", colnames(x), fixed = TRUE),
    male = grepl("Testes$", colnames(x)))
  t <- gld_zonation_t(x, profile$male, profile$periportal, profile$mouse)
  published <- utils::read.csv(file.path(root, "sex_specific_zonation_genes_summary.csv"))
  for (i in seq_len(nrow(gld_contexts))) stopifnot("The selection of Figures 5A and 5B is not reproduced in the FCG cohort" =
    setequal(t$gene[t$context == gld_contexts$context[i]], published$gene[published$category == gld_contexts$category[i]]))
  message("CHECK PASSED: the 173 published FCG genes are reproduced")
  unique(published$gene)
}

gld_select_genes <- function(data) {
  zone <- function(name) as.matrix(data$input$rna_data[[name]])[, data$mice$mouse_id]
  pc <- zone("Pericentral"); pp <- zone("Periportal"); stopifnot(identical(rownames(pc), rownames(pp)))
  input <- list(x = cbind(pc, pp), periportal = rep(c(FALSE, TRUE), each = 28L), mouse = rep(data$mice$mouse_id, 2L), western = rep(data$western, 2L))
  t <- gld_zonation_t(input$x, rep(data$male, 2L), input$periportal, input$mouse, input$western)
  stopifnot("The joint selection is no longer 13 female PP, 13 female PC, 51 male PC and 34 male PP genes" =
    all(gld_counts(t) == c(13L, 13L, 51L, 34L)), !anyDuplicated(t$gene))
  list(t = t, input = input)
}

# How many genes the rule selects when the sex labels are shuffled among the mice of each diet. One seed a draw.
gld_shuffled_selection <- function(data, input, cores, draws = 200L) {
  out <- gld_parallel(draws, function(i) {
    set.seed(i); male <- data$male
    for (w in c(FALSE, TRUE)) { j <- which(data$western == w); male[j] <- male[sample(j)] }
    gld_counts(gld_zonation_t(input$x, rep(male, 2L), input$periportal, input$mouse, input$western))
  }, cores)
  data.frame(draw = seq_len(draws), out, total = rowSums(out))
}

## ---- Lipid classes ---------------------------------------------------------------

gld_scale <- function(m) { m <- m - rowMeans(m); s <- sqrt(rowSums(m^2)); flat <- s < 1e-9; m <- m / s; m[flat, ] <- 0; m }
gld_passes <- function(x, y) colSums(abs(tcrossprod(gld_scale(x), gld_scale(y))) >= GLD_R_CLASS) > 0
GLD_ZONES <- c("pericentral", "periportal", "both", "no_association")

gld_class_associations <- function(data, genes, class_order, cores) {
  label <- data$described$lipid_label; class <- harmonised_lipid_class(label); keep <- class %in% class_order
  difference <- function(w) rowMeans(data$lipid[, data$male & data$western == w]) - rowMeans(data$lipid[, !data$male & data$western == w])
  sd <- difference(FALSE); wd <- difference(TRUE); stopifnot(all(((sd + wd) / 2)[keep] != 0))
  half <- ifelse((sd + wd) / 2 > 0, "Testes", "Ovaries")[keep]
  other_diet <- list(SD = (wd > 0)[keep], WD = (sd > 0)[keep])
  lipid <- data$lipid[keep, ]; label <- label[keep]; class <- factor(class[keep], class_order)
  mice <- function(male, diet) data$mice$mouse_id[data$male == male & data$mice$diet == diet]
  # A gene constant within its sex and zone on one diet has no correlation there and is left out for both diets.
  x <- lapply(stats::setNames(seq_len(4L), gld_contexts$context), function(k) {
    e <- as.matrix(data$input$rna_data[[gld_contexts$zone[k]]])
    e <- e[intersect(genes$gene[genes$context == gld_contexts$context[k]], rownames(e)),
      c(mice(gld_contexts$male[k], "SD"), mice(gld_contexts$male[k], "WD"))]
    e[apply(e[, 1:7], 1L, stats::sd) >= 1e-9 & apply(e[, 8:14], 1L, stats::sd) >= 1e-9, , drop = FALSE]
  })
  female <- lipid[, colnames(x$OPC)]; male <- lipid[, colnames(x$TPC)]; at <- list(SD = 1:7, WD = 8:14)
  calls <- lapply(at, function(i) {
    p <- vapply(names(x), function(k) gld_passes(x[[k]][, i], (if (startsWith(k, "O")) female else male)[, i]), logical(nrow(lipid)))
    pc <- p[, "OPC"] | p[, "TPC"]; pp <- p[, "OPP"] | p[, "TPP"]
    unname(ifelse(pc & pp, "both", ifelse(pc, "pericentral", ifelse(pp, "periportal", "no_association"))))
  })
  membership <- do.call(rbind, lapply(names(calls), function(d) data.frame(diet = d, lipid = label, lipid_class = class,
    half = half, sex_difference_SD = sd[keep], sex_difference_WD = wd[keep], association = calls[[d]], row.names = NULL)))

  # A lipid is not associated if neither sex passes, so a cross product of the misses of the two sexes gives the
  # associated share for every pair of a female and a male arrangement.
  xf <- rbind(x$OPC, x$OPP); xm <- rbind(x$TPC, x$TPP)
  sets <- c(list(All.Ovaries = which(half == "Ovaries"), All.Testes = which(half == "Testes")), split(seq_along(class), paste(class, half, sep = ".")))
  share <- function(mf, mm, i) 1 - tcrossprod(mf[, i, drop = FALSE], mm[, i, drop = FALSE]) / length(i)
  order7 <- gld_permutations(1:7); stopifnot(nrow(order7) == 5040L, all(order7[1L, ] == 1:7))
  rows <- other <- list()
  for (d in names(at)) {
    i <- at[[d]]
    mf <- 1 * !gld_parallel(5040L, function(j) gld_passes(xf[, i], female[, i[order7[j, ]]]), cores)
    mm <- 1 * !gld_parallel(5040L, function(j) gld_passes(xm[, i], male[, i[order7[j, ]]]), cores)
    for (is_male in c(FALSE, TRUE)) { j <- which(other_diet[[d]] == is_male); v <- share(mf, mm, j)
      other[[length(other) + 1L]] <- data.frame(diet = d, half = c("Ovaries", "Testes")[is_male + 1L], lipids = length(j),
        associated = v[1L, 1L], chance = mean(v), p_above_chance = mean(v >= v[1L, 1L] - 1e-12)) }
    for (k in names(sets)) { v <- share(mf, mm, sets[[k]]); o <- v[1L, 1L]
      stopifnot(abs(o - mean(calls[[d]][sets[[k]]] != "no_association")) < 1e-9)
      rows[[length(rows) + 1L]] <- data.frame(set = k, diet = d, lipids = length(sets[[k]]),
        t(c(table(factor(calls[[d]][sets[[k]]], GLD_ZONES)))), associated = o, chance = mean(v), chance_low = stats::quantile(v, .025, names = FALSE),
        chance_high = stats::quantile(v, .975, names = FALSE), p_above_chance = mean(v >= o - 1e-12)) }
  }
  # SD against WD: the residuals from the group means, every split of the 14 mice of a sex into two sevens.
  split14 <- utils::combn(14L, 7L); n <- ncol(split14); stopifnot(n == 3432L)
  residual <- function(m) cbind(m[, 1:7] - rowMeans(m[, 1:7]), m[, 8:14] - rowMeans(m[, 8:14]))
  xf <- residual(xf); xm <- residual(xm); female <- residual(female); male <- residual(male)
  mf <- 1 * !gld_parallel(n, function(j) gld_passes(xf[, split14[, j]], female[, split14[, j]]), cores)
  mm <- 1 * !gld_parallel(n, function(j) gld_passes(xm[, split14[, j]], male[, split14[, j]]), cores)
  change <- do.call(rbind, lapply(names(sets), function(k) { v <- share(mf, mm, sets[[k]]); v <- v[n:1, n:1] - v
    data.frame(set = k, WD_minus_SD = v[1L, 1L], p = mean(abs(v) >= abs(v[1L, 1L]) - 1e-12)) }))
  a <- merge(do.call(rbind, rows), change, by = "set"); o <- tapply(a$associated, list(a$set, a$diet), sum)
  stopifnot(max(abs(o[a$set, "WD"] - o[a$set, "SD"] - a$WD_minus_SD)) < 1e-9)
  a$class <- sub("[.].*", "", a$set); a$half <- sub(".*[.]", "", a$set)
  one <- a$class != "All" & a$diet == "SD"; a$q <- NA_real_; tested <- a$class != "All"
  a$q[tested] <- stats::p.adjust(a$p[one], "BH")[match(a$set[tested], a$set[one])]
  a <- a[order(match(a$class, c("All", class_order)), a$half, a$diet), c("class", "half", "diet", "lipids", GLD_ZONES, "associated",
    "chance", "chance_low", "chance_high", "p_above_chance", "WD_minus_SD", "p", "q")]
  list(membership = membership, by_class = a, other_diet = do.call(rbind, other))
}

# The classes drawn, and their order: at least five lipids in each half; the largest SD-WD difference of the associated
# share first, both halves averaged; of two equal ones the larger class first. All statistics stay on all classes.
gld_class_order <- function(a) {
  a <- a[a$class != "All", ]
  value <- function(q, h, what) { v <- q[q$half == h, ]; if (!nrow(v)) return(c(lipids = 0, difference = NA)[[what]])
    if (what == "lipids") v$lipids[v$diet == "SD"] else v$associated[v$diet == "SD"] - v$associated[v$diet == "WD"] }
  s <- do.call(rbind, lapply(split(a, a$class), function(q) data.frame(class = q$class[1L],
    female_biased = value(q, "Ovaries", "lipids"), male_biased = value(q, "Testes", "lipids"),
    SD_minus_WD_female = value(q, "Ovaries", "difference"), SD_minus_WD_male = value(q, "Testes", "difference"))))
  s$lipids <- s$female_biased + s$male_biased
  s$shown <- pmin(s$female_biased, s$male_biased) >= 5
  s$mean_size_of_difference <- (abs(s$SD_minus_WD_female) + abs(s$SD_minus_WD_male)) / 2
  s[order(!s$shown, -round(s$mean_size_of_difference, 9), -s$lipids), ]
}

## ---- Networks --------------------------------------------------------------------

gld_networks <- function(data, genes, cores) {
  label <- data$described$lipid_label[match(rownames(data$lipid), data$described$lipid)]; stopifnot(!anyNA(label))
  order7 <- t(gld_permutations(1:7)); set.seed(1); paired <- sample(ncol(order7))   # the WD draw that goes with each SD draw
  block <- function(k, diet) {
    mice <- data$mice$mouse_id[data$male == gld_contexts$male[k] & data$mice$diet == diet]; stopifnot(length(mice) == 7L)
    e <- as.matrix(data$input$rna_data[[gld_contexts$zone[k]]])
    e <- e[intersect(genes$gene[genes$context == gld_contexts$context[k]], rownames(e)), mice, drop = FALSE]
    list(x = gls_unit(e[apply(e, 1L, stats::sd) > 0, , drop = FALSE]), y = gls_unit(data$lipid[, mice]))
  }
  links <- summary <- list()
  for (context in c("OPC", "OPP", "TPC", "TPP")) {
    k <- match(context, gld_contexts$context)
    v <- lapply(c(SD = "SD", WD = "WD"), function(d) block(k, d)); use <- intersect(rownames(v$SD$x), rownames(v$WD$x))
    x <- lapply(v, function(q) q$x[use, , drop = FALSE]); r <- Map(function(e, q) tcrossprod(e, q$y), x, v)
    passes <- lapply(r, function(m) abs(m) >= GLD_R_LINK); stable <- passes$SD & passes$WD & r$SD * r$WD > 0
    weaker <- pmin(abs(r$SD), abs(r$WD)); weaker[!stable] <- NA
    n_stable <- rowSums(stable); n_any <- rowSums(passes$SD) + rowSums(passes$WD)
    best <- apply(weaker, 1L, function(w) if (all(is.na(w))) 0 else max(w, na.rm = TRUE))
    hub <- names(n_stable)[order(-n_stable, -n_any, -best)][1L]
    shared <- names(which(stable[hub, ])); shared <- utils::head(shared[order(-weaker[hub, shared], shared)], GLD_SHOWN)
    chance <- gld_parallel(ncol(order7), function(i) {
      a <- tcrossprod(x$SD, v$SD$y[, order7[, i]]); b <- tcrossprod(x$WD, v$WD$y[, order7[, paired[i]]])
      sum(abs(a) >= GLD_R_LINK & abs(b) >= GLD_R_LINK & a * b > 0) }, cores)
    for (d in c("SD", "WD")) {
      own <- setdiff(names(which(passes[[d]][hub, ])), shared); own <- own[order(-abs(r[[d]][hub, own]), own)]
      lipid <- utils::head(c(shared, own), GLD_SHOWN)
      links[[length(links) + 1L]] <- data.frame(diet = d, context = context, gene = hub, lipid = lipid, r = r[[d]][hub, lipid],
        r_other_diet = r[[setdiff(c("SD", "WD"), d)]][hub, lipid], stable = lipid %in% shared, slot = seq_along(lipid),
        lipid_label = label[match(lipid, rownames(data$lipid))], row.names = NULL)
    }
    summary[[context]] <- data.frame(context = context, genes = length(use), pairs = length(r$SD), stable_links = sum(stable),
      stable_by_chance = mean(chance), p_above_chance = mean(chance >= sum(stable)), hub = hub, hub_stable_links = n_stable[[hub]],
      shown_stable = length(shared), row.names = NULL)
  }
  links <- do.call(rbind, links)
  both <- merge(links[links$diet == "SD", c("context", "gene", "lipid", "lipid_label", "r")], links[links$diet == "WD", c("context", "gene", "lipid", "r")],
    by = c("context", "gene", "lipid"), suffixes = c("_SD", "_WD"))
  both$z <- (atanh(both$r_WD) - atanh(both$r_SD)) / sqrt(2 / (7 - 3))
  both$p <- 2 * stats::pnorm(-abs(both$z)); both$q <- stats::p.adjust(both$p, "BH")
  list(links = links, summary = do.call(rbind, summary), change = both[order(both$p), ])
}

## ---- Run -------------------------------------------------------------------------

gld_run <- function(args = commandArgs(TRUE)) {
  usage <- "Usage: cf453_gene_lipid_by_diet.R --output=FRESH_DIR [--cores=N] | --validate-only"
  value <- function(key) sub(paste0("^--", key, "="), "", grep(paste0("^--", key, "=."), args, value = TRUE))
  validate <- identical(args, "--validate-only")
  if (!validate && (length(value("output")) != 1L || !all(grepl("^--(output|cores)=.", args)))) stop(usage, call. = FALSE)
  cores <- if (length(value("cores"))) as.integer(value("cores")) else 4L
  if (!validate) { output <- analysis_assert_not_approved_output(value("output"))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE) }
  paths <- gls_paths(); stopifnot(all(file.exists(paths)))
  published <- gld_check_fcg(paths)
  data <- gls_load(paths)
  selection <- gld_select_genes(data); t <- selection$t
  genes <- t[t$context != "", ]; genes$among_173_FCG_genes <- genes$gene %in% published
  genes <- genes[order(match(genes$context, gld_contexts$context), -abs(genes$t_interaction)), ]
  message("Joint selection: ", nrow(genes), " of ", nrow(t), " genes, ", sum(genes$among_173_FCG_genes), " of them among the 173 FCG genes")
  if (validate) return(invisible(TRUE))
  class_order <- utils::read.csv(paths[["class_order"]])$lipid_class
  classes <- gld_class_associations(data, genes, class_order, cores)
  networks <- gld_networks(data, genes, cores)
  tables <- list(zonation_t_all_genes = t, selected_genes = genes, selection_with_shuffled_sexes = gld_shuffled_selection(data, selection$input, cores),
    lipid_associations = classes$membership, lipid_class_associations = classes$by_class, lipid_class_order = gld_class_order(classes$by_class),
    association_sorted_by_other_diet = classes$other_diet, network_links = networks$links, network_summary = networks$summary,
    network_link_change_between_diets = networks$change)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  for (name in names(tables)) utils::write.csv(tables[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  used <- paths[c("class_order", "lipids", "edges", "hepatocytes", "fcg_zonation")]
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(used), path = unname(used),
    sha256 = vapply(used, digest::digest, "", file = TRUE, algo = "sha256"))), file.path(output, "input_sha256.csv"), row.names = FALSE)
  options(width = 200)
  for (name in c("lipid_class_associations", "association_sorted_by_other_diet", "network_summary", "network_link_change_between_diets")) {
    cat("\n", name, "\n", sep = ""); print(tables[[name]], row.names = FALSE, digits = 3) }
  cat("\nGenes selected with shuffled sexes: mean", mean(tables$selection_with_shuffled_sexes$total), "maximum", max(tables$selection_with_shuffled_sexes$total), "\n")
  message("Wrote the tables of Figures 6F to 6I to ", output)
}

if (sys.nframe() == 0L) gld_run()
