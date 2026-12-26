# Do our inferred transcription-factor activities agree with CHROMATIN, in data where nobody
# has looked at the chromatin before?
#
# The TF layers of Figure 3 and Figure 5 are inferred from expression by decoupleR ULM over a
# literature prior. The strongest objection to them is that they could be a property of the
# prior and of the RNA it was applied to. The ATAC half of an independent multiome answers it
# without using any RNA at all: if a factor is more active in one sex, the regions it binds
# should be more accessible in that sex. Nothing in that chain touches a transcriptome.
#
# Inputs come from scripts/reports/ncb_multiome_atac_sex_contrast.R, which pseudobulked the
# peak counts of the eight young Sarker et al. 2026 multiome libraries over the same hepatocyte
# nuclei and the same zone assignment as the RNA arm, on a consensus peak space, and fitted
# male-versus-female accessibility contrasts overall and within each zone.
#
# Two region-to-TF assignments are used, and they are not equally independent:
#   (a) MOTIF. JASPAR 2024 CORE vertebrate position frequency matrices scanned over the
#       consensus peak sequences (mm10). A peak belongs to a factor if it contains a match at
#       >= 80% of the matrix's score range. This is independent of both transcriptomes: only
#       sequence and accessibility enter. Motif-containing peaks are systematically wider and
#       more GC-rich than other peaks, so the differential-accessibility statistic is also
#       reported after regressing out peak width and GC content, and both are shown.
#   (b) THEIR eREGULON REGIONS (Supplementary Table 5), mapped onto the consensus peaks by
#       genomic overlap. This arm is PARTLY CIRCULAR: SCENIC+ defined those regions using
#       their own RNA, so it is independent of our data but not of theirs. It is reported as a
#       check on (a), not as the primary result.
#
# A third, fully external anchor is included because it validates the chromatin layer itself
# rather than the TF assignment: the published mouse liver DHS reference set of Rampersaud,
# Connerney and Waxman (eLife 2023;12:RP91367), whose sex-specific sites were called in bulk
# DNase-seq in other mice. If our sex-differential accessibility is real, male-specific DHS
# should be more accessible in their males and female-specific DHS in their females.
#
# WHAT THIS ACTUALLY FOUND, stated here so the script is not read as promising more than it
# delivers. The accessibility contrast is sound: peaks on published male-specific liver DHS are
# more accessible in their males and peaks on female-specific DHS in their females, and the STAT5
# motifs score male as they must. But the transcription-factor activities scored from that
# chromatin do not track activities inferred from expression - not ours, and not their own. The
# decisive control is the last of those: on the SAME nuclei of the SAME animals, their
# RNA-inferred activities and these chromatin activities are uncorrelated. Motif accessibility
# and expression-inferred regulon activity are therefore not measuring the same quantity in these
# data, and the chromatin arm can neither support nor contradict the inferred TF layers. It is
# reported as a limit on what accessibility can test. The support for those layers is elsewhere:
# the independent-cohort expression concordance and the eRegulon membership tests in
# scripts/reports/ncb_tf_activity_sex_concordance.R.
#
# THE LIMIT THAT MATTERS: their mice are gonadally intact, so every sex contrast here mixes
# gonadal and chromosomal sex. In wild-type mice the two coincide, which is what makes the
# comparison with our gonadal contrast meaningful; but nothing here supports the gonadal
# attribution, which only the FCG design separates.
#
# Usage: Rscript scripts/reports/ncb_atac_tf_activity_validation.R [output_dir]

suppressPackageStartupMessages({
  library(GenomicRanges); library(Biostrings); library(decoupleR); library(reshape2)
  library(rtracklayer); library(splines); library(parallel)
})
set.seed(1)

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else
  "results/current/05_sex_polarised_zonation_gene_lipid_interactions/external_validation/ncb_liver_multiome"
stopifnot(dir.exists(out_dir))

MIN_SCORE <- "80%"
MINSIZE <- 20
STRONG_CUTOFF <- 2
N_CORES <- max(1L, min(16L, as.integer(Sys.getenv("NCB_CORES", "16"))))
JASPAR <- "data/external/jaspar/JASPAR2024_CORE_vertebrates_non-redundant_pfms.txt.gz"
DHS <- "data/published/rampersaud_2023/elife91367_supp1A_dhs_reference_slice.csv.gz"
CHAIN <- "data/published/annotation/mm9ToMm10.over.chain.gz"
GENOME_FA <- Sys.getenv("NCB_MM10_FASTA", unset = "/omics/odcf/reference_data/legacy/ngs_share/assemblies/mm10/sequence/mm10_UCSC/mm10_1-19_X_Y_M.fa")
PER_TF <- file.path(out_dir, "tf_activity_sex_per_tf.csv")
NET_DIR <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"

need <- c(file.path(out_dir, c("consensus_peaks.csv.gz",
  "atac_sex_contrast_overall.csv.gz", "atac_sex_contrast_pc.csv.gz",
  "atac_sex_contrast_pp.csv.gz")), PER_TF, JASPAR, DHS, CHAIN, GENOME_FA)
missing <- need[!file.exists(need)]
if (length(missing)) stop("missing inputs (run ncb_multiome_atac_sex_contrast.R and ",
  "ncb_tf_activity_sex_concordance.R first):\n  ", paste(missing, collapse = "\n  "))

# --- peaks, sequences and the sex-differential accessibility statistic ------------------------
peaks <- read.csv(file.path(out_dir, "consensus_peaks.csv.gz"), stringsAsFactors = FALSE)
atac <- lapply(c(overall = "overall", pericentral = "pc", periportal = "pp"), function(k)
  read.csv(file.path(out_dir, sprintf("atac_sex_contrast_%s.csv.gz", k)), stringsAsFactors = FALSE))
tested <- Reduce(intersect, lapply(atac, `[[`, "peak_id"))
P <- peaks[match(tested, peaks$peak_id), ]
# Sequences are read from the genome rather than cached: 46 MB of mm10 is not worth tracking.
fa <- Rsamtools::FaFile(GENOME_FA)
open(fa)
sq <- Biostrings::getSeq(fa, GRanges(seqnames = P$chr, ranges = IRanges(P$start, P$end)))
close(fa)
stopifnot(length(sq) == nrow(P), all(width(sq) == P$width))
Traw <- sapply(atac, function(d) d$t[match(tested, d$peak_id)])
rownames(Traw) <- tested

# Width and GC are confounded with motif content, so each contrast is also residualised on a
# spline in each. The residuals are rescaled to the original spread so the two are comparable.
Tadj <- apply(Traw, 2, function(y) {
  f <- lm(y ~ ns(P$gc, df = 5) + ns(log10(P$width), df = 5))
  r <- residuals(f)
  r * sd(y) / sd(r)
})
rownames(Tadj) <- tested
gc_fit <- data.frame(contrast = colnames(Traw),
  r2_gc_width = apply(Traw, 2, function(y)
    summary(lm(y ~ ns(P$gc, df = 5) + ns(log10(P$width), df = 5)))$r.squared))
write.csv(gc_fit, file.path(out_dir, "atac_gc_width_variance_explained.csv"), row.names = FALSE)

# --- our TF activities (written by ncb_tf_activity_sex_concordance.R) -------------------------
ours <- read.csv(PER_TF, stringsAsFactors = FALSE)
rownames(ours) <- ours$TF
tf_universe <- ours$TF
net_files <- c(ova_central = "cormat_ova_central", Ovaries_portal = "cormat_Ovaries_portal",
               testes_central = "cormat_testes_central", testes_portal = "cormat_testes_portal")
net_tfs <- lapply(net_files, function(f) {
  a <- read.csv(file.path(NET_DIR, paste0(f, "_ATT.csv")), check.names = FALSE,
                stringsAsFactors = FALSE)
  a$gene[a$type == "TF"]
})
net_union <- sort(unique(unlist(net_tfs)))
f3_strong <- ours$TF[ours$in_figure3_strong_layer]

# --- (a) motif-defined peak sets ---------------------------------------------------------------
L <- readLines(JASPAR)
hdr <- grep("^>", L)
pfm_name <- sub("^>\\S+\\s+", "", L[hdr])
pfm_id <- sub("^>(\\S+).*", "\\1", L[hdr])
parse_pfm <- function(i) {
  rows <- L[(i + 1):(i + 4)]
  v <- lapply(rows, function(r)
    as.numeric(strsplit(trimws(gsub(".*\\[|\\].*", "", r)), "\\s+")[[1]]))
  m <- do.call(rbind, v); rownames(m) <- c("A", "C", "G", "T"); m
}
# Only single-factor matrices are used; a dimer matrix (NAME1::NAME2) cannot be attributed to
# one factor without assuming which partner the site belongs to.
keep <- !grepl("::", pfm_name) & toupper(pfm_name) %in% toupper(tf_universe)
sel <- which(keep)
tf_of <- tf_universe[match(toupper(pfm_name[sel]), toupper(tf_universe))]
to_pwm <- function(p) {
  n <- mean(colSums(p)); pc <- sqrt(n) / 4
  m <- log2(sweep(p + pc, 2, colSums(p) + 4 * pc, "/") / 0.25)
  rownames(m) <- c("A", "C", "G", "T"); m
}
pwms <- lapply(sel, function(i) to_pwm(parse_pfm(hdr[i])))
names(pwms) <- pfm_id[sel]
message("motifs used: ", length(pwms), " for ", length(unique(tf_of)), " of our ",
        length(tf_universe), " scored TFs")

# One concatenated subject per scan, with separators wider than the widest matrix so that no
# match can straddle two peaks; matches are then kept only if they lie wholly inside one peak.
sep <- max(sapply(pwms, ncol)) + 10L
blob <- DNAString(paste(c(rbind(as.character(sq), strrep("N", sep))), collapse = ""))
w <- width(sq)
starts <- cumsum(c(1, head(w + sep, -1)))
ends <- starts + w - 1L
hits_for <- function(pwm) {
  m <- matchPWM(pwm, blob, min.score = MIN_SCORE)
  if (!length(m)) return(integer(0))
  j <- findInterval(start(m), starts)
  j <- j[end(m) <= ends[j]]
  sort(unique(j))
}
hit_list <- mclapply(pwms, hits_for, mc.cores = N_CORES)
stopifnot(!any(vapply(hit_list, inherits, logical(1), "try-error")))
motif_net <- do.call(rbind, lapply(seq_along(hit_list), function(i) {
  if (!length(hit_list[[i]])) return(NULL)
  data.frame(source = tf_of[i], target = tested[hit_list[[i]]], mor = 1, stringsAsFactors = FALSE)
}))
motif_net <- unique(motif_net)   # a factor with more than one matrix keeps the union of peaks
motif_counts <- as.data.frame(table(motif_net$source), stringsAsFactors = FALSE)
names(motif_counts) <- c("TF", "n_peaks_with_motif")
write.csv(motif_counts[order(-motif_counts$n_peaks_with_motif), ],
          file.path(out_dir, "atac_motif_peak_counts.csv"), row.names = FALSE)

# --- (b) their eRegulon regions mapped onto the consensus peaks --------------------------------
trip <- read.csv("data/external/ncb_liver_multiome/hepatocyte_eregulon_triplets.csv.gz",
                 stringsAsFactors = FALSE)
reg_gr <- GRanges(unique(trip$region))
peaks_gr <- GRanges(seqnames = P$chr, ranges = IRanges(P$start, P$end))
ov <- findOverlaps(reg_gr, peaks_gr)
reg_map <- data.frame(region = as.character(unique(trip$region))[queryHits(ov)],
                      peak_id = tested[subjectHits(ov)], stringsAsFactors = FALSE)
ereg_net <- unique(merge(trip[, c("TF", "region")], reg_map, by = "region")[, c("TF", "peak_id")])
names(ereg_net) <- c("source", "target")
ereg_net$mor <- 1
ereg_net <- ereg_net[ereg_net$source %in% tf_universe, ]
message("eRegulon regions mapped: ", length(unique(reg_map$region)), " of ",
        length(reg_gr), "; TFs in our universe: ", length(unique(ereg_net$source)))

# --- TF activity from chromatin ----------------------------------------------------------------
# The statistic is decoupleR's univariate linear model, the same one used for the RNA layers, but
# computed directly from its definition (decoupleR:::.ulm_analysis is cor(mor_mat, mat) turned
# into a t statistic). decoupleR::run_ulm builds mor_mat with tidyr::pivot_wider, which does not
# finish in reasonable time on a motif network of ~1.5 million peak-factor pairs. Equality with
# run_ulm is asserted below on a subset small enough for it to handle.
build_mor <- function(net, features) {
  net <- net[net$target %in% features, ]
  sz <- table(net$source)
  net <- net[net$source %in% names(sz)[sz >= MINSIZE], ]
  src <- factor(net$source, levels = sort(unique(net$source)))
  tgt <- factor(net$target, levels = features)
  m <- matrix(0, nrow = length(features), ncol = nlevels(src),
              dimnames = list(features, levels(src)))
  m[cbind(as.integer(tgt), as.integer(src))] <- net$mor
  m
}
run <- function(net, mat) {
  mor <- build_mor(net, rownames(mat))
  dfree <- nrow(mor) - 2L
  r <- cor(mor, mat)
  r * sqrt(dfree / ((1 - r + 1e-20) * (1 + r + 1e-20)))
}
check_net <- motif_net[motif_net$source %in% head(sort(unique(motif_net$source)), 8), ]
check_ref <- decoupleR::run_ulm(mat = Traw, network = check_net, minsize = MINSIZE)
check_ref <- reshape2::dcast(check_ref, source ~ condition, value.var = "score")
rownames(check_ref) <- check_ref$source
check_own <- run(check_net, Traw)
stopifnot(setequal(rownames(check_own), rownames(check_ref)),
  max(abs(check_own[rownames(check_ref), colnames(Traw)] -
          as.matrix(check_ref[, colnames(Traw)]))) < 1e-8)
message("ULM implementation verified against decoupleR::run_ulm on ",
        nrow(check_ref), " factors")
A <- list(motif_raw = run(motif_net, Traw), motif_adj = run(motif_net, Tadj),
          eregulon_raw = run(ereg_net, Traw), eregulon_adj = run(ereg_net, Tadj))
for (k in names(A)) {
  d <- data.frame(TF = rownames(A[[k]]), A[[k]], check.names = FALSE)
  write.csv(d, file.path(out_dir, sprintf("atac_tf_activity_%s.csv", k)), row.names = FALSE)
}

# --- comparison with TF activity inferred from expression ---------------------------------------
# Two references are used. "ours" is our FCG gonadal activity. "their own RNA" is the activity
# scored on the SAME nuclei of the SAME animals from the RNA half of these libraries
# (ncb_tf_activity_sex_concordance.R). The second is the control that decides how to read the
# first: if chromatin and expression disagree within one cohort's own matched assays, a
# disagreement with our cohort says nothing about our cohort.
our_col <- list(
  ours = c(overall = "ours_hepatocyte_gonadal", pericentral = "ours_pericentral",
           periportal = "ours_periportal"),
  `their own RNA` = c(overall = "theirs_overall", pericentral = "theirs_pericentral",
                      periportal = "theirs_periportal"))
compare <- function(arm, contrast, layer, layer_name, reference) {
  a <- A[[arm]]
  col <- our_col[[reference]][[contrast]]
  tf <- intersect(intersect(rownames(a), rownames(ours)), layer)
  tf <- tf[is.finite(ours[tf, col])]
  if (length(tf) < 5) return(NULL)
  o <- ours[tf, col]
  ch <- a[tf, contrast]
  s <- suppressWarnings(cor.test(o, ch, method = "spearman", exact = FALSE))
  strong <- which(abs(o) > STRONG_CUTOFF)
  ag <- sum(sign(o[strong]) == sign(ch[strong]))
  bt <- if (length(strong) >= 3) binom.test(ag, length(strong), 0.5) else NULL
  data.frame(arm = arm, reference = reference, contrast = contrast, layer = layer_name,
    n_tf = length(tf), spearman_rho = unname(s$estimate), spearman_p = s$p.value,
    n_strong = length(strong), n_strong_agree = ag,
    pct_strong_agree = if (length(strong)) 100 * ag / length(strong) else NA_real_,
    strong_binomial_p = if (is.null(bt)) NA_real_ else bt$p.value, stringsAsFactors = FALSE)
}
layers <- list("all scored TFs" = tf_universe,
               "Figure 3 strong TF layer" = f3_strong,
               "Figure 5 networks, union" = net_union)
for (n in names(net_tfs)) layers[[paste("Figure 5 network:", n)]] <- net_tfs[[n]]
grid <- expand.grid(arm = names(A), contrast = names(our_col$ours), layer = names(layers),
                    reference = names(our_col), stringsAsFactors = FALSE)
cmp <- do.call(rbind, Map(function(a, c_, l, r) compare(a, c_, layers[[l]], l, r),
                          grid$arm, grid$contrast, grid$layer, grid$reference))
# a zonal network is only compared within its own zone
cmp <- cmp[!(grepl("network: ", cmp$layer) &
             ((grepl("central", cmp$layer) & cmp$contrast != "pericentral") |
              (grepl("portal", cmp$layer) & cmp$contrast != "periportal"))), ]
cmp <- cmp[order(cmp$arm, cmp$reference, cmp$layer, cmp$contrast), ]
write.csv(cmp, file.path(out_dir, "atac_vs_inferred_tf_activity.csv"), row.names = FALSE)

# A positive control for the chromatin side that does not depend on any transcriptome: STAT5
# sites in mouse liver are male-enriched (Rampersaud et al. 2023), so the STAT5 motifs should
# score male here whatever the expression-based inference says.
stat5 <- intersect(c("Stat5a", "Stat5b"), rownames(A$motif_adj))
ctrl <- data.frame(TF = stat5, A$motif_adj[stat5, , drop = FALSE],
                   check.names = FALSE, row.names = NULL)
write.csv(ctrl, file.path(out_dir, "atac_motif_positive_control_stat5.csv"), row.names = FALSE)

# --- external anchor: the published sex-specific liver DHS ---------------------------------------
dhs <- read.csv(DHS, stringsAsFactors = FALSE)
chain_txt <- file.path(tempdir(), "mm9ToMm10.chain")
writeLines(readLines(gzfile(CHAIN)), chain_txt)
chain <- import.chain(chain_txt)
unlink(chain_txt)
dhs_gr <- GRanges(dhs$chr, IRanges(dhs$start, dhs$end))
mcols(dhs_gr)$sex <- dhs$sex
lift <- liftOver(dhs_gr, chain)
n_lift <- lengths(lift)
dhs10 <- unlist(lift[n_lift == 1])
ovd <- findOverlaps(peaks_gr, dhs10)
# a peak is assigned a sex class only when every DHS it overlaps agrees
cls <- split(mcols(dhs10)$sex[subjectHits(ovd)], queryHits(ovd))
uniq_cls <- vapply(cls, function(v) if (length(unique(v)) == 1L) unique(v) else NA_character_,
                   character(1))
P$dhs_class <- NA_character_
P$dhs_class[as.integer(names(uniq_cls))] <- uniq_cls
anchor <- do.call(rbind, lapply(names(our_col$ours), function(k) {
  t_ <- Traw[, k]
  m <- !is.na(P$dhs_class) & P$dhs_class == "male"
  f <- !is.na(P$dhs_class) & P$dhs_class == "female"
  i <- !is.na(P$dhs_class) & P$dhs_class == "sex_indep"
  w <- wilcox.test(t_[m], t_[f])
  data.frame(contrast = k, n_male_dhs_peaks = sum(m), n_female_dhs_peaks = sum(f),
    n_sexindep_dhs_peaks = sum(i),
    median_t_male_dhs = median(t_[m]), median_t_female_dhs = median(t_[f]),
    median_t_sexindep_dhs = median(t_[i]),
    pct_male_dhs_more_open_in_males = 100 * mean(t_[m] > 0),
    pct_female_dhs_more_open_in_females = 100 * mean(t_[f] < 0),
    wilcoxon_p = w$p.value, stringsAsFactors = FALSE)
}))
write.csv(anchor, file.path(out_dir, "atac_vs_waxman_sex_dhs.csv"), row.names = FALSE)
write.csv(data.frame(peak_id = P$peak_id, dhs_class = P$dhs_class, t_overall = Traw[, "overall"],
                     stringsAsFactors = FALSE),
  gzfile(file.path(out_dir, "consensus_peak_dhs_class.csv.gz")), row.names = FALSE)

# --- README ---------------------------------------------------------------------------------------
pick <- function(arm, contrast, layer, reference = "ours")
  cmp[cmp$arm == arm & cmp$contrast == contrast & cmp$layer == layer &
      cmp$reference == reference, ][1, ]
m_all <- pick("motif_adj", "overall", "all scored TFs")
m_f3 <- pick("motif_adj", "overall", "Figure 3 strong TF layer")
m_f5 <- pick("motif_adj", "overall", "Figure 5 networks, union")
m_own <- pick("motif_adj", "overall", "all scored TFs", "their own RNA")
e_all <- pick("eregulon_adj", "overall", "all scored TFs")
e_own <- pick("eregulon_adj", "overall", "all scored TFs", "their own RNA")
a1 <- anchor[anchor$contrast == "overall", ]
fmt_p <- function(p) if (p < 1e-300) "p below double precision" else sprintf("p = %.2g", p)

writeLines(c(
  "# Transcription-factor activity from CHROMATIN in an independent liver multiome",
  "",
  "Produced by `scripts/reports/ncb_atac_tf_activity_validation.R` from the accessibility",
  "contrasts of `scripts/reports/ncb_multiome_atac_sex_contrast.R`.",
  "External data: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0,",
  "GEO GSE328206; motifs from JASPAR 2024 CORE vertebrates",
  "(docs/provenance/jaspar_core_vertebrates_import_20261223.csv); sex-specific liver DHS from",
  "Rampersaud, Connerney and Waxman, eLife 2023;12:RP91367.",
  "",
  "## Design",
  sprintf("%d consensus peaks tested for male-versus-female accessibility. Peak sets per factor are",
          nrow(P)),
  sprintf("defined two ways: by motif (%d JASPAR matrices covering %d of our %d scored TFs,",
          length(pwms), length(unique(motif_net$source)), length(tf_universe)),
  sprintf("match at >= %s of score range), and by their eRegulon regions mapped onto the same peaks",
          MIN_SCORE),
  sprintf("(%d of %d regions mapped, %d TFs). Peak width and GC content explain %.1f%% of the",
          length(unique(reg_map$region)), length(reg_gr), length(unique(ereg_net$source)),
          100 * gc_fit$r2_gc_width[gc_fit$contrast == "overall"]),
  "variance in the overall sex statistic, so results are given both raw and after regressing",
  "them out ('adj'); the adjusted figures are the ones to quote.",
  "",
  "## The chromatin layer itself is sound",
  sprintf("Of the consensus peaks that lift onto a published male-specific liver DHS (%d peaks),",
          a1$n_male_dhs_peaks),
  sprintf("%.1f%% are more accessible in their males; of those on a female-specific DHS (%d peaks),",
          a1$pct_male_dhs_more_open_in_males, a1$n_female_dhs_peaks),
  sprintf("%.1f%% are more accessible in their females (Wilcoxon %s). Sex-independent DHS sit",
          a1$pct_female_dhs_more_open_in_females, fmt_p(a1$wilcoxon_p)),
  sprintf("between them (median statistic %.2f against %.2f and %.2f). The STAT5 motifs, whose",
          a1$median_t_sexindep_dhs, a1$median_t_male_dhs, a1$median_t_female_dhs),
  sprintf("sites are male-enriched in mouse liver, score male here as they should (%s).",
          paste(sprintf("%s %.1f", ctrl$TF, ctrl$overall), collapse = ", ")),
  "",
  "## Chromatin does NOT reproduce the expression-inferred activities - in anyone's data",
  sprintf("Motif arm against our FCG gonadal activities, hepatocytes overall: Spearman rho %.2f",
          m_all$spearman_rho),
  sprintf("(%s) across %d factors; Figure 3 strong layer rho %.2f (%d factors); Figure 5 network",
          fmt_p(m_all$spearman_p), m_all$n_tf, m_f3$spearman_rho, m_f3$n_tf),
  sprintf("TFs rho %.2f (%d factors). The eRegulon-region arm behaves the same way (rho %.2f).",
          m_f5$spearman_rho, m_f5$n_tf, e_all$spearman_rho),
  "",
  "The control settles how to read that. Scored on the SAME nuclei of the SAME animals, their own",
  sprintf("RNA-inferred activities and these chromatin activities are uncorrelated (motif rho %.3f,",
          m_own$spearman_rho),
  sprintf("%s, %d factors; eRegulon-region arm rho %.3f). So motif accessibility and regulon",
          fmt_p(m_own$spearman_p), m_own$n_tf, e_own$spearman_rho),
  "activity inferred from expression are not measuring the same quantity in these data, within one",
  "cohort or across two. The chromatin arm therefore neither supports nor contradicts the inferred",
  "TF layers: it cannot adjudicate them. It is reported as a limit on what accessibility can test,",
  "not as evidence against the layer, whose support comes from the independent-cohort expression",
  "concordance and the eRegulon membership tests in `README_tf_activity_sex_concordance.md`.",
  "Two reasons are visible in the data and neither is fixed by a covariate: a motif match at",
  sprintf("%s of score range puts a factor in %d peaks on average, most of which it does not bind,",
          MIN_SCORE, round(nrow(motif_net) / length(unique(motif_net$source)))),
  "and sex-biased accessible sites are about twice as often male as female, while the factors our",
  "inference calls strongly active are predominantly on the female side.",
  "Per zone and per network, see `atac_vs_inferred_tf_activity.csv`.",
  "",
  "## The limit that matters",
  "Their mice are gonadally intact, so every sex contrast here mixes gonadal and chromosomal sex.",
  "In wild-type mice the two coincide, which is what makes the comparison with our gonadal",
  "contrast meaningful; nothing here supports the gonadal attribution, which only the FCG design",
  "separates. De novo motif discovery was not attempted and no motif package was installed:",
  "the scan uses published matrices and base Biostrings only.",
  "",
  "## Files",
  "`atac_tf_activity_{motif,eregulon}_{raw,adj}.csv`, `atac_vs_inferred_tf_activity.csv`,",
  "`atac_motif_peak_counts.csv`, `atac_motif_positive_control_stat5.csv`,",
  "`atac_gc_width_variance_explained.csv`, `atac_vs_waxman_sex_dhs.csv`,",
  "`consensus_peak_dhs_class.csv.gz`."
), file.path(out_dir, "README_atac_tf_activity.md"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo_atac_tf_activity.txt"))
print(cmp[cmp$arm == "motif_adj" & cmp$layer == "all scored TFs", ], row.names = FALSE, digits = 3)
print(anchor, row.names = FALSE, digits = 3)
cat("Wrote ", out_dir, "\n", sep = "")
