# cf453 hepatocytes as the unsorted reference for Workflow 00G
#
# The eight animals of the sorted 2n/4n experiment are the standard-diet arm of
# cf453: mouse2, 3, 4, 5 are cf453_2..5 (female_sd) and mouse15, 19, 20, 21 are
# cf453_15, 19, 20, 21 (male_sd). The same animals therefore have unsorted
# whole-liver hepatocyte snRNA-seq in cf453 and sorted nuclei in 00G, which
# makes cf453 a within-animal reference rather than a separate cohort.
#
# Two things are asked of it.
#
# 1. Does the sorted experiment's hepatocyte population look like the unsorted
#    one? cf453 was annotated independently, by scANVI, so its hepatocyte call
#    does not share a failure mode with the marker-detection rule 00G now uses.
#
# 2. What is the pericentral share of these eight animals when nothing is
#    sorted? That is the Figure 5A measure computed on the same animals, and it
#    is the number the 2n and 4n fractions should bracket.
#
# The zonation rule is 00G's, which is 00B's: full PC/PP panel, 5-95% detection
# filter re-derived on THIS dataset, UCell on counts with maxRank re-derived on
# this dataset, scorable = at least one kept marker at each pole,
# zonation_score = scale(PC_UCell) - scale(PP_UCell), Pericentral if > 0.
# Re-deriving the filter and maxRank per dataset is what 00G does and what
# makes the two comparable; copying 00G's constants across would not.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(UCell)
  library(dplyr)
})
set.seed(123)

# Inputs and outputs follow Workflow 00G: set FCGL_ROOT to write somewhere other than the shared
# folder, which a plain run overwrites.
#   DO_ROOT=/your/path FCGL_ROOT=/your/path Rscript scripts/reports/cf453_unsorted_zonation_reference.R
# CF453_HEP points at the cf453 hepatocyte Seurat object; set it when the sci-seq working
# folder sits somewhere other than the shared location below.
DO_ROOT   <- Sys.getenv("DO_ROOT",   "/omics/odcf/analysis/OE0538_projects/DO-0012")
FCGL_ROOT <- Sys.getenv("FCGL_ROOT", file.path(DO_ROOT, "fcgl_paper/misc/data"))
cf_file <- Sys.getenv("CF453_HEP", file.path(DO_ROOT, "james_misc/xi/cf453_sci/Hep.rds"))
out     <- file.path(FCGL_ROOT, "ploidy_sci/cf453_reference")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# The eight sorted animals, by their cf453 number.
PLOIDY_ANIMALS <- c(2, 3, 4, 5, 15, 19, 20, 21)
EXPECTED_SEX <- c("2" = "female", "3" = "female", "4" = "female", "5" = "female",
                  "15" = "male", "19" = "male", "20" = "male", "21" = "male")

cf <- readRDS(cf_file)
cat("loaded cf453 hepatocytes:", ncol(cf), "nuclei,", nrow(cf), "genes\n")
cat("\nmetadata columns:\n"); print(colnames(cf[[]]))
md <- cf[[]]
for (nm in base::intersect(c("sample", "sample_name", "cf453_id", "group", "sex",
                             "diet", "cell_type", "cell_type_scanvi",
                             "experiment", "sequencing_run", "batch_key"),
                           colnames(md))) {
  cat("\n", nm, ":\n", sep = ""); print(utils::head(table(md[[nm]], useNA = "ifany"), 40))
}

# Derive the animal number from whichever identifier this object carries.
id_candidates <- c("cf453_id", "sample_name", "sample")
id_col_cf <- id_candidates[id_candidates %in% colnames(md)][1]
stopifnot("no recognisable animal identifier in cf453 hepatocytes" = !is.na(id_col_cf))
cat("\nusing identifier column:", id_col_cf, "\n")
animal_num <- suppressWarnings(as.integer(sub("^.*?([0-9]+)$", "\\1",
                                              as.character(md[[id_col_cf]]))))
stopifnot("could not parse an animal number from every cf453 sample" =
            !anyNA(animal_num))
cf$animal <- animal_num
cat("\nanimal numbers found:\n"); print(sort(unique(animal_num)))
cat("\nnuclei per animal:\n"); print(table(animal_num))

missing <- setdiff(PLOIDY_ANIMALS, unique(animal_num))
stopifnot("a sorted animal is absent from cf453 hepatocytes" = length(missing) == 0)

# Subset to the eight sorted animals.
cf8 <- subset(cf, subset = animal %in% PLOIDY_ANIMALS)
cat("\nsubset to the eight sorted animals:", ncol(cf8), "nuclei\n")

# The sex recorded in cf453 must agree with the sorting record of 00G. These are
# independent records of the same animals, so a mismatch is a sample swap and
# has to stop the comparison rather than be resolved.
# cf453 records sex inside `group` ("female_sd", "male_wd", ...) when there is
# no separate sex column.
if (!"sex" %in% colnames(cf8[[]]) && "group" %in% colnames(cf8[[]])) {
  cf8$sex <- sub("_.*$", "", as.character(cf8$group))
}
# All eight sorted animals must be standard diet; a western-diet animal here
# would mean the cf453 numbering does not map the way the sorting record says.
if ("group" %in% colnames(cf8[[]])) {
  cat("\ndiet groups among the eight sorted animals:\n")
  print(table(cf8$animal, as.character(cf8$group)))
  stopifnot("a sorted animal is not standard diet in cf453" =
              all(grepl("_sd$", as.character(cf8$group))))
}
if ("sex" %in% colnames(cf8[[]])) {
  sex_tab <- table(cf8$animal, as.character(cf8$sex))
  cat("\nsex by animal (cf453's own record):\n"); print(sex_tab)
  cf_sex <- colnames(sex_tab)[max.col(sex_tab, ties.method = "first")]
  names(cf_sex) <- rownames(sex_tab)
  agree <- vapply(names(cf_sex), function(a)
    identical(tolower(cf_sex[[a]]), unname(EXPECTED_SEX[a])), logical(1))
  if (!all(agree)) {
    stop("cf453 sex disagrees with the 00G sorting record for animals: ",
         paste(names(agree)[!agree], collapse = ", "))
  }
  cat("cf453 sex agrees with the 00G sorting record for all eight animals\n")
}

## Zonation, by 00G's rule ##

if (sum(grepl("^counts", Layers(cf8, assay = "RNA"))) > 1) {
  cf8 <- JoinLayers(cf8, assay = "RNA")
}
if (!"data" %in% Layers(cf8, assay = "RNA")) cf8 <- NormalizeData(cf8)

# Repo-relative, so this must be run from the repository root, exactly as 00G is.
zonation_gene_file <- "data/RNA/zonation/current/Zonation_Genes.csv"
stopifnot("run this from the repository root" = file.exists(zonation_gene_file))
zon <- read.csv(zonation_gene_file, stringsAsFactors = FALSE)
names(zon)[1:2] <- c("gene", "zone")

pc_markers <- base::intersect(zon$gene[zon$zone == "Pericentral"], rownames(cf8))
pp_markers <- base::intersect(zon$gene[zon$zone == "Periportal"],  rownames(cf8))
stopifnot(length(base::intersect(pc_markers, pp_markers)) == 0)

counts_mat <- GetAssayData(cf8, assay = "RNA", layer = "counts")
detection <- Matrix::rowMeans(counts_mat[c(pc_markers, pp_markers), , drop = FALSE] > 0)
det_tab <- data.frame(
  gene = names(detection),
  detection = as.numeric(detection),
  zone = ifelse(names(detection) %in% pc_markers, "Pericentral", "Periportal")
) %>% mutate(kept = detection >= 0.05 & detection <= 0.95) %>%
  arrange(zone, desc(detection))
write.csv(det_tab, file.path(out, "cf453_zonation_marker_detection.csv"), row.names = FALSE)

pc_markers <- det_tab$gene[det_tab$zone == "Pericentral" & det_tab$kept]
pp_markers <- det_tab$gene[det_tab$zone == "Periportal"  & det_tab$kept]
cat("\nmarkers used - pericentral:", length(pc_markers),
    ", periportal:", length(pp_markers), "\n")
stopifnot(length(pc_markers) >= 3, length(pp_markers) >= 3)

genes_detected <- Matrix::colSums(counts_mat > 0)
ucell_max_rank <- max(1000, round(stats::median(genes_detected)))
cat("median genes detected per nucleus:", stats::median(genes_detected),
    "| UCell maxRank:", ucell_max_rank, "\n")

cf8 <- AddModuleScore_UCell(cf8, features = list(PC = pc_markers, PP = pp_markers),
                            assay = "RNA", maxRank = ucell_max_rank,
                            name = "_UCell", ncores = 4)

n_pc <- Matrix::colSums(counts_mat[pc_markers, , drop = FALSE] > 0)
n_pp <- Matrix::colSums(counts_mat[pp_markers, , drop = FALSE] > 0)
cf8$scorable <- n_pc > 0 & n_pp > 0
cat("scorable nuclei:", sum(cf8$scorable), "/", ncol(cf8),
    sprintf("(%.0f%%)\n", 100 * mean(cf8$scorable)))

standardise <- function(x) (x - base::mean(x)) / stats::sd(x)
cf8$PC_z <- standardise(cf8$PC_UCell)
cf8$PP_z <- standardise(cf8$PP_UCell)
cf8$zonation_score <- cf8$PC_z - cf8$PP_z
cf8$zonation_score[!cf8$scorable] <- NA_real_
cf8$zonation_type <- ifelse(is.na(cf8$zonation_score), NA_character_,
                            ifelse(cf8$zonation_score > 0, "Pericentral", "Periportal"))

## Per-animal summary, in the shape of 00G's per_mouse_zonation.csv ##

per_animal <- cf8[[]] %>%
  mutate(mouse = paste0("mouse", animal),
         sex = unname(EXPECTED_SEX[as.character(animal)])) %>%
  group_by(mouse, sex) %>%
  summarise(n_nuclei = n(),
            n_pc = sum(zonation_type == "Pericentral", na.rm = TRUE),
            n_pp = sum(zonation_type == "Periportal", na.rm = TRUE),
            n_assigned = sum(!is.na(zonation_type)),
            median_umi = stats::median(nCount_RNA),
            median_genes = stats::median(nFeature_RNA),
            .groups = "drop") %>%
  mutate(pc_all = n_pc / n_nuclei,
         pc_assigned = n_pc / n_assigned,
         assignable = n_assigned / n_nuclei,
         ploidy_group = "unsorted",
         score_space = "cf453_unsorted")

cat("\n=== cf453 unsorted hepatocytes, per animal ===\n")
print(as.data.frame(per_animal), digits = 4)
write.csv(per_animal, file.path(out, "cf453_per_animal_zonation.csv"), row.names = FALSE)

f <- per_animal$pc_all[per_animal$sex == "female"]
m <- per_animal$pc_all[per_animal$sex == "male"]
tt <- stats::t.test(f, m)
wt <- suppressWarnings(stats::wilcox.test(f, m))
cat(sprintf(paste0("\nunsorted pericentral share: female %.4f (n=%d), male %.4f (n=%d)\n",
                   "difference (F - M) %+.4f, 95%% CI %+.4f to %+.4f, ",
                   "Welch p = %.4f, Wilcoxon p = %.4f\n"),
            mean(f), length(f), mean(m), length(m), mean(f) - mean(m),
            tt$conf.int[1], tt$conf.int[2], tt$p.value, wt$p.value))

write.csv(data.frame(
  comparison = "cf453_unsorted_female_minus_male",
  female_mean = mean(f), male_mean = mean(m),
  difference = mean(f) - mean(m),
  ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
  p_welch = tt$p.value, p_wilcoxon = wt$p.value
), file.path(out, "cf453_sex_test.csv"), row.names = FALSE)

saveRDS(cf8[[]], file.path(out, "cf453_hepatocyte_metadata_scored.rds"))
cat("\nDONE ->", out, "\n")
