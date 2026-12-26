#!/usr/bin/env Rscript
# Workflow 47 - Revision control Task 14: human support for Figure 6.
#
# Question: does a comparable steatosis axis in human liver move the same genes
# and the same lipid classes as the chronic Western diet does in the CF453 mouse
# cohort (Figure 7)?
#
# Public data (downloaded separately, outside the repository):
#   GSE202379  human liver single-nucleus RNA-seq across the NAFLD spectrum
#              (Nature 2024, PMID 38778114). 59 samples / 47 patients.
#   ST000915   Metabolomics Workbench, human liver tissue lipidomics,
#              88 samples (Normal/Steatosis/NASH/Cirrhosis), project PR000633.
#
# The plan and the decision rule are in docs/workflow_plans/47_human_fig6_support.md
# and were written before any estimand was computed.
#
# Stages
#   --stage=inventory  write results/revision_controls/task14_human_fig6/input_inventory.csv
#   --stage=slice      write the committed public slice under data/published/GSE202379/
#                      and data/published/ST000915/
#   --stage=analysis   run the prespecified analysis from the slice and the repository
#   --stage=all        (default) all three in order
#
# Options
#   --snrna-dir=PATH   directory holding the GSE202379 download and the prepared
#                      pseudobulk (default ~/public_data_downloads/task14_human_masld_snrna)
#   --lipid-dir=PATH   directory holding the ST000915 mwTab files
#                      (default ~/public_data_downloads/task14_human_liver_lipidomics)
#   --prep-dir=PATH    directory holding the flattened Seurat tables written by
#                      --stage=prepare. This is an INPUT directory, not a place to
#                      write results; use --output for that.
#   --output=PATH      directory for this script's own results - the inventory, the
#                      tables/ and panels/ folders, decision_rule.csv, all_statistics.csv
#                      and sessionInfo.txt. Relative paths are taken from the repository
#                      root. Default, unchanged: results/revision_controls/task14_human_fig6.
#                      It does NOT move the committed public slice, which stays in
#                      data/published/GSE202379/ and data/published/ST000915/ because it
#                      is tracked input data rather than a result. Use it to verify a run without overwriting
#                      the promoted folder.
#   --stage=prepare    read the GSE202379 Seurat object and flatten it to
#                      per-nucleus metadata, a sample x cell-type pseudobulk and
#                      a nucleus-count table (needs the 2.7 GB object; slow)
#
# Compute hygiene: OpenBLAS here opens one thread per core, so the script forces
# OPENBLAS_NUM_THREADS=1.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(stringsAsFactors = FALSE)

suppressWarnings(suppressMessages({
  library(Matrix)
  library(limma)
  library(edgeR)
  library(ggplot2)
}))

# ---------------------------------------------------------------- arguments --
args <- commandArgs(trailingOnly = TRUE)
# A run replaces the tracked results, so an option that is not known stops here instead of being ignored.
if (length(args) && !all(grepl("^--(stage|snrna-dir|lipid-dir|prep-dir|output)=.+$", args)))
  stop("Usage: [--stage=inventory|slice|analysis|all|prepare] [--snrna-dir=PATH] [--lipid-dir=PATH] [--prep-dir=PATH] [--output=PATH]", call. = FALSE)
arg_value <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}
stage <- arg_value("stage", "all")
if (!stage %in% c("inventory", "slice", "analysis", "all", "prepare")) stop("Unknown stage: ", stage, call. = FALSE)
snrna_dir <- path.expand(arg_value("snrna-dir", "~/public_data_downloads/task14_human_masld_snrna"))
lipid_dir <- path.expand(arg_value("lipid-dir", "~/public_data_downloads/task14_human_liver_lipidomics"))
prep_dir <- path.expand(arg_value("prep-dir", file.path(snrna_dir, "prepared")))

repo_root <- normalizePath(".", mustWork = TRUE)
# --output redirects only this script's own results. The default is the promoted folder,
# so a plain run behaves exactly as before; a relative path is resolved against the
# repository root, which is also how the default is written.
out_rel <- path.expand(arg_value("output", "results/revision_controls/task14_human_fig6"))
out_dir <- if (startsWith(out_rel, "/")) out_rel else file.path(repo_root, out_rel)
tab_dir <- file.path(out_dir, "tables")
panel_dir <- file.path(out_dir, "panels")
# One directory per source dataset, as data/published/ is organised by source.
slice_dir_rna <- file.path(repo_root, "data/published/GSE202379")
slice_dir_lipid <- file.path(repo_root, "data/published/ST000915")
slice_dirs <- c(slice_dir_rna, slice_dir_lipid)
for (d in c(out_dir, tab_dir, panel_dir, slice_dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

msg <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")
  flush.console()
}
sha256 <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  unname(tools::md5sum(path))  # placeholder, replaced below
}
# digest-free sha256 via the system tool (always present here)
sha256 <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  out <- system2("sha256sum", shQuote(path), stdout = TRUE, stderr = FALSE)
  sub("[[:space:]].*$", "", out[[1]])
}
bytes_of <- function(path) if (file.exists(path)) as.numeric(file.info(path)$size) else NA_real_

# Hard limits for anything written into the committed slice directories.
SLICE_MAX_BYTES <- 50000000

# ============================================================== 0. PREPARE ===
# Flatten the GSE202379 Seurat object. Separated from the analysis because it
# needs the 2.7 GB object, which is never committed.
stage_prepare <- function() {
  rds <- file.path(snrna_dir, "seurat", "GSE202379_SeuratObject_AllCells.rds")
  gz <- paste0(rds, ".gz")
  if (!file.exists(rds)) {
    if (!file.exists(gz)) stop("neither ", rds, " nor ", gz, " exists")
    # The GEO file is double gzipped: the outer layer must come off on disk,
    # because readRDS strips only one.
    msg("decompressing the outer gzip layer")
    system2("gunzip", c("-c", shQuote(gz)), stdout = rds)
  }
  dir.create(prep_dir, recursive = TRUE, showWarnings = FALSE)
  suppressWarnings(suppressMessages(library(SeuratObject)))
  msg("reading ", rds)
  obj <- readRDS(rds)
  md <- obj@meta.data
  md$cell_id <- rownames(md)
  utils::write.csv(md, gzfile(file.path(prep_dir, "gse202379_cell_metadata.csv.gz")), row.names = FALSE)
  ann <- as.character(md[["cell.annotation"]])
  samp <- as.character(md[["orig.ident"]])
  stopifnot(!anyNA(ann), !anyNA(samp))
  cnt <- as.data.frame(table(sample = samp, cell_type = ann))
  cnt <- cnt[cnt$Freq > 0, ]
  names(cnt)[3] <- "n_nuclei"
  utils::write.csv(cnt, file.path(prep_dir, "gse202379_nuclei_per_sample_celltype.csv"), row.names = FALSE)
  cm <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
  stopifnot(identical(colnames(cm), rownames(md)))
  f <- factor(paste(samp, ann, sep = "||"))
  ind <- Matrix::sparse.model.matrix(~ 0 + f)
  colnames(ind) <- levels(f)
  pb <- as.matrix(cm %*% ind)
  utils::write.csv(data.frame(gene = rownames(pb), pb, check.names = FALSE),
                   gzfile(file.path(prep_dir, "gse202379_pseudobulk_sample_celltype.csv.gz")),
                   row.names = FALSE)
  writeLines(c("annotation_column cell.annotation", "sample_column orig.ident",
               "assay RNA", paste("n_cells", ncol(cm)), paste("n_genes", nrow(cm))),
             file.path(prep_dir, "gse202379_prepare_keys.txt"))
  msg("prepare done")
}

# ============================================================ 1. INVENTORY ===
inventory_rows <- function() {
  R <- function(path, role, used, why) data.frame(
    file = path, scope = if (startsWith(path, "/")) "external download" else "repository",
    role = role, used = used, reason = why)

  ext_snrna <- file.path(snrna_dir, c(
    "GSE202379_series_matrix.txt.gz",
    "raw_tar/filelist.txt",
    "raw_tar/GSE202379_RAW.tar",
    "probe/probe_norm.csv.gz",
    "seurat/GSE202379_SeuratObject_AllCells.rds.gz",
    "seurat/GSE202379_SeuratObject_AllCells.rds"))
  ext_lip <- file.path(lipid_dir, c(
    paste0("mw_fetch/mwtab_AN00148", 5:9, ".txt"),
    "mw_fetch/mwtab_AN001490.txt",
    "mw_fetch/subjects_RT1.html",
    "mw_fetch/data_table_RT1.txt",
    "426e176b.out",
    "st000915_zip/ST000915.zip",
    "mwtab_ST000915.txt",
    "study_study_id_ST000915_mwtab.out",
    "study_study_id_ST000915_summary.out",
    "study_study_id_ST000915_factors.out"))
  prep <- file.path(prep_dir, c(
    "gse202379_cell_metadata.csv.gz",
    "gse202379_pseudobulk_sample_celltype.csv.gz",
    "gse202379_nuclei_per_sample_celltype.csv",
    "gse202379_prepare_keys.txt"))

  rows <- rbind(
    R(ext_snrna[1], "GEO series metadata (disease status, SAF, sex, age, patient, lobe)", "yes",
      "cross-checked against the Seurat object metadata; both must agree before use"),
    R(ext_snrna[2], "listing of the GEO RAW archive", "yes", "used to inventory the archive contents"),
    R(ext_snrna[3], "per-sample dense count CSVs (59 samples x raw+norm)", "no",
      "carries no cell-type annotation; hepatocyte identity would have to be re-derived. The authors' annotation in the Seurat object is preferred and is used instead"),
    R(ext_snrna[4], "one sample's norm_counts CSV from the RAW set", "no",
      "downloaded only to establish the format of the RAW archive members; no number rests on it"),
    R(ext_snrna[5], "GEO all-cells Seurat object, as served (double gzipped)", "yes",
      "source of the per-nucleus annotation and counts"),
    R(ext_snrna[6], "the same object after removing the outer gzip layer", "yes",
      "readRDS strips only one gzip layer; this is the file actually read"),
    R(ext_lip[1], "ST000915 analysis AN001485 mwTab (eicosanoids and free fatty acids)", "yes", "lipid abundances and per-sample factors"),
    R(ext_lip[2], "ST000915 analysis AN001486 mwTab (sterols and oxysterols)", "yes", "lipid abundances"),
    R(ext_lip[3], "ST000915 analysis AN001487 mwTab (cardiolipin, dolichol, coenzyme Q)", "yes", "lipid abundances"),
    R(ext_lip[4], "ST000915 analysis AN001488 mwTab (cholesteryl esters, triacylglycerols, diacylglycerols)", "yes", "lipid abundances"),
    R(ext_lip[5], "ST000915 analysis AN001489 mwTab (sphingolipids)", "yes", "lipid abundances"),
    R(ext_lip[6], "ST000915 analysis AN001490 mwTab (glycerophospholipids)", "yes", "lipid abundances"),
    R(ext_lip[7], "Metabolomics Workbench sample table (HTML)", "no",
      "holds the same GENDER/BMI/AGE fields as the mwTab SUBJECT_SAMPLE_FACTORS block; consulted only to confirm that per-sample sex is published, no number taken from it"),
    R(ext_lip[8], "Metabolomics Workbench 'download named metabolite data' response", "no",
      "returns an HTML sample listing, not a data matrix"),
    R(ext_lip[9], "ST000915 study metadata page (HTML)", "no",
      "used only to find the six analysis identifiers AN001485-AN001490; no number taken from it"),
    R(ext_lip[10], "ST000915 study download archive", "no",
      "contains bulk liver RNA-seq counts for the same cohort, not the lipidomics. Out of scope: the transcriptome arm of this task is prespecified on GSE202379 and is not substituted"),
    R(ext_lip[11], "attempted mwTab download, study_textformat_view without ANALYSIS_ID", "no", "returned zero bytes"),
    R(ext_lip[12], "Metabolomics Workbench REST /mwtab", "no", "REST returned an empty array"),
    R(ext_lip[13], "Metabolomics Workbench REST /summary", "no", "REST returned an empty array"),
    R(ext_lip[14], "Metabolomics Workbench REST /factors", "no", "REST returned an empty array"),
    R(prep[1], "per-nucleus metadata flattened from the Seurat object", "yes", "sample attributes and nucleus counts"),
    R(prep[2], "sample x cell-type pseudobulk counts", "yes", "source of the hepatocyte pseudobulk"),
    R(prep[3], "nucleus counts per sample and cell type", "yes", "QC and sample filtering"),
    R(prep[4], "record of the columns used by the prepare stage", "yes", "provenance"),

    R("data/RNA/pseudobulk_csv/wdsd_hepatocytes/counts_part001.csv",
      "CF453 whole-hepatocyte pseudobulk counts, 28 mice", "yes",
      "mouse side of the transcriptome comparison: the Western-diet effect on hepatocyte genes"),
    R("data/RNA/pseudobulk_csv/wdsd_hepatocytes/metadata_part001.csv",
      "CF453 hepatocyte profile metadata (mouse, sex, diet)", "yes", "design for the mouse fit"),
    R("data/RNA/pseudobulk_csv/wdsd_hepatocytes/identities_part001.csv",
      "CF453 hepatocyte profile identities", "no", "redundant with the metadata for this fit"),
    R("data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.csv",
      "hashes of the CF453 hepatocyte CSV parts and the source object", "yes", "provenance"),
    R("data/RNA/pseudobulk_csv/current_wdsd_zonation/metadata_part001.csv",
      "CF453 zone-resolved pseudobulk metadata", "no",
      "the human data have no zone annotation, so the comparison is made on whole hepatocytes"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/anchors_all_eligible_rebuilt.csv",
      "Figure 6 anchor selections (357 selections, 312 genes, 299 retained)", "yes",
      "the anchor gene set tested in the human steatosis axis"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/figure6_summary.csv",
      "Figure 6 reproduction counts", "yes", "cross-check of the anchor counts quoted here"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv",
      "the 40 selections / 35 genes drawn in Figure 7H", "yes", "the narrower anchor set, reported alongside the full set"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/class_shift_rebuilt.csv",
      "Figure 7J lipid-class association-enrichment shifts (120 estimates)", "yes",
      "secondary only: this is a shift in gene-lipid association enrichment, not in lipid abundance, so it is not commensurable with a human abundance shift"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv",
      "the same 6J estimates with their bootstrap intervals and contexts", "yes", "secondary"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv",
      sprintf("CF453 per-lipid diet effects within sex (%s lipids)", format(length(unique(utils::read.csv(
        "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv")$lipid)), big.mark = ",")), "yes",
      "mouse side of the lipidome comparison (contrasts diet_female and diet_male)"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/overview.csv",
      "CF453 per-gene direct diet contrasts", "no",
      "holds only diet x sex, diet x zone and the three-way interaction. Workflow 15 deliberately saves no gene-level diet main effect, so the direction the Western diet moves a gene is refitted here from the tracked hepatocyte pseudobulk instead"),
    R("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/network_pairs_rebuilt.csv",
      "the 24 Figure 7K gene-lipid pairs", "no",
      "gene-lipid pairing cannot be reproduced in human: the transcriptome and the lipidome come from different cohorts, so no sample carries both"),
    R("results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv",
      "the 173 sex-polarised zonation genes (Table S27 in the revised numbering)", "yes",
      "the zonation programme tested along the human steatosis axis"),
    R("results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_all_gene_t_statistics.csv",
      "the 20,123-gene background for that selection", "yes", "background for the competitive set test"),
    R("data/published/GSE210077/human_rahman_orthologs_resolved.csv",
      "mouse-human orthologue resolution (babelgene, one-to-one)", "yes",
      "the repository's existing orthologue mapping; no new mapping source is introduced"),
    R("scripts/core/lipid_classes.R", "the single lipid-class vocabulary", "yes", "class harmonisation on both sides"),
    R("scripts/figures/fcgl_theme.R", "house panel style", "yes", "figure panel")
  )
  rows$file <- ifelse(rows$scope == "repository", rows$file, rows$file)
  abs <- ifelse(rows$scope == "repository", file.path(repo_root, rows$file), rows$file)
  rows$bytes <- vapply(abs, bytes_of, 1)
  rows$sha256 <- vapply(abs, sha256, "")
  rows$exists <- file.exists(abs)
  rows[, c("file", "scope", "role", "used", "reason", "bytes", "sha256", "exists")]
}

stage_inventory <- function() {
  inv <- inventory_rows()
  utils::write.csv(inv, file.path(out_dir, "input_inventory.csv"), row.names = FALSE)
  msg("inventory: ", nrow(inv), " candidate files, ", sum(inv$used == "yes"), " used, ",
      sum(inv$used == "no"), " not used, ", sum(!inv$exists), " missing")
  invisible(inv)
}

if (stage == "prepare") { stage_prepare(); quit(status = 0) }
if (stage %in% c("inventory", "all")) stage_inventory()
if (stage == "inventory") quit(status = 0)

# ================================================================ 2. SLICE ===
# Build the committed public slice. Everything quotable downstream reads from
# data/published/GSE202379/ and data/published/ST000915/, never from the download
# directory.

parse_mwtab <- function(path) {
  ln <- readLines(path, warn = FALSE)
  i0 <- grep("^MS_METABOLITE_DATA_START", ln)
  i1 <- grep("^MS_METABOLITE_DATA_END", ln)
  stopifnot(length(i0) == 1L, length(i1) == 1L)
  blk <- ln[(i0 + 1):(i1 - 1)]
  samples <- strsplit(blk[[1]], "\t")[[1]][-1]
  rows <- strsplit(blk[-(1:2)], "\t")
  met <- vapply(rows, `[`, "", 1L)
  mat <- t(vapply(rows, function(r) suppressWarnings(as.numeric(r[-1])), numeric(length(samples))))
  rownames(mat) <- met
  colnames(mat) <- samples

  units <- trimws(sub("^MS_METABOLITE_DATA:UNITS[[:space:]]*", "",
                      grep("^MS_METABOLITE_DATA:UNITS", ln, value = TRUE)[[1]]))
  an <- sub(".*ANALYSIS_ID:([A-Z0-9]+).*", "\\1", ln[[1]])

  ssf <- grep("^SUBJECT_SAMPLE_FACTORS", ln, value = TRUE)
  ssf <- ssf[!grepl("SUBJECT\\(optional\\)", ssf)]
  parts <- strsplit(ssf, "\t")
  smd <- data.frame(
    sample = vapply(parts, function(p) trimws(p[[3]]), ""),
    group = vapply(parts, function(p) trimws(sub("^Diagnosis:", "", p[[4]])), ""),
    extra = vapply(parts, function(p) if (length(p) >= 5) trimws(p[[5]]) else "", "")
  )
  kv <- function(x, key) {
    m <- regmatches(x, regexpr(paste0(key, "=[^;]*"), x))
    out <- rep(NA_character_, length(x))
    out[lengths(m) > 0 | nzchar(m)] <- trimws(sub(paste0(key, "="), "", m))
    out[out == "-"] <- NA_character_
    out
  }
  smd$sex <- kv(smd$extra, "GENDER")
  smd$bmi <- suppressWarnings(as.numeric(kv(smd$extra, "BMI")))
  smd$ethnicity <- kv(smd$extra, "ETHNICITY")
  smd$age <- suppressWarnings(as.numeric(kv(smd$extra, "AGE")))
  smd$ast <- suppressWarnings(as.numeric(kv(smd$extra, "AST")))
  smd$alt <- suppressWarnings(as.numeric(kv(smd$extra, "ALT")))
  smd$extra <- NULL
  list(analysis = an, units = units, matrix = mat, samples = smd)
}

human_lipid_class <- function(x, analysis = NA_character_) {
  cls <- rep(NA_character_, length(x))
  # AN001486 is the sterol and oxysterol panel in its entirety; the plan assigns
  # all of it to the mouse ST class.
  cls[!is.na(analysis) & analysis == "AN001486"] <- "ST"
  cls[grepl("^FA\\(", x)] <- "FA"
  cls[grepl("^CL \\(", x)] <- "CL"
  cls[grepl("^CoQ-", x)] <- "CoQ"
  cls[grepl("^CE\\(", x)] <- "CE"
  cls[grepl("^TG\\(", x)] <- "TG"
  cls[grepl("^1,2-DG\\(", x)] <- "DG"
  for (p in c("PA", "PC", "PE", "PI", "PS", "PG", "BMP", "LPC", "LPE", "LPG", "LPI")) {
    cls[grepl(paste0("^", p, "\\("), x)] <- p
  }
  sph <- grepl("Cer$|Sphingomyelin$|HexCer$|GlcCer$|GalCer$", x)
  cls[sph & grepl("Sphingomyelin$", x)] <- "SM"
  cls[sph & grepl("HexCer$", x)] <- "HexCer"
  cls[sph & grepl("[^x]Cer$", x) & !grepl("HexCer$|GlcCer$|GalCer$", x)] <- "Cer"
  # fixed before any estimate: isomer-resolved duplicates of HexCer are dropped,
  # 1-deoxy species and the free sphingoid bases have no mouse class
  cls[grepl("GlcCer$|GalCer$", x)] <- NA_character_
  cls[grepl("1-deoxyCer$", x)] <- NA_character_
  cls
}

stage_slice <- function() {
  # ---- human transcriptome -------------------------------------------------
  pb <- utils::read.csv(gzfile(file.path(prep_dir, "gse202379_pseudobulk_sample_celltype.csv.gz")),
                        check.names = FALSE)
  rn <- pb$gene; pb$gene <- NULL
  pb <- as.matrix(pb); rownames(pb) <- rn
  keep <- grepl("\\|\\|Hepatocytes$", colnames(pb))
  hep <- pb[, keep, drop = FALSE]
  colnames(hep) <- sub("\\|\\|Hepatocytes$", "", colnames(hep))
  storage.mode(hep) <- "integer"
  msg("hepatocyte pseudobulk: ", nrow(hep), " genes x ", ncol(hep), " samples")

  md <- utils::read.csv(gzfile(file.path(prep_dir, "gse202379_cell_metadata.csv.gz")))
  cols <- c("orig.ident", "Patient.ID", "Disease.status", "non.NAFLD.disease", "Lobe",
            "SAF.Score", "Steatosis", "Ballooning", "Inflammation", "Gender", "Age",
            "BMI", "Ethnic.group")
  smd <- md[!duplicated(md$orig.ident), cols]
  names(smd) <- c("sample", "patient_id", "disease_status", "non_nafld_disease", "lobe",
                  "saf_score", "steatosis", "ballooning", "inflammation", "sex", "age",
                  "bmi", "ethnic_group")
  nuc <- utils::read.csv(file.path(prep_dir, "gse202379_nuclei_per_sample_celltype.csv"))
  tot <- tapply(nuc$n_nuclei, nuc$sample, sum)
  hepn <- tapply(nuc$n_nuclei[nuc$cell_type == "Hepatocytes"],
                 nuc$sample[nuc$cell_type == "Hepatocytes"], sum)
  smd$n_nuclei_total <- as.integer(tot[smd$sample])
  smd$n_nuclei_hepatocyte <- as.integer(hepn[smd$sample])
  smd <- smd[match(colnames(hep), smd$sample), ]
  stopifnot(identical(smd$sample, colnames(hep)))

  # GEO series matrix, parsed by key rather than by row: several samples are
  # missing a characteristic, which shifts the remaining fields.
  sm <- readLines(gzfile(file.path(snrna_dir, "GSE202379_series_matrix.txt.gz")))
  grab <- function(tag) {
    i <- grep(paste0("^!", tag, "\t"), sm)
    lapply(i, function(k) gsub('^"|"$', "", strsplit(sm[k], "\t")[[1]][-1]))
  }
  ti <- grab("Sample_title")[[1]]; ac <- grab("Sample_geo_accession")[[1]]
  ch <- grab("Sample_characteristics_ch1")
  keys <- unique(unlist(lapply(ch, function(v) sub(":.*", "", v[nzchar(v)]))))
  geo <- data.frame(gsm = ac, title = ti)
  for (k in keys) geo[[gsub("[^a-z]", "_", k)]] <- NA_character_
  for (j in seq_along(ti)) for (r in seq_along(ch)) {
    v <- ch[[r]][j]
    if (!nzchar(v)) next
    geo[[gsub("[^a-z]", "_", sub(":.*", "", v))]][j] <- trimws(sub("^[^:]*:", "", v))
  }
  geo$barcode <- sub("^.*-", "", geo$title)
  utils::write.csv(geo, file.path(slice_dir_rna, "gse202379_geo_series_metadata.csv"), row.names = FALSE)

  utils::write.csv(smd, file.path(slice_dir_rna, "gse202379_samples.csv"), row.names = FALSE)
  utils::write.csv(nuc, file.path(slice_dir_rna, "gse202379_nuclei_per_sample_celltype.csv"), row.names = FALSE)
  utils::write.csv(data.frame(gene = rownames(hep), hep, check.names = FALSE),
                   gzfile(file.path(slice_dir_rna, "gse202379_hepatocyte_pseudobulk_counts.csv.gz")),
                   row.names = FALSE)

  # ---- human lipidome ------------------------------------------------------
  ans <- c("AN001485", "AN001486", "AN001487", "AN001488", "AN001489", "AN001490")
  parsed <- lapply(ans, function(a) parse_mwtab(file.path(lipid_dir, "mw_fetch", paste0("mwtab_", a, ".txt"))))
  samp_sets <- lapply(parsed, function(p) sort(colnames(p$matrix)))
  stopifnot(all(vapply(samp_sets, identical, TRUE, samp_sets[[1]])))
  samples <- colnames(parsed[[1]]$matrix)
  long <- do.call(rbind, lapply(parsed, function(p) {
    m <- p$matrix[, samples, drop = FALSE]
    data.frame(analysis = p$analysis, units = p$units, lipid = rownames(m), m, check.names = FALSE)
  }))
  long$lipid_class <- human_lipid_class(long$lipid, long$analysis)
  utils::write.csv(long, file.path(slice_dir_lipid, "st000915_lipid_matrix.csv"), row.names = FALSE)

  lmd <- parsed[[1]]$samples
  for (p in parsed[-1]) {
    o <- p$samples[match(lmd$sample, p$samples$sample), ]
    stopifnot(identical(lmd$group, o$group), identical(lmd$sex, o$sex))
  }
  lmd <- lmd[match(samples, lmd$sample), ]
  utils::write.csv(lmd, file.path(slice_dir_lipid, "st000915_samples.csv"), row.names = FALSE)

  slice_files <- list.files(slice_dirs, full.names = TRUE)
  sizes <- file.info(slice_files)$size
  stopifnot(all(sizes < SLICE_MAX_BYTES))
  stopifnot(!any(grepl("\\.rds$", basename(slice_files), ignore.case = TRUE)))
  msg("slice written: ", length(sizes), " files, largest ", max(sizes), " bytes")
  invisible(TRUE)
}

if (stage %in% c("slice", "all")) stage_slice()
if (stage == "slice") quit(status = 0)

# ============================================================= 3. ANALYSIS ===

SEED <- 20261220L
NBOOT <- 2000L

STATS <- list()
add_stat <- function(id, section, quantity, estimate, low = NA_real_, high = NA_real_,
                     p = NA_real_, n = NA_real_, note = "") {
  STATS[[length(STATS) + 1L]] <<- data.frame(
    id = id, section = section, quantity = quantity, estimate = estimate,
    ci_low = low, ci_high = high, p = p, n = n, note = note)
  invisible(NULL)
}

boot_spearman <- function(x, y, nboot = NBOOT, seed = SEED) {
  set.seed(seed)
  n <- length(x)
  out <- numeric(nboot)
  for (b in seq_len(nboot)) {
    i <- sample.int(n, n, replace = TRUE)
    out[b] <- suppressWarnings(stats::cor(x[i], y[i], method = "spearman"))
  }
  stats::quantile(out[is.finite(out)], c(0.025, 0.975), names = FALSE)
}

concordance <- function(a, b) {
  ok <- is.finite(a) & is.finite(b) & a != 0 & b != 0
  k <- sum(sign(a[ok]) == sign(b[ok]))
  n <- sum(ok)
  bt <- stats::binom.test(k, n, 0.5)
  list(k = k, n = n, est = k / n, low = bt$conf.int[[1]], high = bt$conf.int[[2]], p = bt$p.value)
}

stage_analysis <- function() {
  source(file.path(repo_root, "scripts/core/lipid_classes.R"), local = TRUE)

  ## ---- 3.1 mouse hepatocyte Western-diet effect ---------------------------
  mc <- utils::read.csv(file.path(repo_root, "data/RNA/pseudobulk_csv/wdsd_hepatocytes/counts_part001.csv"),
                        check.names = FALSE)
  mg <- mc[[1]]; mc <- as.matrix(mc[, -1, drop = FALSE]); rownames(mc) <- mg
  mmd <- utils::read.csv(file.path(repo_root, "data/RNA/pseudobulk_csv/wdsd_hepatocytes/metadata_part001.csv"),
                         check.names = FALSE)
  mmd <- mmd[match(colnames(mc), mmd$.profile_id), ]
  stopifnot(identical(mmd$.profile_id, colnames(mc)))
  grp <- factor(gsub("-", "_", mmd$group))
  msg("mouse hepatocyte profiles: ", ncol(mc), " in ", paste(levels(grp), table(grp), collapse = ", "))

  dge <- edgeR::DGEList(counts = mc, group = grp)
  keep <- edgeR::filterByExpr(dge, group = grp)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  des <- stats::model.matrix(~ 0 + grp)
  colnames(des) <- levels(grp)
  v <- limma::voom(dge, des, adaptive.span = FALSE)
  fit <- limma::lmFit(v, des)
  cm <- limma::makeContrasts(
    diet_main = ((female_wd + male_wd) - (female_sd + male_sd)) / 2,
    diet_female = female_wd - female_sd,
    diet_male = male_wd - male_sd,
    levels = des)
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, cm))
  mouse <- do.call(rbind, lapply(colnames(cm), function(cn) {
    tt <- limma::topTable(fit2, coef = cn, number = Inf, sort.by = "none")
    data.frame(gene = rownames(tt), contrast = cn, log2FC = tt$logFC, t = tt$t,
               p = tt$P.Value, q = tt$adj.P.Val)
  }))
  utils::write.csv(mouse, file.path(tab_dir, "mouse_hepatocyte_diet_effects.csv"), row.names = FALSE)
  msg("mouse genes after filtering: ", sum(keep))
  add_stat("D1", "design", "mouse CF453 hepatocyte profiles", ncol(mc), n = ncol(mc),
           note = "7 per sex x diet group")
  add_stat("D2", "design", "mouse genes retained by filterByExpr", sum(keep), n = sum(keep), note = "")
  add_stat("D3", "mouse", "genes with |diet_main| BH q <= 0.05", sum(mouse$q[mouse$contrast == "diet_main"] <= 0.05),
           n = sum(keep), note = "refitted here; Workflow 15 saves no gene-level diet main effect")

  ## ---- 3.2 human hepatocyte steatosis slope -------------------------------
  hp <- utils::read.csv(gzfile(file.path(slice_dir_rna, "gse202379_hepatocyte_pseudobulk_counts.csv.gz")),
                        check.names = FALSE)
  hg <- hp$gene; hp$gene <- NULL; hp <- as.matrix(hp); rownames(hp) <- hg
  hs <- utils::read.csv(file.path(slice_dir_rna, "gse202379_samples.csv"), check.names = FALSE)
  hs <- hs[match(colnames(hp), hs$sample), ]
  stopifnot(identical(hs$sample, colnames(hp)))

  hs$n_nuclei_hepatocyte <- as.numeric(hs$n_nuclei_hepatocyte)
  pass_nuclei <- hs$n_nuclei_hepatocyte >= 100
  add_stat("D4", "design", "human samples with at least 100 hepatocyte nuclei", sum(pass_nuclei),
           n = nrow(hs), note = paste0("minimum ", min(hs$n_nuclei_hepatocyte), " nuclei"))

  graded <- hs$steatosis %in% c("0", "1", "2", "3") & pass_nuclei
  hsg <- hs[graded, ]
  n_pat <- length(unique(hsg$patient_id))
  add_stat("D5", "design", "human SAF-graded samples in the primary set", nrow(hsg), n = nrow(hsg),
           note = paste0(n_pat, " distinct patients; repeated measures ",
                         if (n_pat == nrow(hsg)) "absent" else "present"))
  msg("human primary set: ", nrow(hsg), " samples from ", n_pat, " patients")

  fit_human <- function(samples_df, score, block = NULL, label = "") {
    sub <- hp[, samples_df$sample, drop = FALSE]
    sex <- factor(samples_df$sex)
    age <- as.numeric(samples_df$age)
    design <- if (nlevels(sex) > 1) stats::model.matrix(~ score + sex + age)
              else stats::model.matrix(~ score + age)
    d <- edgeR::DGEList(counts = sub)
    k <- edgeR::filterByExpr(d, design = design)
    d <- d[k, , keep.lib.sizes = FALSE]
    d <- edgeR::calcNormFactors(d)
    vv <- limma::voom(d, design, adaptive.span = FALSE)
    if (is.null(block)) {
      ff <- limma::eBayes(limma::lmFit(vv, design))
      consensus <- NA_real_
    } else {
      dc <- limma::duplicateCorrelation(vv, design, block = block)
      consensus <- dc$consensus.correlation
      ff <- limma::eBayes(limma::lmFit(vv, design, block = block, correlation = consensus))
    }
    tt <- limma::topTable(ff, coef = "score", number = Inf, sort.by = "none")
    list(table = data.frame(gene = rownames(tt), log2FC = tt$logFC, t = tt$t,
                            p = tt$P.Value, q = tt$adj.P.Val),
         n_genes = sum(k), n_samples = ncol(sub), consensus = consensus, label = label)
  }

  hum <- fit_human(hsg, as.numeric(hsg$steatosis), label = "steatosis S0-S3")
  utils::write.csv(hum$table, file.path(tab_dir, "human_steatosis_gene_effects.csv"), row.names = FALSE)
  add_stat("D6", "design", "human genes retained by filterByExpr", hum$n_genes, n = hum$n_genes, note = "")
  add_stat("H1", "human", "genes with a steatosis slope at BH q <= 0.05",
           sum(hum$table$q <= 0.05), n = hum$n_genes, note = "log2 per SAF steatosis grade")

  ## ---- 3.3 orthologues ----------------------------------------------------
  ort <- utils::read.csv(file.path(repo_root, "data/published/GSE210077/human_rahman_orthologs_resolved.csv"))
  o1 <- ort[ort$n_human == 1, c("mouse", "human", "method")]
  o1 <- o1[!(o1$human %in% o1$human[duplicated(o1$human)]), ]
  o1 <- o1[!duplicated(o1$mouse), ]
  add_stat("O1", "orthologues", "one-to-one mouse-human orthologue pairs", nrow(o1), n = nrow(o1),
           note = "babelgene/homologene resolution shipped in data/published/GSE210077")

  anchors <- utils::read.csv(file.path(repo_root,
    "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/anchors_all_eligible_rebuilt.csv"))
  anchor_genes <- sort(unique(anchors$gene))
  panel_anchors <- sort(unique(utils::read.csv(file.path(repo_root,
    "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv"))$gene))
  add_stat("A1", "anchors", "Figure 6 anchor selections", nrow(anchors), n = nrow(anchors),
           note = paste0(sum(anchors$retained), " of ", nrow(anchors), " retained"))
  add_stat("A2", "anchors", "unique Figure 6 anchor genes", length(anchor_genes), n = length(anchor_genes), note = "")
  add_stat("A3", "anchors", "unique genes drawn in Figure 7H", length(panel_anchors), n = length(panel_anchors), note = "")

  mdm <- mouse[mouse$contrast == "diet_main", ]
  pair <- merge(o1, mdm[, c("gene", "log2FC", "t", "q")], by.x = "mouse", by.y = "gene")
  names(pair)[match(c("log2FC", "t", "q"), names(pair))] <- c("mouse_log2FC", "mouse_t", "mouse_q")
  pair <- merge(pair, hum$table, by.x = "human", by.y = "gene")
  names(pair)[match(c("log2FC", "t", "p", "q"), names(pair))] <-
    c("human_log2FC_per_grade", "human_t", "human_p", "human_q")
  pair$is_anchor <- pair$mouse %in% anchor_genes
  pair$is_panel_anchor <- pair$mouse %in% panel_anchors
  # is_zonation is filled in by the P2 section below; the table is written there,
  # once every flag it carries is final.
  pair$is_zonation <- FALSE

  add_stat("O2", "orthologues", "genes measured in both cohorts with a one-to-one orthologue",
           nrow(pair), n = nrow(pair), note = "")
  add_stat("O3", "orthologues", "Figure 6 anchor genes that map and are measured in both",
           sum(pair$is_anchor), n = length(anchor_genes),
           note = paste0(sum(pair$is_anchor), " of ", length(anchor_genes), " anchors"))
  add_stat("O4", "orthologues", "Figure 7H panel genes that map and are measured in both",
           sum(pair$is_panel_anchor), n = length(panel_anchors), note = "")

  ## ---- 3.4 P1 -------------------------------------------------------------
  p1 <- function(df, tag, section) {
    ct <- suppressWarnings(stats::cor.test(df$mouse_log2FC, df$human_log2FC_per_grade,
                                           method = "spearman", exact = FALSE))
    ci <- boot_spearman(df$mouse_log2FC, df$human_log2FC_per_grade)
    cc <- concordance(df$mouse_log2FC, df$human_log2FC_per_grade)
    add_stat(paste0(tag, "_rho"), section,
             "Spearman rho, mouse Western-diet log2 against human steatosis log2 per grade",
             unname(ct$estimate), ci[[1]], ci[[2]], ct$p.value, nrow(df), "")
    add_stat(paste0(tag, "_conc"), section, "sign concordance",
             cc$est, cc$low, cc$high, cc$p, cc$n,
             paste0(cc$k, " of ", cc$n, " genes agree in sign"))
    list(rho = unname(ct$estimate), rho_low = ci[[1]], rho_high = ci[[2]], rho_p = ct$p.value,
         conc = cc)
  }
  anc <- pair[pair$is_anchor, ]
  bgd <- pair[!pair$is_anchor, ]
  P1_anchor <- p1(anc, "P1a", "P1 transcriptome (primary)")
  P1_bg <- p1(bgd, "P1b", "P1 transcriptome (background)")

  set.seed(SEED)
  dconc <- numeric(NBOOT)
  for (b in seq_len(NBOOT)) {
    ia <- sample.int(nrow(anc), nrow(anc), replace = TRUE)
    ib <- sample.int(nrow(bgd), nrow(bgd), replace = TRUE)
    dconc[b] <- concordance(anc$mouse_log2FC[ia], anc$human_log2FC_per_grade[ia])$est -
                concordance(bgd$mouse_log2FC[ib], bgd$human_log2FC_per_grade[ib])$est
  }
  dq <- stats::quantile(dconc, c(0.025, 0.975), names = FALSE)
  add_stat("P1c_diff", "P1 transcriptome (specificity)",
           "anchor minus background sign concordance",
           P1_anchor$conc$est - P1_bg$conc$est, dq[[1]], dq[[2]], NA_real_,
           nrow(anc) + nrow(bgd), "bootstrap over genes in each group")

  P1_panel <- p1(pair[pair$is_panel_anchor, ], "S4", "S4 Figure 7H panel anchors (secondary)")

  ## ---- 3.5 P2 zonation ----------------------------------------------------
  zon <- utils::read.csv(file.path(repo_root,
    "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv"))
  zbg <- utils::read.csv(file.path(repo_root,
    "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_all_gene_t_statistics.csv"))
  zgenes <- sort(unique(zon$gene))
  add_stat("Z1", "P2 zonation", "sex-polarised zonation genes in Table S13", length(zgenes),
           n = nrow(zbg), note = paste0("background ", nrow(zbg), " genes"))
  pair$is_zonation <- pair$mouse %in% zgenes
  add_stat("Z2", "P2 zonation", "zonation genes that map and are measured in both",
           sum(pair$is_zonation), n = length(zgenes), note = "")
  utils::write.csv(pair, file.path(tab_dir, "gene_level_mouse_human_comparison.csv"), row.names = FALSE)

  stat_vec <- pair$human_t
  names(stat_vec) <- pair$mouse
  idx <- list(zonation = which(pair$is_zonation))
  cam <- limma::cameraPR(stat_vec, idx)
  add_stat("P2_camera", "P2 zonation (primary)",
           "cameraPR competitive set test of the zonation programme on the human steatosis t",
           NA_real_, NA_real_, NA_real_, cam$PValue[[1]], cam$NGenes[[1]],
           paste0("direction ", cam$Direction[[1]],
                  "; single set, so no FDR is defined within the test"))

  az <- abs(pair$human_t[pair$is_zonation]); ao <- abs(pair$human_t[!pair$is_zonation])
  set.seed(SEED)
  dd <- numeric(NBOOT)
  for (b in seq_len(NBOOT)) {
    dd[b] <- mean(sample(az, length(az), TRUE)) - mean(sample(ao, length(ao), TRUE))
  }
  ddq <- stats::quantile(dd, c(0.025, 0.975), names = FALSE)
  add_stat("P2_meandiff", "P2 zonation (descriptive)",
           "mean absolute human steatosis t, zonation set minus background",
           mean(az) - mean(ao), ddq[[1]], ddq[[2]], NA_real_, length(az) + length(ao), "")
  utils::write.csv(data.frame(set = "TableS13 sex-polarised zonation",
                              n_genes = cam$NGenes[[1]], direction = cam$Direction[[1]],
                              p = cam$PValue[[1]],
                              mean_abs_t_set = mean(az), mean_abs_t_background = mean(ao)),
                   file.path(tab_dir, "zonation_set_test.csv"), row.names = FALSE)

  ## ---- 3.6 human lipid species effects ------------------------------------
  L <- utils::read.csv(file.path(slice_dir_lipid, "st000915_lipid_matrix.csv"), check.names = FALSE)
  LS <- utils::read.csv(file.path(slice_dir_lipid, "st000915_samples.csv"), check.names = FALSE)
  val_cols <- setdiff(names(L), c("analysis", "units", "lipid", "lipid_class"))
  LS <- LS[match(val_cols, LS$sample), ]
  stopifnot(identical(LS$sample, val_cols))
  mat <- as.matrix(L[, val_cols, drop = FALSE])
  rownames(mat) <- paste(L$analysis, L$lipid, sep = ":")
  grpL <- factor(LS$group, levels = c("Normal", "Steatosis", "NASH", "Cirrhosis"))
  sexL <- factor(LS$sex)
  ageL <- as.numeric(LS$age)
  add_stat("L1", "lipidome design", "ST000915 samples", ncol(mat), n = ncol(mat),
           note = paste(paste0(levels(grpL), " ", as.integer(table(grpL))), collapse = ", "))
  add_stat("L2", "lipidome design", "ST000915 named species parsed", nrow(mat), n = nrow(mat),
           note = paste0(sum(!is.na(L$lipid_class)), " assigned to a mouse lipid class"))
  add_stat("L3", "lipidome design", "per-sample sex published in the mwTab", sum(!is.na(LS$sex)),
           n = nrow(LS), note = "SUBJECT_SAMPLE_FACTORS GENDER field; no imputation needed")

  lipid_fit <- function(target, keep_sex = TRUE, sex_subset = NULL) {
    sel <- rep(TRUE, ncol(mat))
    if (!is.null(sex_subset)) sel <- LS$sex == sex_subset
    m <- mat[, sel, drop = FALSE]
    g <- droplevels(grpL[sel]); s <- droplevels(sexL[sel]); a <- ageL[sel]
    res <- lapply(seq_len(nrow(m)), function(i) {
      y <- m[i, ]
      ok <- is.finite(y) & y > 0
      frac <- mean(ok)
      n_ref <- sum(ok & g == "Normal"); n_tar <- sum(ok & g == target)
      if (frac < 0.70 || n_ref < 5 || n_tar < 5)
        return(data.frame(log2FC = NA_real_, se = NA_real_, t = NA_real_, p = NA_real_,
                          n = sum(ok), frac_present = frac))
      d <- data.frame(y = log2(y[ok]), g = g[ok], s = s[ok], a = a[ok])
      form <- if (keep_sex && nlevels(droplevels(d$s)) > 1) y ~ g + s + a else y ~ g + a
      fitl <- stats::lm(form, data = d)
      co <- summary(fitl)$coefficients
      rn <- paste0("g", target)
      if (!rn %in% rownames(co))
        return(data.frame(log2FC = NA_real_, se = NA_real_, t = NA_real_, p = NA_real_,
                          n = sum(ok), frac_present = frac))
      data.frame(log2FC = co[rn, 1], se = co[rn, 2], t = co[rn, 3], p = co[rn, 4],
                 n = sum(ok), frac_present = frac)
    })
    out <- do.call(rbind, res)
    cbind(data.frame(analysis = L$analysis, lipid = L$lipid, lipid_class = L$lipid_class,
                     contrast = paste0(target, "_vs_Normal")), out)
  }

  hl_ste <- lipid_fit("Steatosis")
  hl_nash <- lipid_fit("NASH")
  hl_cirr <- lipid_fit("Cirrhosis")
  human_lipids <- rbind(hl_ste, hl_nash, hl_cirr)
  utils::write.csv(human_lipids, file.path(tab_dir, "human_lipid_species_effects.csv"), row.names = FALSE)
  add_stat("L4", "lipidome design", "species passing the 70% presence and 5-per-group filter, Steatosis vs Normal",
           sum(!is.na(hl_ste$log2FC)), n = nrow(hl_ste), note = "")

  ## ---- 3.7 mouse lipid class means and P3 ---------------------------------
  ml <- utils::read.csv(file.path(repo_root,
    "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv"))
  mlf <- ml[ml$contrast == "diet_female", c("lipid", "lipid_class", "effect")]
  mlm <- ml[ml$contrast == "diet_male", c("lipid", "effect")]
  mlw <- merge(mlf, mlm, by = "lipid", suffixes = c("_female", "_male"))
  mlw$diet_mean <- (mlw$effect_female + mlw$effect_male) / 2
  mlw$class <- harmonised_lipid_class(mlw$lipid_class)
  mouse_cls <- stats::aggregate(cbind(diet_mean, effect_female, effect_male) ~ class, mlw, mean)
  mouse_cls$n_mouse <- as.integer(table(mlw$class)[mouse_cls$class])

  class_compare <- function(hl, tag, section, mouse_col = "diet_mean", human_label = "") {
    h <- hl[!is.na(hl$log2FC) & !is.na(hl$lipid_class), ]
    agg <- stats::aggregate(log2FC ~ lipid_class, h, mean)
    agg$n_human <- as.integer(table(h$lipid_class)[agg$lipid_class])
    cc <- merge(mouse_cls, agg, by.x = "class", by.y = "lipid_class")
    cc <- cc[cc$n_mouse >= lipid_class_min_species & cc$n_human >= lipid_class_min_species, ]
    cc$mouse_estimate <- cc[[mouse_col]]
    cc$human_estimate <- cc$log2FC
    ct <- suppressWarnings(stats::cor.test(cc$mouse_estimate, cc$human_estimate,
                                           method = "spearman", exact = FALSE))
    ci <- boot_spearman(cc$mouse_estimate, cc$human_estimate)
    co <- concordance(cc$mouse_estimate, cc$human_estimate)
    add_stat(paste0(tag, "_rho"), section,
             paste0("Spearman rho across lipid classes, mouse Western-diet log2 against human ", human_label),
             unname(ct$estimate), ci[[1]], ci[[2]], ct$p.value, nrow(cc),
             paste0("classes: ", paste(cc$class, collapse = " ")))
    add_stat(paste0(tag, "_conc"), section, "sign concordance across classes",
             co$est, co$low, co$high, co$p, co$n, paste0(co$k, " of ", co$n, " classes agree in sign"))
    list(table = cc, rho = unname(ct$estimate), low = ci[[1]], high = ci[[2]],
         p = ct$p.value, conc = co)
  }

  P3 <- class_compare(hl_ste, "P3", "P3 lipidome (primary)", "diet_mean", "Steatosis minus Normal log2")
  S5 <- class_compare(hl_nash, "S5", "S5 lipidome, NASH ordering (secondary)", "diet_mean", "NASH minus Normal log2")
  S5c <- class_compare(hl_cirr, "S5c", "S5 lipidome, cirrhosis ordering (secondary)", "diet_mean", "Cirrhosis minus Normal log2")
  utils::write.csv(P3$table, file.path(tab_dir, "lipid_class_comparison.csv"), row.names = FALSE)
  utils::write.csv(rbind(cbind(contrast = "Steatosis_vs_Normal", P3$table),
                         cbind(contrast = "NASH_vs_Normal", S5$table),
                         cbind(contrast = "Cirrhosis_vs_Normal", S5c$table)),
                   file.path(tab_dir, "lipid_class_comparison_all_contrasts.csv"), row.names = FALSE)

  ## ---- 3.8 S1 sex-stratified ----------------------------------------------
  for (sx in c("F", "M")) {
    sub <- hsg[hsg$sex == sx, ]
    hf <- fit_human(sub, as.numeric(sub$steatosis), label = paste0("steatosis, ", sx))
    pp <- merge(o1, mdm[, c("gene", "log2FC")], by.x = "mouse", by.y = "gene")
    names(pp)[names(pp) == "log2FC"] <- "mouse_log2FC"
    mws <- mouse[mouse$contrast == (if (sx == "F") "diet_female" else "diet_male"), c("gene", "log2FC")]
    names(mws)[2] <- "mouse_sex_log2FC"
    pp <- merge(pp, mws, by.x = "mouse", by.y = "gene")
    pp <- merge(pp, hf$table[, c("gene", "log2FC")], by.x = "human", by.y = "gene")
    names(pp)[names(pp) == "log2FC"] <- "human_log2FC"
    ppa <- pp[pp$mouse %in% anchor_genes, ]
    ct <- suppressWarnings(stats::cor.test(ppa$mouse_sex_log2FC, ppa$human_log2FC,
                                           method = "spearman", exact = FALSE))
    ci <- boot_spearman(ppa$mouse_sex_log2FC, ppa$human_log2FC)
    cc <- concordance(ppa$mouse_sex_log2FC, ppa$human_log2FC)
    add_stat(paste0("S1_rna_", sx), "S1 sex (secondary, underpowered)",
             paste0("Spearman rho, within-sex mouse diet log2 against within-sex human steatosis log2, sex ", sx),
             unname(ct$estimate), ci[[1]], ci[[2]], ct$p.value, nrow(ppa),
             paste0("human n = ", nrow(sub), " samples"))
    add_stat(paste0("S1_rnaconc_", sx), "S1 sex (secondary, underpowered)",
             paste0("sign concordance, sex ", sx), cc$est, cc$low, cc$high, cc$p, cc$n, "")

    hls <- lipid_fit("Steatosis", keep_sex = FALSE, sex_subset = sx)
    cs <- class_compare(hls, paste0("S1_lip_", sx), "S1 sex (secondary, underpowered)",
                        if (sx == "F") "effect_female" else "effect_male",
                        paste0("Steatosis minus Normal log2 within sex ", sx))
  }

  ## ---- 3.9 S2 disease ladder ---------------------------------------------
  ladder <- c("Healthy control" = 0, "NAFLD" = 1, "NASH w/o cirrhosis" = 2,
              "NASH with cirrhosis" = 3, "end stage" = 4)
  hsl <- hs[pass_nuclei, ]
  score <- unname(ladder[hsl$disease_status])
  stopifnot(!anyNA(score))
  hum_lad <- fit_human(hsl, score, block = hsl$patient_id, label = "disease ladder")
  utils::write.csv(hum_lad$table, file.path(tab_dir, "human_disease_ladder_gene_effects.csv"), row.names = FALSE)
  add_stat("S2_block", "S2 disease ladder (secondary)",
           "duplicateCorrelation consensus correlation within patient", hum_lad$consensus,
           n = hum_lad$n_samples,
           note = paste0(length(unique(hsl$patient_id)), " patients across ", nrow(hsl), " samples"))
  pl <- merge(o1, mdm[, c("gene", "log2FC")], by.x = "mouse", by.y = "gene")
  names(pl)[names(pl) == "log2FC"] <- "mouse_log2FC"
  pl <- merge(pl, hum_lad$table[, c("gene", "log2FC")], by.x = "human", by.y = "gene")
  names(pl)[names(pl) == "log2FC"] <- "human_log2FC"
  pla <- pl[pl$mouse %in% anchor_genes, ]
  ct <- suppressWarnings(stats::cor.test(pla$mouse_log2FC, pla$human_log2FC, method = "spearman", exact = FALSE))
  ci <- boot_spearman(pla$mouse_log2FC, pla$human_log2FC)
  cc <- concordance(pla$mouse_log2FC, pla$human_log2FC)
  add_stat("S2_rho", "S2 disease ladder (secondary)",
           "Spearman rho, mouse diet log2 against human disease-ladder log2, anchor genes",
           unname(ct$estimate), ci[[1]], ci[[2]], ct$p.value, nrow(pla), "")
  add_stat("S2_conc", "S2 disease ladder (secondary)", "sign concordance",
           cc$est, cc$low, cc$high, cc$p, cc$n, "")

  ## ---- 3.10 S3 Figure 7J --------------------------------------------------
  cs6j <- utils::read.csv(file.path(repo_root,
    "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/class_shift_rebuilt.csv"))
  cs6j$class <- sub("^[a-z]+_[A-Z]+ ", "", cs6j$id)
  cs6j$class <- harmonised_lipid_class(cs6j$class)
  j_cls <- stats::aggregate(new ~ class, cs6j, mean)
  names(j_cls)[2] <- "delta_E_mean"
  jj <- merge(j_cls, P3$table[, c("class", "human_estimate")], by = "class")
  ctj <- suppressWarnings(stats::cor.test(jj$delta_E_mean, jj$human_estimate, method = "spearman", exact = FALSE))
  cij <- boot_spearman(jj$delta_E_mean, jj$human_estimate)
  add_stat("S3_rho", "S3 Figure 7J (secondary, different estimands)",
           "Spearman rho, Figure 7J association-enrichment shift against human class abundance shift",
           unname(ctj$estimate), cij[[1]], cij[[2]], ctj$p.value, nrow(jj),
           "the mouse quantity is a gene-lipid association enrichment, the human quantity an abundance change")
  utils::write.csv(jj, file.path(tab_dir, "fig6j_association_vs_human_abundance.csv"), row.names = FALSE)

  ## ---- 3.11 S6 metadata agreement ----------------------------------------
  geo <- utils::read.csv(file.path(slice_dir_rna, "gse202379_geo_series_metadata.csv"))
  # The 10x barcode alone is reused across sequencing runs, so the key is the
  # patient together with the barcode.
  hs$match_key <- paste0("P", hs$patient_id, "|", sub("^.*-", "", hs$sample))
  geo$match_key <- paste0(geo$patient_id, "|", geo$barcode)
  stopifnot(!anyDuplicated(hs$match_key), !anyDuplicated(geo$match_key))
  mm <- merge(hs, geo, by = "match_key")
  agree <- data.frame(
    field = c("sex", "disease status", "SAF score", "age", "patient id", "n matched"),
    n_compared = c(nrow(mm), nrow(mm), nrow(mm), nrow(mm), nrow(mm), nrow(hs)),
    n_disagree = c(
      sum(mm$sex != mm$gender),
      sum(mm$disease_status != mm$disease_status.1),
      sum(mm$saf_score != mm$saf_score.1 & !(mm$saf_score %in% c("end stage", "healthy control"))),
      sum(as.numeric(mm$age.x) != as.numeric(mm$age.y)),
      0L,
      nrow(hs) - nrow(mm)))
  utils::write.csv(agree, file.path(tab_dir, "metadata_agreement.csv"), row.names = FALSE)
  add_stat("S6", "S6 metadata agreement (secondary)",
           "GEO series matrix fields disagreeing with the Seurat object",
           sum(agree$n_disagree[1:5]), n = nrow(mm),
           note = paste0(nrow(mm), " of ", nrow(hs), " samples matched by barcode"))

  ## ---- 3.12 post-hoc (section 9 of the plan; no decision attached) --------
  # 9.2 added after the primaries were computed: the human SAF steatosis grade
  # turned out to carry almost no hepatocyte transcriptional signal, so the
  # genome-wide cross-species correlation is reported against both human axes to
  # separate "the axes disagree" from "the human steatosis axis is empty".
  ph <- function(mcol, hcol, df, id, note) {
    ct <- suppressWarnings(stats::cor.test(df[[mcol]], df[[hcol]], method = "spearman", exact = FALSE))
    ci <- boot_spearman(df[[mcol]], df[[hcol]])
    cc <- concordance(df[[mcol]], df[[hcol]])
    add_stat(paste0(id, "_rho"), "9.2 post-hoc (descriptive, no decision)",
             "Spearman rho, mouse Western-diet log2 against the named human axis",
             unname(ct$estimate), ci[[1]], ci[[2]], ct$p.value, nrow(df), note)
    add_stat(paste0(id, "_conc"), "9.2 post-hoc (descriptive, no decision)",
             "sign concordance", cc$est, cc$low, cc$high, cc$p, cc$n, note)
  }
  ph("mouse_log2FC", "human_log2FC_per_grade", pair, "PH92a",
     "all mapped genes, human steatosis grade")
  ph("mouse_log2FC", "human_log2FC", pl, "PH92b",
     "all mapped genes, human disease ladder")
  ph("mouse_log2FC", "human_log2FC", pla, "PH92c",
     "Figure 6 anchor genes, human disease ladder")

  # 9.3: how much signal the two human axes carry at all.
  add_stat("PH93a", "9.3 post-hoc (descriptive, no decision)",
           "human genes at p < 0.01 on the steatosis grade against the number expected by chance",
           sum(hum$table$p < 0.01), NA_real_, NA_real_, NA_real_, hum$n_genes,
           paste0("expected ", round(0.01 * hum$n_genes), "; smallest BH q ",
                  signif(min(hum$table$q), 3)))
  add_stat("PH93b", "9.3 post-hoc (descriptive, no decision)",
           "human genes at BH q <= 0.05 on the disease ladder",
           sum(hum_lad$table$q <= 0.05), NA_real_, NA_real_, NA_real_, hum_lad$n_genes,
           paste0("smallest BH q ", signif(min(hum_lad$table$q), 3)))

  ## ---- 9.1 composition ----------------------------------------------------
  hsg$hep_frac <- hsg$n_nuclei_hepatocyte / as.numeric(hsg$n_nuclei_total)
  lmf <- stats::lm(hep_frac ~ as.numeric(steatosis) + sex + as.numeric(age), data = hsg)
  co <- summary(lmf)$coefficients["as.numeric(steatosis)", ]
  cif <- stats::confint(lmf)["as.numeric(steatosis)", ]
  add_stat("PH91", "9.1 post-hoc (descriptive, no decision)",
           "hepatocyte fraction of nuclei per steatosis grade",
           co[[1]], cif[[1]], cif[[2]], co[[4]], nrow(hsg), "adjusted for sex and age")

  ## ---- 3.13 decision rule -------------------------------------------------
  praw <- c(P1 = P1_anchor$conc$p, P2 = cam$PValue[[1]], P3 = P3$p)
  pbh <- stats::p.adjust(praw, method = "BH")
  verdict <- function(ok_interval, ok_extra, q) {
    if (ok_interval && ok_extra && q <= 0.05) "supported"
    else if (ok_interval) "partial"
    else "not supported"
  }
  v1_int <- (P1_anchor$conc$low > 0.5) && (P1_anchor$rho_low > 0)
  v1_extra <- P1_anchor$conc$est >= P1_bg$conc$est
  v2_int <- cam$PValue[[1]] <= 0.05
  v3_int <- P3$low > 0
  V <- c(verdict(v1_int, v1_extra, pbh[["P1"]]),
         verdict(v2_int, TRUE, pbh[["P2"]]),
         verdict(v3_int, TRUE, pbh[["P3"]]))
  n_supp <- sum(V == "supported")
  overall <- if (n_supp >= 2) "human support for Figure 6"
             else if (n_supp == 1) "mixed"
             else "no human support for Figure 6"

  dr <- data.frame(
    primary = c("P1 transcriptome", "P2 zonation", "P3 lipidome"),
    rule = c("sign-concordance CI wholly above 0.5 AND rho CI wholly above 0 AND anchors not below background AND BH q <= 0.05",
             "cameraPR p <= 0.05 AND BH q <= 0.05",
             "rho CI wholly above 0 AND BH q <= 0.05"),
    estimate = c(P1_anchor$conc$est, NA_real_, P3$rho),
    ci_low = c(P1_anchor$conc$low, NA_real_, P3$low),
    ci_high = c(P1_anchor$conc$high, NA_real_, P3$high),
    secondary_estimate = c(P1_anchor$rho, mean(az) - mean(ao), P3$conc$est),
    secondary_ci_low = c(P1_anchor$rho_low, ddq[[1]], P3$conc$low),
    secondary_ci_high = c(P1_anchor$rho_high, ddq[[2]], P3$conc$high),
    p_raw = unname(praw), q_bh = unname(pbh),
    interval_condition_met = c(v1_int, v2_int, v3_int),
    specificity_condition_met = c(v1_extra, NA, NA),
    verdict = V)
  utils::write.csv(dr, file.path(out_dir, "decision_rule.csv"), row.names = FALSE)
  add_stat("V", "verdict", "overall verdict under the prespecified rule", NA_real_,
           n = 3, note = paste0(overall, "; supported primaries: ", n_supp, " of 3"))
  msg("verdicts: ", paste(dr$primary, V, collapse = " | "), " -> ", overall)

  ## ---- 3.14 panel ---------------------------------------------------------
  Sys.setenv(FCGL_FIGDIR = file.path(repo_root, "scripts/figures"))
  source(file.path(repo_root, "scripts/figures/fcgl_theme.R"))  # defines FCG in the global env
  anc_plot <- anc
  anc_plot$panel <- "Anchor genes (mouse diet vs human steatosis)"
  pA <- ggplot2::ggplot(anc_plot, ggplot2::aes(mouse_log2FC, human_log2FC_per_grade)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
    ggplot2::geom_point(size = 0.6, alpha = 0.7, colour = "#303030") +
    ggplot2::labs(x = "mouse Western diet, log2 fold change",
                  y = "human steatosis, log2 per grade",
                  title = sprintf("Figure 6 anchor genes (n = %d)\nrho = %.3f [%.3f, %.3f]",
                                  nrow(anc), P1_anchor$rho, P1_anchor$rho_low, P1_anchor$rho_high)) +
    fcgl_theme_supp()
  cc3 <- P3$table
  pB <- ggplot2::ggplot(cc3, ggplot2::aes(mouse_estimate, human_estimate)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
    ggplot2::geom_point(size = 1, colour = "#303030") +
    ggplot2::geom_text(ggplot2::aes(label = class), size = FCG$annot_small / .pt,
                       vjust = -0.7, family = FCG$family) +
    ggplot2::labs(x = "mouse Western diet, mean class log2",
                  y = "human steatosis vs normal, mean class log2",
                  title = sprintf("Lipid classes (n = %d)\nrho = %.3f [%.3f, %.3f]",
                                  nrow(cc3), P3$rho, P3$low, P3$high)) +
    fcgl_theme_supp()
  ggplot2::ggsave(file.path(panel_dir, "Task14A_anchor_genes.pdf"), pA,
                  width = 69.63 / 25.4, height = 62 / 25.4, units = "in", device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(panel_dir, "Task14B_lipid_classes.pdf"), pB,
                  width = 69.63 / 25.4, height = 62 / 25.4, units = "in", device = grDevices::cairo_pdf)

  ## ---- 3.15 write statistics ----------------------------------------------
  allst <- do.call(rbind, STATS)
  utils::write.csv(allst, file.path(out_dir, "all_statistics.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  msg("wrote ", nrow(allst), " statistics")
  invisible(allst)
}

if (stage %in% c("analysis", "all")) stage_analysis()
