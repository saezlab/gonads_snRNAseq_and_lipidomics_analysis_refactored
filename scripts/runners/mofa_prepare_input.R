# 22 Dec 2026, task 28/30: write the Workflow 04 MOFA input (MOFA_data.RData) from the current FCG
# lipid matrix, for training with mofa_train_20261221.sh. Checks that the RNA part is identical to
# the tracked input, so only the lipid view differs.
# Usage (repository root): Rscript scripts/runners/mofa_prepare_input.R OUT_DIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1]]
if (file.exists(file.path(out, "MOFA_data.RData"))) stop("refusing: ", out, " already has MOFA_data.RData")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("scripts/support_functions.R")
source("scripts/core/data_loading.R")
# multiomics.R calls library(MOFA2), which the input step does not need
.lib0 <- base::library
library <- function(package, ...) {
  p <- as.character(substitute(package))
  if (p != "MOFA2") .lib0(p, character.only = TRUE, ...)
}
source("scripts/core/multiomics.R"); rm(library)
scaled_RNA <- load_rna_data(verbose = FALSE)
lipidomic <- load_lipidomic_data(verbose = FALSE)  # ../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv
cat("lipids in the FCG matrix:", nrow(lipidomic), "\n")
MOFA_data <- prepare_mofa_input(rna_data = scaled_RNA, lipidomic_data = lipidomic,
                                remove_gonad_suffix = TRUE, verbose = TRUE)
save(MOFA_data, file = file.path(out, "MOFA_data.RData"))
old <- new.env()
load(file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/MOFA_data.RData"), old)
r_new <- MOFA_data[MOFA_data$view != "lipidomic", ]
r_old <- old$MOFA_data[old$MOFA_data$view != "lipidomic", ]
same_rna <- isTRUE(all.equal(r_new[order(r_new$view, r_new$feature, r_new$sample), ],
                             r_old[order(r_old$view, r_old$feature, r_old$sample), ], check.attributes = FALSE))
cat("RNA part identical to the tracked input:", same_rna, "\n")
cat("samples identical:", setequal(unique(MOFA_data$sample), unique(old$MOFA_data$sample)), "\n")
print(table(MOFA_data$view) / length(unique(MOFA_data$sample)))
if (!same_rna) stop("the RNA part of the MOFA input changed; only the lipid view should differ")
