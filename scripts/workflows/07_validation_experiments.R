# Current expanded-marker zonal validation, independent global KD panels and the
# CSB334 lipid-structure enzyme knockdowns (Figures old 3G and S8C) and the CSB335
# lipid-treatment lipidomics (Table S31).
if(dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"),.libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/core/zonation_update_fcg.R")
zonation_validation_run <- function(args=commandArgs(TRUE)) {
  if(any(!grepl("^(--(output|parent)=.+|--validate-only|--global-only|--fig3fg-only|--enzyme-kd-only|--lipid-treatment-only)$",args)) ||
      anyDuplicated(sub("=.*$", "", args)))
    stop("Use --output=, --parent= for zonal validation, --global-only, --fig3fg-only, --enzyme-kd-only, --lipid-treatment-only or --validate-only")
  x<-args[startsWith(args,"--output=")]
  parent <- args[startsWith(args, "--parent=")]
  modes<-intersect(args,c("--global-only","--fig3fg-only","--enzyme-kd-only","--lipid-treatment-only"))
  if(length(modes)>1L)stop("Choose one validation mode")
  output<-if(length(x))sub("^--output=","",x[1]) else analysis_current()
  validate_only<-"--validate-only"%in%args
  if(length(modes)){
    if(length(parent))stop("--parent is used only for zonal validation")
    if(!length(x)&&!validate_only)stop("Use ",modes," with a fresh --output=<directory>")
    if(!validate_only)analysis_assert_not_approved_output(output)
    if(modes=="--enzyme-kd-only"){
      source("scripts/config/plotting_themes.R");source("scripts/reports/manuscript_panel_io.R")
      source("scripts/core/cyp2c38_reference.R");source("scripts/core/validation_enzyme_kd.R")
      return(validation_enzyme_kd_run(output,validate_only))
    }
    if(modes=="--lipid-treatment-only"){
      source("scripts/core/cyp2c38_reference.R");source("scripts/core/validation_enzyme_kd.R")
      source("scripts/core/validation_lipid_treatment.R")
      return(validation_lipid_treatment_run(output,validate_only))
    }
    source("scripts/core/validation_global.R")
    if(modes=="--fig3fg-only")return(validation_fig3fg_run(output,validate_only))
    return(validation_global_run(output,validate_only))
  }
  if(!validate_only)analysis_assert_not_approved_output(output)
  checkpoint <- if (length(parent)) sub("^--parent=", "", parent) else
    if (length(x)) file.path(output, "fcg05/fcg05_checkpoint.rds") else analysis_current("fcg05/fcg05_checkpoint.rds")
  reference <- c(checkpoint, zmu_zonal_network_paths(checkpoint))
  if (!all(file.exists(reference)))
    stop("Missing Workflow 05 FCG reference: ", paste(reference[!file.exists(reference)], collapse = ", "),
      ". Run Workflow 05 into this output root or pass --parent=PATH to a completed FCG05 checkpoint.")
  required<-c(
    "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv","results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_ttop_list.RData")
  zmu_require();stopifnot(all(file.exists(required)))
  if(validate_only){cat("Current zonation reference and unchanged KD fits validated; no files changed.\n");return(invisible(TRUE))}
  if(file.exists(file.path(output,"fcg07/fcg07_checkpoint.rds")))
    stop("Preserve approved validation: use a fresh --output with an FCG05 checkpoint, or the explicit revision-audit postprocess command")
  cat("Using Workflow 05 reference:", normalizePath(checkpoint, mustWork = TRUE), "\n")
  zmu_run07(output, checkpoint_path = checkpoint)
}
if(sys.nframe()==0L)zonation_validation_run()
