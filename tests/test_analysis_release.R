# Registry, archived identities and both current/historical CF453 cache linkage.
if(dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"),.libPaths()))
source("scripts/config/analysis_release.R")
registry<-analysis_release()
stopifnot(identical(registry$release_id,"expanded_markers_20261116"))
public_keys<-c("current_root","engine_fcg05","engine_validation07",grep("_transport$",names(registry$paths),value=TRUE))
for(key in public_keys)stopifnot(file.exists(analysis_path(key)))
stopifnot(identical(analysis_resolve_recorded_path("results/zonation_marker_update_20261116"),analysis_path("archived_zonation_bundle")),
  identical(analysis_resolve_recorded_path("results/zonation_marker_update_20261116/cf453_models"),analysis_current("cf453_models")),
  identical(analysis_resolve_recorded_path("/prior/checkout/results/zonation/networks"),file.path(analysis_path("historical_fcg05"),"networks")))
# engine_fcg05 was c5605723... from f45e2a97 until 22 Dec 2026. Three reviewed commits changed its
# section 11 (threshold detection) and none updated this line: fbf553a0 (FCG05_ZONATION_THRESHOLD),
# d97afe70 (symmetric stability) and f70abaf8 (threshold fixed at 4.4). The drift is those three
# and nothing else. Do not refresh this hash to clear a failure: identify the commit first.
# engine_validation07 was 730420ac... from f45e2a97 until 24 Dec 2026. One commit changed it, 88b38063,
# and did not update this line: pheatmap() became pheatmap::pheatmap(), plus a comment.
stopifnot(digest::digest(analysis_path("engine_fcg05"),file=TRUE,algo="sha256")=="10de9a550240c0977c292e62bb6d1a2d728f3a51a9b60c536763a0a8b13673a3",
  digest::digest(analysis_path("engine_validation07"),file=TRUE,algo="sha256")=="d7d0cd3e4b257b98922403b0a6a2ae51292a3f94d10a575eae7e2b973c00c50b")
args<-commandArgs(TRUE)
if(any(args!="--with-historical"))stop("Use optional --with-historical for restored archived model caches")
roots<-analysis_current("cf453_models")
if("--with-historical"%in%args)roots<-c(roots,analysis_path("historical_cf453_models"))
for(root in roots){
  p<-utils::read.csv(file.path(root,"provenance_sha256.csv"))
  # Every data file the models were fitted on is committed and must still carry its recorded hash.
  d<-p[startsWith(p$path,"data/"),]
  stopifnot(nrow(d)>0L,!anyDuplicated(p$path),all(analysis_verify_inputs(d$path,d$sha256)$verified))
  # The fitted object itself is not distributed; Workflow 14 --models-only writes it.
  if(!file.exists(file.path(root,"models.rds"))){
    cat("Verified the recorded inputs; no local models.rds to link:",root,"\n");next
  }
  a<-readRDS(file.path(root,"models.rds"))
  # models.rds keeps the absolute paths of the checkout that fitted it: relocate before matching.
  recorded<-unname(a$input_paths);key<-function(x)analysis_portable_path(analysis_resolve_recorded_path(x))
  expected<-p$sha256[match(key(recorded),key(p$path))]
  actual<-analysis_verify_inputs(recorded,expected)
  stopifnot(!anyNA(expected),identical(recorded,actual$path),all(actual$verified))
  cat("Verified raw-input bytes and recorded provenance identity:",root,"\n")
}
cat("Current release registry, frozen engines, relocations and CF453 cache linkage passed.\n")
