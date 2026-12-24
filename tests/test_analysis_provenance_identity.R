# Changed explicit inputs must not inherit a same-basename export identity.
if(dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"),.libPaths()))
source("scripts/config/analysis_release.R")
test_analysis_provenance_identity <- function(){
  # Any pseudobulk_csv transport serves as the fixture; this one replaced
  # wd_zonation_transport when CF459 was dropped (22 Dec 2026).
  manifest<-analysis_path("current_wdsd_zonation_transport",mustWork=TRUE)
  m<-jsonlite::read_json(manifest,simplifyVector=FALSE)
  directory<-tempfile("changed_pseudobulk_identity_");dir.create(directory)
  on.exit(unlink(directory,recursive=TRUE),add=TRUE)
  fixture<-file.path(directory,basename(m$source$path))
  saveRDS(list(changed=TRUE,fixture="different explicit source bytes"),fixture)
  actual_sha<-digest::digest(fixture,file=TRUE,algo="sha256")
  stopifnot(!identical(actual_sha,m$source$sha256))
  trace("readRDS",where=baseenv(),print=FALSE,tracer=quote(stop("Identity test must not open an RDS object")))
  on.exit(untrace("readRDS",where=baseenv()),add=TRUE)
  stopifnot(is.null(analysis_pseudobulk_bridge(fixture)))
  provenance<-analysis_provenance(fixture)
  stopifnot(nrow(provenance)==1L,provenance$path==fixture,
    provenance$resolved_path==normalizePath(fixture),provenance$sha256==actual_sha,
    provenance$sha256_scope=="file_bytes",provenance$verification=="direct_file_bytes")
  # An explicitly expected frozen identity still selects its verified CSV,
  # independent of the changed local file at the recorded input name.
  bound<-analysis_verify_inputs(fixture,m$source$sha256)
  stopifnot(bound$verified,bound$source_RDS_sha256==m$source$sha256,
    bound$verification=="verified_lossless_pseudobulk_CSV_export",
    bound$opened_path==normalizePath(manifest),bound$actual_file_sha256!=actual_sha,
    digest::digest(fixture,file=TRUE,algo="sha256")==actual_sha)
  # An input outside the repository keeps its own path and hash, even when its path contains a folder name that
  # recorded paths are relocated by, and even when the repository holds another file under the same relative name.
  outside<-file.path(directory,"data","cohorts","fcg","genes_Y.csv")
  dir.create(dirname(outside),recursive=TRUE)
  stopifnot(file.exists("data/cohorts/fcg/genes_Y.csv"))
  alone<-file.path(directory,"results","only_outside.csv")
  dir.create(dirname(alone))
  for(file in c(outside,alone)){
    writeLines("an input that is not in the repository",file)
    z<-analysis_provenance(file)
    stopifnot(nrow(z)==1L,z$path==file,z$resolved_path==normalizePath(file),
      z$sha256==digest::digest(file,file=TRUE,algo="sha256"))
  }
  # A copy of a repository file is still recorded under the repository's own path.
  stopifnot(file.copy("data/cohorts/fcg/genes_Y.csv",outside,overwrite=TRUE),
    analysis_provenance(outside)$resolved_path==normalizePath("data/cohorts/fcg/genes_Y.csv"))
  # A path that no longer exists is relocated as before, and a file that is nowhere still stops.
  gone<-"/no/such/checkout/data/cohorts/fcg/genes_Y.csv"
  stopifnot(analysis_provenance(gone)$resolved_path==normalizePath("data/cohorts/fcg/genes_Y.csv"),
    inherits(try(analysis_provenance("/no/such/checkout/data/absent.csv"),silent=TRUE),"try-error"))
  cat("Changed same-basename input retains actual-byte provenance; expected-SHA CSV verification remains source-RDS-free.\n",
    "Inputs outside the repository are recorded under their own path and hash.\n",sep="")
  invisible(TRUE)
}
test_analysis_provenance_identity()
