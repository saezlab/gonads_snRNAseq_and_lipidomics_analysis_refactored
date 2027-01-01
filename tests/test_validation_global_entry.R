# Source guard, input scope and unchanged scientific results for WF07 global-only.
if(dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"),.libPaths()))
source("scripts/workflows/07_validation_experiments.R")
zonation_validation_run(c("--global-only","--validate-only"))
stopifnot(isTRUE(zonation_validation_run(c("--fig3fg-only","--validate-only"))))
stopifnot(!any(grepl('"results/zonation/',validation_global_runtime(tempfile("validation_global_test_")),fixed=TRUE)))
# The matched-lipid ULM recomputed from the saved t table and network must equal the saved scores of Figures S9C and S9E.
local({
  source("scripts/core/validation_fig3fg.R",local=TRUE)
  dir<-"results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation"
  t_table<-utils::read.csv(file.path(dir,"knockdown_t_table.csv"),check.names=FALSE)
  network<-utils::read.csv(validation_global_network_path)
  names(network)[match(c("node1","node2"),names(network))]<-c("source","target")
  saved<-utils::read.csv(file.path(dir,"fig3fg_matched","Fig3FG_matched_ULM.csv"))
  stopifnot(setequal(saved$gene,c("Cyp2d9","Cyp2c38")))
  for(i in seq_len(nrow(saved))){
    fit<-fig3fg_matched_ulm(t_table,network,saved$gene[i])
    stopifnot(fit$n_matched_lipids==saved$n_matched_lipids[i],abs(fit$score-saved$ULM_score[i])<1e-10,
              abs(fit$p_value-saved$nominal_ULM_p[i])<1e-12)
  }
})
args<-commandArgs(TRUE)
if(length(args)>1L)stop("Usage: Rscript tests/test_validation_global_entry.R [FRESH_GLOBAL_OUTPUT]")
if(length(args)){
  output<-args[1L]
  read<-function(root,file)utils::read.csv(file.path(root,file),check.names=FALSE)
  old<-read("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation","knockdown_t_table.csv")
  new<-read(output,"knockdown_t_table.csv")
  stopifnot(setequal(old$ID,new$ID),isTRUE(all.equal(old,new[match(old$ID,new$ID),],check.attributes=FALSE,tolerance=1e-12)))
  a<-new.env();b<-new.env()
  load("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_ttop_list.RData",envir=a)
  load(file.path(output,"knockdown_ttop_list.RData"),envir=b)
  stopifnot(identical(names(a$ttop_list),names(b$ttop_list)))
  for(n in names(a$ttop_list)){
    x<-a$ttop_list[[n]];y<-b$ttop_list[[n]]
    stopifnot(setequal(rownames(x),rownames(y)),isTRUE(all.equal(x,y[match(rownames(x),rownames(y)),],check.attributes=FALSE,tolerance=1e-12)))
  }
  stopifnot(isTRUE(all.equal(read("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation","global_network_validation_scores.csv"),read(output,"global_network_validation_scores.csv"),tolerance=1e-12)))
  points<-read(output,"Fig3FG_matched_lipids.csv")
  scores<-read(output,"Fig3FG_matched_ULM.csv")
  stopifnot(identical(scores$panel,c("F","G")), all(scores$n_matched_lipids==210),
            nrow(points)==420L, !anyDuplicated(points[c("panel","lipid")]))
  network<-utils::read.csv(validation_global_network_path)
  for(panel in scores$panel){
    z<-points[points$panel==panel,]
    s<-scores[scores$panel==panel,]
    e<-network[network$node1==s$gene & grepl("[(]",network$node2),]
    stopifnot(setequal(z$lipid,intersect(e$node2,new$ID)),
              isTRUE(all.equal(z$pearson_r,e$mor[match(z$lipid,e$node2)],tolerance=1e-12)),
              isTRUE(all.equal(z$knockdown_t,new[[tolower(s$gene)]][match(z$lipid,new$ID)],tolerance=1e-12)),
              all(z$display_t==pmax(-10,pmin(10,z$knockdown_t))))
    fit<-summary(stats::lm(knockdown_t~pearson_r,data=z))$coefficients[2L,]
    stopifnot(abs(fit[["t value"]]-s$ULM_score)<1e-10)
  }
  stopifnot(all(file.info(file.path(output,c("Fig4F-G_matched.pdf","cyp2d9_validation_scatter.pdf",
                                             "cyp2c38_validation_scatter.pdf","cyp2b9_validation_scatter.pdf")))$size>0))
  f<-"structural_consistency/consistency_structural_regression_summary.csv"
  x<-read("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation",f);y<-read(output,f);x<-x[x$gene%in%y$gene,]
  stopifnot(setequal(y$gene,c("CYP2B9","CYP2C38","CYP2D9")),
    isTRUE(all.equal(x,y[match(paste(x$gene,x$lipid_class),paste(y$gene,y$lipid_class)),],check.attributes=FALSE,tolerance=1e-12)))
  err<-tryCatch(zonation_validation_run(c("--global-only",paste0("--output=",output))),error=identity)
  stopifnot(inherits(err,"error"),grepl("fresh --output",conditionMessage(err),fixed=TRUE))
  cat("Verified the original KD/global outputs and the matched-only fits of Figures S9C and S9E and exports.\n")
}
cat("WF07 independent entry checks passed.\n")
