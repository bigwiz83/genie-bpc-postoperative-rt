src <- new.env()
src$write.csv <- function(...) invisible(NULL)
src$writeLines <- function(...) invisible(NULL)
sys.source("RT_start_analysis.R",src)
ann <- read.csv(file("stdin"),stringsAsFactors=FALSE)
categ <- function(d) {
  vals <- ann[match(d$record_id,ann$record_id),]
  stopifnot(all((d$class_trunc==1)==!is.na(vals$record_id)))
  data.frame(d,exact=vals$exact,clnsig=vals$clnsig,onc=vals$onc)
}
clin <- categ(src$cohort)
denom <- function(which, sample) {
  do.call(rbind,lapply(c("all","exact","clnsig","onc"), function(flag) {
    keep <- which$class_trunc==1
    if(flag!="all") keep <- keep & which[[flag]] %in% 1
    data.frame(sample,group=flag,patients=sum(keep),events=sum(which$event[keep]),date=Sys.getenv("GENIE_CLINVAR_DATE"))
  }))
}
counts <- rbind(denom(clin,"Eligible"),denom(clin[!is.na(clin$gleason_high),],"Grade observed"))
out <- "results"
write.csv(counts,file.path(out,"ClinVar_postoperative_counts.csv"),row.names=FALSE)
sub <- droplevels(clin[!is.na(clin$gleason_high) & (clin$category=="No panel alteration" | clin$clnsig %in% 1),])
res <- src$estimates(src$fit_cox(sub,src$base_terms),"ClinVar_CLNSIG")
write.csv(res,file.path(out,"ClinVar_postoperative_Cox.csv"),row.names=FALSE)
