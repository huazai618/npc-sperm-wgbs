suppressPackageStartupMessages({library(DSS);library(data.table)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
root <- args[1]; out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
setDTthreads(1)
results <- list()
for (comp in c('Control_vs_Before','Before_vs_After','Control_vs_After')) {
  src <- file.path(root,'05_dmr_dss_nondirectional',paste0(comp,'_minCG3'),paste0(comp,'_DMLtest.tsv.gz'))
  dml <- as.data.frame(fread(cmd=paste('gzip -dc',shQuote(src))))
  fresh <- callDMR(dml,p.threshold=1e-5,minlen=50,minCG=5,dis.merge=100,pct.sig=0.5)
  old <- fread(file.path(root,'05_dmr_dss_nondirectional',paste0(comp,'_minCG5'),paste0(comp,'_DMR_minCG5.tsv')))
  keys <- function(d) paste(d$chr,d$start,d$end,sep=':')
  results[[comp]] <- data.frame(comparison=comp,archived_count=nrow(old),recalled_count=nrow(fresh),
    same_coordinate_set=setequal(keys(old),keys(fresh)),
    higher_in_group1=sum(fresh$diff.Methy>0),higher_in_group2=sum(fresh$diff.Methy<0),
    positive_areaStat=sum(fresh$areaStat>0),negative_areaStat=sum(fresh$areaStat<0))
  fwrite(fresh,file.path(out,paste0(comp,'_DMRs_recalled.tsv')),sep='\t')
  message('RECALLED ',comp,': ',nrow(fresh))
  rm(dml,fresh);gc()
}
fwrite(rbindlist(results),file.path(out,'DMR_recall_verification.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'verification_sessionInfo.txt'))
