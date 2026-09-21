# Scheduling-only fast pass: identical frozen SingleR calculation, before auxiliary doublet diagnostics.
root <- 'C:/P003/phase14_orthogonal_benchmark_20260918'
old <- 'C:/P003/phase12_external_identity_20260918'
.libPaths(c(file.path(old,'runtime','Rlibrary'),.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(SingleR);library(BiocParallel);library(jsonlite)})
register(SerialParam());options(mc.cores=2)
args<-commandArgs(trailingOnly=TRUE);group<-as.integer(args[1]);groups<-as.integer(args[2]);datasets<-args[-c(1,2)]
ref<-readRDS(file.path(old,'reference','BlueprintEncodeData.rds'));trained_cache<-new.env()
dirs<-list.dirs(file.path(root,'inputs'),recursive=FALSE)
dirs<-dirs[vapply(basename(dirs),function(x)any(startsWith(x,paste0(datasets,'__'))),logical(1))]
dirs<-dirs[(seq_along(dirs)-1)%%groups==group]
for(p in dirs){
 if(!file.exists(file.path(p,'ready.json')))next
 sid<-basename(p);o<-file.path(root,'R_results',sid);dir.create(o,showWarnings=FALSE,recursive=TRUE)
 if(file.exists(file.path(o,'SingleR.tsv.gz')))next
 cat('START',sid,as.character(Sys.time()),'\n');flush.console()
 m<-read.delim(file.path(p,'r_metadata.tsv'),check.names=FALSE);genes<-readLines(file.path(p,'genes.tsv'))
 x<-as(readMM(gzfile(file.path(p,'counts.mtx.gz'))),'CsparseMatrix');stopifnot(ncol(x)==nrow(m),nrow(x)==length(genes));rownames(x)<-genes;colnames(x)<-m$barcode
 q1<-m$frozen_QC %in% c(TRUE,'True','TRUE');q2<-m$P12_relaxed_QC %in% c(TRUE,'True','TRUE');nz<-colSums(x)>0
 key<-unname(tools::md5sum(file.path(p,'genes.tsv')))
 if(!exists(key,envir=trained_cache,inherits=FALSE))assign(key,trainSingleR(ref,labels=ref$label.main,genes='de',de.method='classic',test.genes=genes,BPPARAM=SerialParam()),envir=trained_cache)
 sr<-classifySingleR(x[,nz,drop=FALSE],trained=get(key,envir=trained_cache,inherits=FALSE),prune=FALSE,BPPARAM=SerialParam())
 pred<-data.frame(barcode=m$barcode,SingleR_label='zero_counts',SingleR_delta=NA_real_,SingleR_neut_score=NA_real_,SingleR_monocyte_score=NA_real_)
 pred$SingleR_label[nz]<-sr$labels;pred$SingleR_delta[nz]<-sr$delta.next;pred$SingleR_neut_score[nz]<-sr$scores[,'Neutrophils'];pred$SingleR_monocyte_score[nz]<-sr$scores[,'Monocytes'];thresholds<-list()
 for(domain in c('provided_cell_set','frozen_QC','P12_relaxed_QC')){
  qc<-switch(domain,provided_cell_set=nz,frozen_QC=q1&nz,P12_relaxed_QC=q2&nz);out<-rep('QC_fail',length(qc));sel<-qc[nz]
  if(any(sel)){ss<-sr[sel,,drop=FALSE];pruned<-pruneScores(ss);out[qc]<-ifelse(pruned,'unknown',ss$labels);thresholds[[domain]]<-as.list(pruneScores(ss,get.thresholds=TRUE))}
  pred[[paste0('SingleR_pruned_',domain)]]<-out
 }
 write.table(pred,gzfile(file.path(o,'SingleR.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
 write_json(thresholds,file.path(o,'SingleR_pruning_thresholds.json'),pretty=TRUE,auto_unbox=TRUE)
 cat('DONE',sid,as.character(Sys.time()),'\n');flush.console();rm(x,m,sr,pred);gc()
}
writeLines(capture.output(sessionInfo()),file.path(root,'audit',paste0('R_priority_session_',group,'.txt')))
