root <- 'C:/P003/phase12_external_identity_20260918'
.libPaths(c(file.path(root,'runtime','Rlibrary'),.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(SingleCellExperiment);library(SingleR);library(scDblFinder);library(DropletUtils);library(BiocParallel);library(jsonlite)})
set.seed(120918)
options(mc.cores=2)
register(SerialParam())
ref <- readRDS(file.path(root,'reference','BlueprintEncodeData.rds'))
out <- file.path(root,'R_results');dir.create(out,showWarnings=FALSE)
args <- commandArgs(trailingOnly=TRUE)
dirs <- list.dirs(file.path(root,'R_inputs'),recursive=FALSE,full.names=TRUE)
if(length(args)) dirs <- dirs[basename(dirs)%in%args]
for(p in dirs) {
  if(!file.exists(file.path(p,'ready.json'))) next
  gsm <- basename(p);cat('START',gsm,format(Sys.time()),'\n');flush.console()
  o <- file.path(out,gsm);dir.create(o,showWarnings=FALSE)
  if(file.exists(file.path(o,'complete.json'))) {cat('CACHED',gsm,'\n');next}
  meta <- read.delim(file.path(p,'candidate_metadata.tsv'),check.names=FALSE)
  genes <- readLines(file.path(p,'genes.tsv'))
  x <- as(readMM(gzfile(file.path(p,'candidates.mtx.gz'))),'CsparseMatrix')
  stopifnot(ncol(x)==nrow(meta),nrow(x)==length(genes));rownames(x)<-genes;colnames(x)<-meta$barcode
  qc <- meta$frozen_qc_pass %in% c(TRUE,'True','TRUE')
  info <- fromJSON(file.path(p,'ready.json'))
  # Test raw droplets using the original observed low-count background, not RNA annotation.
  if(info$has_unfiltered_droplets) {
    if(!file.exists(file.path(o,'emptydrops_candidates.tsv'))) {
      raw <- as(readMM(gzfile(file.path(p,'all_nonzero_droplets.mtx.gz'))),'CsparseMatrix')
      idx <- scan(file.path(p,'all_nonzero_raw_indices.tsv'),quiet=TRUE)
      ed <- tryCatch({
        set.seed(120918+as.integer(sub('GSM','',gsm)))
        emptyDrops(raw, lower=100, niters=10000, BPPARAM=SerialParam())
      },error=function(e)e)
      if(inherits(ed,'error')) {
        writeLines(conditionMessage(ed),file.path(o,'emptydrops_failure.txt'))
        edf<-data.frame(barcode=meta$barcode,FDR=NA_real_,Limited=NA,emptydrops_pass=NA)
      } else {
        sel <- match(meta$raw_column_index,idx);stopifnot(!anyNA(sel))
        edf<-data.frame(barcode=meta$barcode,FDR=ed$FDR[sel],Limited=ed$Limited[sel],emptydrops_pass=!is.na(ed$FDR[sel])&ed$FDR[sel]<=0.01)
        saveRDS(metadata(ed),file.path(o,'emptydrops_metadata.rds'))
        write.table(data.frame(raw_column_index=idx,Total=ed$Total,LogProb=ed$LogProb,PValue=ed$PValue,Limited=ed$Limited,FDR=ed$FDR),gzfile(file.path(o,'emptydrops_all_nonzero.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
      }
      write.table(edf,file.path(o,'emptydrops_candidates.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
      rm(raw,ed);gc()
    }
    edf<-read.delim(file.path(o,'emptydrops_candidates.tsv'));stopifnot(identical(as.character(edf$barcode),as.character(meta$barcode)))
    called <- edf$emptydrops_pass %in% TRUE
  } else {
    called <- rep(TRUE,nrow(meta))
    writeLines('Provided filtered cellranger matrix: ambient distribution and emptyDrops not independently recoverable.',file.path(o,'cellcalling_source.txt'))
  }
  # Do not let ambient RNA barcodes determine the fitted doublet distribution.
  eligible <- qc & called
  ds<-data.frame(barcode=meta$barcode,scDblFinder_score=NA_real_,scDblFinder_class='not_run_cellcall_or_QC_fail')
  if(sum(eligible)>=100) {
    sce<-SingleCellExperiment(list(counts=x[,eligible,drop=FALSE]))
    set.seed(120918+as.integer(sub('GSM','',gsm)))
    ans<-tryCatch(scDblFinder(sce,clusters=FALSE,BPPARAM=SerialParam(),verbose=TRUE),error=function(e)e)
    if(inherits(ans,'error')) writeLines(conditionMessage(ans),file.path(o,'scDblFinder_failure.txt')) else {
      ds$scDblFinder_score[eligible]<-ans$scDblFinder.score
      ds$scDblFinder_class[eligible]<-as.character(ans$scDblFinder.class)
    }
    rm(sce,ans);gc()
  }
  write.table(ds,file.path(o,'scDblFinder.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
  # Reference-derived features and classifier parameters never use target labels.
  built <- trainSingleR(ref,labels=ref$label.main,genes='de',de.method='classic',test.genes=genes,BPPARAM=SerialParam())
  for(fraction in c(1,.5,.25)) {
    if(fraction==1) xx<-x else {
      xx<-as(readMM(gzfile(file.path(p,paste0('candidates_depth',fraction,'.mtx.gz')))),'CsparseMatrix')
      rownames(xx)<-genes;colnames(xx)<-meta$barcode
    }
    totals<-colSums(xx);ng<-colSums(xx>0);mt<-colSums(xx[startsWith(genes,'MT-'),,drop=FALSE])
    qcf<-totals>=300 & ng>=200 & ifelse(totals>0,mt/totals<=.2,FALSE)
    pred<-data.frame(barcode=meta$barcode,SingleR_label='QC_fail',SingleR_pruned='QC_fail',SingleR_delta=NA_real_,SingleR_neut_score=NA_real_,SingleR_monocyte_score=NA_real_)
    if(any(qcf)) {
      sr<-classifySingleR(xx[,qcf,drop=FALSE],trained=built,BPPARAM=SerialParam())
      pred$SingleR_label[qcf]<-sr$labels;pred$SingleR_pruned[qcf]<-ifelse(is.na(sr$pruned.labels),'unknown',sr$pruned.labels)
      pred$SingleR_delta[qcf]<-sr$delta.next;pred$SingleR_neut_score[qcf]<-sr$scores[,'Neutrophils'];pred$SingleR_monocyte_score[qcf]<-sr$scores[,'Monocytes']
      rm(sr)
    }
    write.table(pred,gzfile(file.path(o,paste0('SingleR_depth',fraction,'.tsv.gz'))),sep='\t',row.names=FALSE,quote=FALSE)
  }
  summary<-list(GSM=gsm,raw_candidates=nrow(meta),frozen_qc=sum(qc),called_qc=sum(eligible),singlets=sum(ds$scDblFinder_class=='singlet'),doublets=sum(ds$scDblFinder_class=='doublet'),reference='celldex BlueprintEncodeData; 259 profiles; 23 neutrophil profiles',finished=as.character(Sys.time()))
  write_json(summary,file.path(o,'complete.json'),pretty=TRUE,auto_unbox=TRUE)
  print(summary);rm(x,built);gc()
}
writeLines(capture.output(sessionInfo()),file.path(out,paste0('sessionInfo_',if(length(args))args[1] else 'all','.txt')))
