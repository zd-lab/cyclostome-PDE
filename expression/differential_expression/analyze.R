# Run with Rscript --vanilla analyze.R from the folder containing data/.
# DESeq2 1.50.2, R 4.5.0. Required input files are tab-delimited raw integer counts.
if (dir.exists("lib")) .libPaths(c(normalizePath("lib"), .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
options(digits=16, warn=1)
dir.create("run",showWarnings=FALSE)
sav <- function(x,fn) write.table(x, file=file.path("run",fn), quote=FALSE, sep="\t",row.names=FALSE,na="NA")
read_counts <- function(name){
 x<-read.delim(file.path("data",paste0(name,".tsv")),check.names=FALSE,row.names=1)
 x<-as.matrix(x)
 stopifnot(!anyDuplicated(rownames(x)), all(is.finite(x)), all(x>=0),all(x==floor(x)),ncol(x)==6)
 storage.mode(x)<-"integer"
 x
}
fdrCut <- 0.05
lfcCut <- 1
summaryRows <- list()
for (sp in c("Ebu","Lmo")){
  cts <- read_counts(paste0(sp,"_full"))
  targets <- lapply(c("GSG","SRC"),function(g) read_counts(paste0(sp,"_",g)))
  names(targets) <- c("GSG","SRC")
  for(v in targets)stopifnot(identical(cts[rownames(v),,drop=FALSE],v))
  stopifnot(!length(intersect(rownames(targets$GSG),rownames(targets$SRC))))
  tissue <- factor(sub("_.*","",colnames(cts)), levels=c("ovary","testis"))
  stopifnot(all(table(tissue)==3),!anyNA(tissue))
  meta<-data.frame(tissue=tissue,row.names=colnames(cts))
  dds<-DESeqDataSetFromMatrix(cts,meta,~tissue)
  dds<-DESeq(dds, test="Wald", sfType="ratio",betaPrior=FALSE, parallel=FALSE)
  result<-results(dds,contrast=c("tissue","testis","ovary"),alpha=fdrCut,
                  pAdjustMethod="BH",independentFiltering=TRUE,cooksCutoff=TRUE,parallel=FALSE)
  # Verify the independent filtering and BH adjustment before selecting target sets.
  t0<-as.numeric(metadata(result)$filterThreshold)
  ok<-!is.na(result$padj)
  ix<-result$baseMean >= t0
  bh<-p.adjust(result$pvalue[ix],method="BH")
  stopifnot(isTRUE(all.equal(unname(result$padj[ix]),unname(bh),tolerance=1e-12)),
            all(is.na(result$padj[!ix])))
  z <- as.data.frame(result)
  stopifnot(all(!ok | is.finite(z$log2FoldChange)),all(z$padj[ok]>=0 & z$padj[ok]<=1))
  state <- rep("NA",nrow(z))
  state[ok]<-"not sig"
  state[ok & z$padj<fdrCut & z$log2FoldChange>=lfcCut]<-"up"
  state[ok & z$padj<fdrCut & z$log2FoldChange<= -lfcCut]<-"down"
  reason <- ifelse(z$baseMean==0,"all zero",ifelse(is.na(z$pvalue),"P unavailable",ifelse(!ok,"independent filter","tested")))
  normalized <- counts(dds,normalized=TRUE)
  raw <- counts(dds)
  # Underflow handling is display only. No change to the numeric padj or to State.
  cap <- -log10(.Machine$double.xmin)
  ypos <- -log10(pmax(z$padj,.Machine$double.xmin))
  capflag <- ifelse(!ok,NA,z$padj<.Machine$double.xmin)
  full <- data.frame(GeneID=rownames(z),baseMean=z$baseMean,
     Mean_testis=rowMeans(normalized[,tissue=="testis",drop=FALSE]),
     Mean_ovary=rowMeans(normalized[,tissue=="ovary",drop=FALSE]),
     log2FoldChange=z$log2FoldChange,lfcSE=z$lfcSE,stat=z$stat,pvalue=z$pvalue,
     padj=z$padj,State=state,Reason=reason,Plot_Y=ypos,Capped=capflag,raw,check.names=FALSE)
  sav(full,paste0(sp,"_all_genes.tsv"))
  sav(data.frame(Sample=colnames(dds),Tissue=tissue,Raw_total=colSums(raw),Size_factor=unname(sizeFactors(dds))),paste0(sp,"_samples.tsv"))
  sav(data.frame(Species=sp,n_genes=nrow(full),BH_evaluable=sum(ok),P_NA=sum(is.na(z$pvalue)),
    AllZero=sum(z$baseMean==0),IndependentFilter=sum(reason=="independent filter"),
    filterThreshold=t0,fitType=attr(dispersionFunction(dds),"fitType"),not_converged=sum(!mcols(dds)$betaConv,na.rm=TRUE),
    Plot_cap=cap),paste0(sp,"_model.tsv"))
  for (g in names(targets)){
   d<-full[match(rownames(targets[[g]]),full$GeneID),]
   stopifnot(identical(d$GeneID,rownames(targets[[g]])))
   key<-paste0(sp,"_",g)
   sav(d,paste0(key,".tsv"))
   n<-nrow(d);ne<-sum(!is.na(d$padj))
   up<-sum(d$State=="up");dn<-sum(d$State=="down");ns<-sum(d$State=="not sig")
   stopifnot(up+dn+ns==ne)
   summaryRows[[key]]<-data.frame(Set=key,Input=n,Evaluable=ne,Up=up,Down=dn,Not_sig=ns,Unavailable=n-ne,
        All_zero=sum(d$Reason=="all zero"),Independent_filter=sum(d$Reason=="independent filter"),
        P_unavailable=sum(d$Reason=="P unavailable"),Plot_capped=sum(d$Capped,na.rm=TRUE),
        Up_fraction=up/ne,Down_fraction=dn/ne)
   print(summaryRows[[key]])
   if (sp=="Ebu" && g=="GSG")print(d[d$GeneID=="g9115",])
  }
  saveRDS(dds,file.path("run",paste0(sp,"_dds.rds")))
}
sav(do.call(rbind,summaryRows),"summary.tsv")
capture.output(sessionInfo(),file="run/sessionInfo.txt")
