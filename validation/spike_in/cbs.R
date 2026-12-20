suppressPackageStartupMessages(library(DNAcopy))
folder<-commandArgs(TRUE)[1]
x<-read.delim(file.path(folder,"cbs_windows.tsv"),stringsAsFactors=FALSE)
noise<-read.delim(file.path(folder,"cbs_noise.tsv"),header=FALSE,col.names=c("pos","score"))
noise$ch<-"SRC_control"
ids<-unique(x$case); parts<-split(x[,c("pos","score","ch")],x$case)
one<-function(id) {
 set.seed(245101+as.integer(sub("^C","",id)))
 d<-rbind(parts[[id]],noise[,c("pos","score","ch")])
 z<-segment(smooth.CNA(CNA(d$score,d$ch,d$pos,data.type="logratio")),verbose=0)$output
 z<-z[z$chrom!="SRC_control",]
 data.frame(case=id,chrom=z$chrom,first=z$loc.start,last=z$loc.end,nwin=z$num.mark,score=z$seg.mean)
}
z<-parallel::mclapply(ids,one,mc.cores=2,mc.preschedule=TRUE)
if(any(vapply(z,inherits,logical(1),"try-error")))stop("CBS failure")
write.table(do.call(rbind,z),file.path(folder,"cbs_segments.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
cat("DONE R",as.character(packageVersion("DNAcopy")),"\n")
