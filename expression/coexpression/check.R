# Check Python probabilities in base R using dhyper and a separate convolution.
# Family dependence sensitivity: cluster-robust sandwich variance for the module
# coefficient in a logistic model of target status on membership and covariates.
suppressPackageStartupMessages(library(splines))
options(stringsAsFactors=FALSE,digits=15,warn=1)
dir.create('results',showWarnings=FALSE)
readt=function(s)read.delim(file.path('results',paste0(s,'.tsv')),check.names=FALSE)
saveT=function(x,s)write.table(x,file.path("results",paste0(s,".tsv")),quote=FALSE,sep="\t",row.names=FALSE)
tests=readt('module_tests'); strata=readt('strata')
ps=numeric(nrow(tests))
for(i in seq_len(nrow(tests))){
 a=tests[i,]
 z=strata[strata$species==a$species & strata$scenario==a$scenario,]
 stopifnot(sum(z$genes)==a$N,sum(z$targets)==a$n,sum(z[[a$module]])==a$module_size)
 raw=phyper(a$observed-1,a$module_size,a$N-a$module_size,a$n,lower.tail=FALSE)
 stopifnot(abs(raw-a$unmatched_P)<1e-11)
 N=z$genes;K=z[[a$module]];n=z$targets
 p=1
 for(j in which(n*K>0)){
  b=dhyper(0:min(K[j],n[j]),K[j],N[j]-K[j],n[j])
  tmp=rep(0,length(p)+length(b)-1)
  for(k in which(b>0)){ix=seq_along(p)+k-1;tmp[ix]=tmp[ix]+b[k]*p}
  p=tmp
 }
 ps[i]=sum(p[(a$observed+1):length(p)])
 stopifnot(abs(sum(p)-1)<1e-11,abs(sum(n*K/N)-a$expected)<1e-9)
}
q=ave(ps,interaction(tests$species,tests$scenario),FUN=function(x)p.adjust(x,'BH'))
cat('Modules checked',nrow(tests),'max absolute error P, FDR:',max(abs(ps-tests$P)),max(abs(q-tests$FDR)),'\n')
stopifnot(max(abs(ps-tests$P))<1e-10,max(abs(q-tests$FDR))<1e-10)
rob=list()
for(sp in c("Ebu","Lmo")){
 t=tests[tests$species==sp & tests$scenario=="Primary",]
 d=readt(paste0(sp,'_network_genes'))
 stopifnot(!anyDuplicated(d$gene),all(d$prot>=0),all(d$is_GSG==0))
 x=list()
 for(mod in t$module){
  d$member=as.numeric(d$merged==mod)
  fit=glm(is_target ~ member+ns(log1p(balancedTPM),4)+ns(log(span),4)+ns(log(CDSbp),4)+factor(pmin(copies,3))+log(copies)+factor(annot)+named,
          family=binomial(),data=d,x=TRUE,y=TRUE)
  stopifnot(fit$converged,nobs(fit)==nrow(d),all(is.finite(coef(fit))))
  X=fit$x;mu=fitted(fit)
  B=solve(crossprod(X,X*as.numeric(mu*(1-mu))))
  u=rowsum(X*as.numeric(fit$y-mu),d$orthogroup,reorder=FALSE)
  G=nrow(u);n=nrow(X);k=ncol(X)
  V=(G/(G-1))*((n-1)/(n-k))*B%*%crossprod(u)%*%B
  e=coef(fit)['member']; s=sqrt(V['member','member'])
  x[[mod]]=data.frame(species=sp,module=mod,families=G,families_with_targets=length(unique(d$orthogroup[d$is_target==1])),
      odds_ratio=exp(e),low95=exp(e-1.96*s),high95=exp(e+1.96*s),P_two_sided=2*pnorm(-abs(e/s)))
 }
 o=do.call(rbind,x)
 o$BH_two_sided=p.adjust(o$P_two_sided,'BH');rob[[sp]]=o
 print(o[o$module%in%t$module[t$gonad%in%c("Testis","Ovary")],])
}
saveT(do.call(rbind,rob),'clustered_logistic')
cat('Cross-check passed\n')
