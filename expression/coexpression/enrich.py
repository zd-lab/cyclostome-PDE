"""Exact one-sided module enrichment conditional on stratum totals and module sizes.
All statistics in each analysis are recomputed on its own background. No gene-level
P values are used for the WGCNA enrichment tests. Joint tests across modules are
not assumed independent. The exact marginal conditional null is obtained by
convolving hypergeometric PMFs, so there is no randomization error in the P values.
"""
from pathlib import Path
import numpy as np,pandas as pd, math,collections,json,sys
wd=Path(__file__).resolve().parent
f=wd/'final'
o=wd/'results';o.mkdir(exist_ok=True)
def load(p):return pd.read_csv(p,sep='\t',index_col=0)
def save(x,n,idx=False):x.to_csv(o/(n+'.tsv'),sep='\t',na_rep='NA',index=idx,lineterminator='\n')
def bh(p):
 p=np.array(p);s=np.argsort(p);adj=np.empty(len(p))
 adj[s]=np.minimum(1,np.minimum.accumulate((len(p)*p[s]/np.arange(1,len(p)+1))[::-1])[::-1]);return adj
def prob(N,K,n):
 # Choose among K module members and N-K nonmembers. Fixed number n of labelled genes.
 a=max(0,n-N+K);b=min(K,n)
 p=np.zeros(b+1)
 p[a]=1.
 for k in range(a,b):p[k+1]=p[k]*((K-k)*(n-k))/((k+1)*(N-K-n+k+1))
 p/=p.sum()
 assert abs(p@np.arange(len(p))-n*K/N)<1e-8
 return p
def quant(v,bins):
 cuts=np.quantile(v,np.arange(1,bins)/bins)
 return np.searchsorted(cuts,v,side='left')+1,cuts
def strata(v,bins=5,method='main'):
 # Annotation proxy based on matches to BRAKER evidence, not a confidence score.
 s=v[['annot']].copy()
 s['copy_group']=np.select([v.copies==1,v.copies==2,v.copies<=5],[1,2,3],default=6)
 if method=='alternative':s['annot']=v.named.astype(str)
 if method=='both':s['CDS_q']=quant(v.CDSbp,4)[0]
 s['expression_q'],e=quant(v.balancedTPM if method!='alternative' else v.meanTPM,bins)
 s['length_q'],l=quant(v.span if method!='alternative' else v.CDSbp,bins)
 return s.astype(str).agg('|'.join,axis=1),e,l
def run(sp,scenario,v,c,method='main',bins=5):
 assert len(v)>0 and v.is_GSG.sum()==0 and v.index.is_unique and v.merged.notna().all()
 v=v.copy();v['stratum'],e,l=strata(v,bins,method)
 n=int(v.is_target.sum());N=len(v)
 cats=sorted(set(v.merged)-{'grey'});cc=c.loc[cats]
 keys={cc[t].idxmax():t for t in ['Testis','Ovary']};assert len(keys)==2
 ss=v.groupby('stratum').is_target.agg(['sum','size']).rename(columns={'sum':'targets','size':'genes'})
 ss['wt']=ss.targets/ss.genes
 v['conditional_weight']=v.stratum.map(ss.wt)
 ss['free']=((ss.targets>0)&(ss.targets<ss.genes)).astype(int)
 summary.append(dict(species=sp,scenario=scenario,N=N,n=n,unassigned=(v.merged=='grey').sum(),grey_targets=v.loc[v.merged=='grey','is_target'].sum(),modules=len(cats),strata=len(ss),informative=ss.free.sum(),fixed_labels=ss.loc[ss.free==0,'targets'].sum(),expression_edges='|'.join(map(str,e)),length_edges='|'.join(map(str,l))))
 co=pd.crosstab(v.stratum,v.merged).loc[ss.index]
 sums=ss.join(co);sums.insert(0,'scenario',scenario);sums.insert(0,'species',sp);stratt.append(sums.reset_index())
 for lab,x in [('ln1p_balancedTPM',np.log1p(v.balancedTPM)),('ln_span',np.log(v.span)),('ln1p_meanTPM',np.log1p(v.meanTPM)),('ln_CDSbp',np.log(v.CDSbp)),('ln_copies',np.log(v.copies)),('multi_copy',v.copies.gt(1).astype(float)),('protein_hint',v.prot.eq(1).astype(float)),('RNA_only',v.annot.eq('RNA_only').astype(float)),('named',v.named)]:
  obs=x[v.is_target==1].mean();before=x.mean();after=(v.conditional_weight*x).sum()/n
  sd=x.std()
  bal.append(dict(species=sp,scenario=scenario,feature=lab,target=obs,background=before,matched=after,SMD_before=(obs-before)/sd if sd else 0,SMD_after=(obs-after)/sd if sd else 0))
 if scenario=='Primary':save(v.drop(columns=['seq','start','end','strand'],errors='ignore'),sp+'_network_genes',True)
 rows=[]
 for m in cats:
  K=int((v.merged==m).sum());k=int(v.loc[v.merged==m,'is_target'].sum())
  expected=n*K/N
  base=prob(N,K,n)
  null=np.array([1.])
  for nn,kk,tt in zip(ss.genes,co[m],ss.targets):
   if tt and kk:null=np.convolve(null,prob(nn,kk,tt))
  null=null/null.sum()
  assert k<len(null)
  mean=(co[m]*ss.wt).sum()
  assert abs(mean-np.arange(len(null))@null)<1e-7
  low,high=np.searchsorted(np.cumsum(null),[.025,.975])
  raw=base[k:].sum();p=null[k:].sum()
  rows.append(dict(species=sp,scenario=scenario,module=m,gonad=keys.get(m,''),top_tissue=cc.loc[m].idxmax(),r_top=cc.loc[m].max(),r_testis=cc.loc[m,'Testis'],r_ovary=cc.loc[m,'Ovary'],N=N,n=n,module_size=K,observed=k,observed_pct=k/n*100,unmatched_expected=expected,unmatched_FE=k/expected,unmatched_P=min(raw,1.),expected=mean,expected_pct=100*mean/n,fold=k/mean if mean>0 else np.nan,null025=low,null975=high,P=min(p,1.)))
 t=pd.DataFrame(rows)
 t['unmatched_FDR']=bh(t.unmatched_P);t['FDR']=bh(t.P)
 results.append(t)
 return t
summary=[];bal=[];results=[];stratt=[];corr=[];sens=[]
for sp in ['Ebu','Lmo']:
 cat=load(f/(sp+'_catalog.tsv'))
 v=cat[cat.expressed==1].copy()
 tpm=load(f/(sp+'_TPM.tsv'))
 avg=load(f/(sp+'_tissue_means.tsv'))
 assert v.index.equals(tpm.index) and (avg.loc[tpm.index].max(axis=1)>=1-1e-12).all()
 assert set(tpm.index)==set(avg.index[avg.max(axis=1)>=1-1e-12])-set(cat.index[cat.is_GSG==1])
 assert (sp!='Lmo' or 'Eye_g' in tpm.columns)

 dd=f/(sp+'_all')
 m=load(dd/'modules.tsv')
 z=v.loc[m.index].join(m)
 assert len(z)==len(v)
 assert m.index.is_unique and not z.is_GSG.any()
 c=load(dd/'merged_cor.tsv');c.index=c.index.str[2:];c=c.drop(index='grey',errors='ignore')
 me=load(dd/'merged_ME.tsv');traits=load(dd/'traits.tsv')
 assert list(me.index)==list(traits.index)==list(tpm.columns)
 for color in c.index:
  for t in traits.columns:
   r=c.loc[color,t];assert abs(r-np.corrcoef(me['ME'+color],traits[t])[0,1])<1e-9
   corr.append(dict(species=sp,scope='all',module=color,tissue=t,r=r))
 primary=run(sp,'Primary',z,c)
 run(sp,'Assigned_only',z[z.merged!='grey'],c)
 run(sp,'Alternate_proxies',z,c,method='alternative')
 run(sp,'Span_and_CDS',z,c,method='both')
 run(sp,'Deciles',z,c,bins=10)
 run(sp,'Assigned_OGs',z[z.unassignedOG==0],c)
res=pd.concat(results,ignore_index=True)
res['pooled_FDR']=res.groupby('scenario').P.transform(bh)
save(res,'module_tests');save(pd.DataFrame(summary),'backgrounds')
save(pd.DataFrame(corr),'correlations');save(pd.DataFrame(bal),'balance')
save(pd.concat(stratt,ignore_index=True).fillna(0),'strata')
print(res.loc[res.gonad!='',['species','scenario','module','gonad','n','observed','expected','fold','unmatched_FDR','P','FDR']].round(5).to_string(index=False))
print(pd.DataFrame(bal).query("scenario=='Primary'").pivot(index='feature',columns='species',values='SMD_after').round(3))
print(pd.DataFrame(summary).query("scenario=='Primary'").iloc[:,:10])
