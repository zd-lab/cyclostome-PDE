from common import *
from scipy.stats import mannwhitneyu,rankdata,false_discovery_control
from math import comb
from collections import Counter,defaultdict
def getq(sp):
 q=pd.read_table(r/(sp+'.genes.tsv'),index_col='gene',low_memory=False,keep_default_na=False,na_values={})
 assert len(q.index)==len(set(q.index))
 return q.sort_values('gene_id_num')

def descriptive(sp,q):

 summ=[];ranks=[]
 for t in tissues:
  p=t+'_';tot=p+'full'
  cls={'All models':q,'GSGs':q[q.is_target==1],'With SRC':q[q.role=='GSG with SRC'],'Without SRC':q[q.role=='GSG without SRC'],'SRC paralogs':q[q.role=='SRC paralog'],'Non-GSGs':q[q.role.isin(['SRC paralog','Other non-GSG'])],'Other GSG catalogue entries':q[q.role=='Outside both groups']}
  for k,df in cls.items():
   for label,sub in [('Catalogue',df),('AS detected',df[df[tot]>0])]:
    values=[int(sub[tot].sum())]+[int(sub[p+tp].sum())for tp in evtypes]
    assert values[0]==sum(values[1:])
    summ.append([sp,t,k,label,len(sub),(sub[tot]>0).sum(),*values,int(sub[p+'SE_targets'].sum())])
    if k in ('All models','GSGs'):
     rank=sub[sub[tot]>0].sort_values([tot,'gene_id_num'],ascending=[False,True])
     top=rank.head(7);n=top[tot].sum()
     ranks.append([sp,t,k,label,len(top),n,values[0],(100*n/values[0]if values[0]else np.nan),top.is_target.sum(),','.join(top.index),','.join(str(x)for x in top[tot]),int((rank[tot]==top[tot].min()).sum())if len(top)else 0])

 return summ,ranks
def utest(x,y,exact=False):
 n=len(x);m=len(y)
 if n<2 or m<2:return ['NA',np.nan,np.nan,np.nan]
 res=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
 u=res.statistic;eff=2*u/(n*m)-1
 if not exact:return ['MWU',float(u),eff,res.pvalue]
 # Condition on the pooled ranks with ties. Group allocations of identical observations.
 pooled=np.r_[x,y];runs=Counter((rankdata(pooled)*2).astype(int))
 big=max(runs,key=runs.get);multiplicity=runs.pop(big)
 states={(0,0):1}
 for score,freq in sorted(runs.items(),key=lambda p:p[1]):
  new=defaultdict(int)
  for (ct,sm),weight in states.items():
   for k in range(min(n-ct,freq)+1):
    new[ct+k,sm+k*int(score)]+=weight*comb(freq,k)
  states=new
 target=abs(int(round(2*u-n*m)));tail=0;total=0
 for (ct,sm),weight in states.items():
  ways=weight*comb(multiplicity,n-ct);total+=ways
  if abs(sm+int(big)*(n-ct)-n*(n+m+1))>=target:tail+=ways
 assert total==comb(n+m,n)
 return ['MWU exact',float(u),eff,tail/total]
def signed(x,y):
 assert len(x)==len(y)
 z=x-y;z=z[z!=0]
 if len(z)<2:return ['Signed rank',np.nan,np.nan,np.nan]
 w=np.rint(rankdata(abs(z))*2).astype(int)
 nscore=sum(w);positive=w[z>0].sum();target=abs(int(2*positive-nscore))
 v=[1]
 for wt in w:
  nxt=[0]*(len(v)+int(wt))
  for k,m in enumerate(v):
   nxt[k]+=m;nxt[k+wt]+=m
  v=nxt
 assert sum(v)==2**len(z)
 p=sum(c for k,c in enumerate(v) if abs(2*k-nscore)>=target)/(2**len(z))
 return ['Signed rank',positive/2,2*positive/nscore-1,p]
def stats():
 summaries=[];ranks=[];report=[];pairs=[];omitted=[];audit=[]
 for sp in species:
  q=getq(sp); c=sets[sp]
  raw={(g[0],h[0])for g,h in c['groups']if len(g)==len(h)==1}
  one=[tuple(a)for a in c['one_to_one']]
  assert raw==set(one) and len(raw)==len(one)==len(set(g for g,h in one))==len(set(h for g,h in one))
  assert len(one)==(88 if sp=='Ebu' else 56)
  assert not set(c['GSGs']).intersection(c['SRC_paralogs'])
  assert set(q.index[q.is_target==1])==set(c['GSGs'])
  assert set(q.index[q.role=='SRC paralog'])==set(c['SRC_paralogs'])
  assert set(q.index[q.role=='GSG with SRC'])==set(c['GSGs_with_SRC_paralogs'])
  s0,r0=descriptive(sp,q);summaries+=s0;ranks+=r0
  for tissue in tissues:
   pk=tissue+'_'; p=pk+'full'
   def useboth(g,h,col):return int(q.at[g,col]>0 and q.at[h,col]>0)
   for g,h in one:
    assert q.at[g,'family']==q.at[h,'family'] and q.at[g,'family']
    pairs.append([sp,tissue,q.at[g,'family'],g,q.at[g,'symbol'],h,q.at[h,'symbol'],int(q.at[g,p]),int(q.at[h,p]),int(q.at[g,p]-q.at[h,p]),useboth(g,h,p),*[int(q.at[g,pk+e])for e in evtypes],*[int(q.at[h,pk+e])for e in evtypes]])
   donors=q.index[q.is_target==1];subq=q.index[q.role=='GSG with SRC'];controls=q.index[q.role=='SRC paralog']
   def run(which,variant,metric='full',universe='positive',exclude=None,group='Totals',base='full'):
    pair=which=='1:1'
    omit=set()if exclude is None else set(exclude)
    column=pk+metric
    use=q[pk+base].gt(0) if universe=='positive' else q[pk+base].ge(0)
    allowed=set(q.index[use])-omit
    if pair:
     ps=[(g,h)for g,h in one if g in allowed and h in allowed]
     a=[g for g,h in ps];b=[h for g,h in ps]
    else:
     a=[g for g in (donors if which=='All' else subq) if g in allowed];b=[g for g in controls if g in allowed]
    x=q.loc[a,column].to_numpy(int);y=q.loc[b,column].to_numpy(int)
    if pair:
     res=signed(x,y);pos=int((x>y).sum());neg=int((x<y).sum());ties=int((x==y).sum())
    else:
     res=utest(x,y,metric in ['RI','A5SS','A3SS'] or len(x)+len(y)<45)
     pos=neg=ties=None
    def mid(x):return np.median(x) if len(x) else np.nan
    def avg(x):return np.mean(x) if len(x) else np.nan
    report.append([sp,tissue,which,variant,metric,group,universe,len(x),len(y),int(x.sum()),int(y.sum()),mid(x),mid(y),avg(x),avg(y),*(res),pos,ties,neg,mid(x-y)if pair else np.nan])
   for which in ['All','With SRC','1:1']:
    run(which,'Primary')
    if which=='1:1':run(which,'All 1:1',universe='all',group='All pairs')
    if tissue!='Testis':continue
    if which!='1:1':
     for e in evtypes:run(which,'Class',metric=e,group='Event types')
    # Retain only genes passing the same support rule under a stricter read requirement.
    run(which,'Both forms',metric='both_forms',base='both_forms',group='Read support')
    run(which,'Strict',metric='complete_paths',base='complete_paths',group='Read support')
   if tissue!='Testis':continue
   def top(mask):return list(q[mask&q[p].gt(0)].sort_values([p,'gene_id_num'],ascending=[False,True]).head(7).index)
   drops={'Top 7 overall':top(q[p].ge(0)),'Top 7 GSGs':top(q.is_target==1)}
   if sp=='Ebu':
    drops={'Hydin':['g9144'],'Dnah3':['g9097'],'Both genes':['g9144','g9097'],'Original seven':['g9144','g9097','g9185','g9015','g9043','g19077','g5313'],**drops}
   else:
    for label in ['Hydin','Dnah3']:
     z=q.index[q.symbol.str.upper().eq(label.upper()) & q[p].gt(0) & q.role.isin(['GSG with SRC','GSG without SRC','SRC paralog'])]
     if len(z):drops[label]=list(z)
   seen=set()
   for name,drop in drops.items():
    active=set(q.index[q[p].gt(0)])
    for gn in drop:omitted.append([sp,name,gn,q.loc[gn,'symbol'],q.loc[gn,'role'],q.loc[gn,p]])
    for which in ['All','With SRC','1:1']:
     if which=='1:1':
      ids1={g for g,h in one if {g,h}<=active and {g,h}&set(drop)}
     else:ids1=active&set(drop)&(set(donors if which=='All' else subq)|set(controls))
     key=(which,tuple(sorted(ids1)))
     if not ids1 or key in seen:continue
     seen.add(key);run(which,name,exclude=drop,group='Exclusions')
  for typ in ['GSG with SRC','GSG without SRC','SRC paralog']:
   for t0 in tissues:
    b=q[q.role.eq(typ)]
    audit.append([sp,t0,typ,len(b),(b[t0+'_full']>0).sum(),int(b[t0+'_full'].sum())])
 names='species tissue contrast variant metric family universe n_gsg n_src gsg_total src_total gsg_median src_median gsg_mean src_mean test statistic effect p higher ties lower median_diff'.split()
 test=pd.DataFrame(report,columns=names)
 for (t0,grp),b in test[test.p.notna()].groupby(['tissue','family']):
  test.loc[b.index,'q']=false_discovery_control(b.p.to_numpy(),method='bh')
  test.loc[b.index,'n_tests']=len(b)
 test.to_csv(r/'tests.tsv',index=False,sep='\t',na_rep='NA')
 for body,key,cols in [(pairs,'one_to_one','species tissue group GSG symbol_GSG SRC symbol_SRC GSG_events SRC_events delta both_AS'.split()+['GSG_'+k for k in evtypes]+['SRC_'+k for k in evtypes]),(summaries,'summary',['species','tissue','set','universe','genes','genes_with_AS','events',*evtypes,'distinct_SE_targets']),(ranks,'rank','species tissue set universe n_top top_events total_events percent GSG_in_top genes counts tied_at_cutoff'.split()),(omitted,'outliers','species exclusion gene symbol set count'.split()),(audit,'cohorts','species tissue set genes with_events events'.split())]:
  pd.DataFrame(body,columns=cols).to_csv(r/(key+'.tsv'),index=False,sep='\t',na_rep='NA')
 print(test[test.variant.isin(['Primary','Include zero'])][['species','tissue','contrast','variant','n_gsg','n_src','gsg_median','src_median','effect','p','q']].round(5).to_string(index=False))
if __name__=='__main__':stats()
