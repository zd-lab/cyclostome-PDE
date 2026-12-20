from common import *
import csv,os
from collections import defaultdict
def count_matrix(sp):
 # Read only the metadata needed for event assignment and the gene-set tests.
 q=pd.read_table(d/(sp+'.metadata.tsv'), index_col='gene', keep_default_na=False, dtype=str)
 assert q.index.is_unique
 q['is_target']=q.index.isin(sets[sp]['GSGs']).astype(int)
 c=sets[sp];q['role']='Other non-GSG';q.loc[c['GSGs'],'role']='GSG without SRC';q.loc[c['GSGs_with_SRC_paralogs'],'role']='GSG with SRC'
 q.loc[c['SRC_paralogs'],'role']='SRC paralog'
 q.loc[c['excluded_from_GSG'],'role']='Outside both groups'
 q['gene_id_num']=[int(g[1:]) for g in q.index]
 return q
def parse(sp,folder,q,tag):
 # Coordinates are the original rMATS half-open intervals in file order.
 # Dropping multi-gene event signatures avoids duplicate credit across loci.
 chrom=set(q.chrom)
 strip_chr={('chr'+n):n for n in chrom}
 bytid={};seen=set();rows=[];checks=[]
 ns=[ids(sp,t)for t in tissues]
 aliases={}
 for typ in evtypes:
  fn=folder/(typ+'.MATS.JC.txt')
  a=pd.read_table(fn,dtype=str,keep_default_na=False)
  keys=list(a.columns);start=keys.index('strand')+1;end=keys.index('IJC_SAMPLE_1')
  coords=[f for f in keys[start:end]if not f.startswith('ID')]
  assert len(coords)==(8 if typ=='MXE'else 6),(typ,keys)
  a['gene']=a.GeneID.str.strip('"')
  a['chrom']=a['chr'].map(lambda c:c if c in chrom else strip_chr.get(c,c))
  a['type']=typ
  assert set(a.chrom)<=chrom and set(a.gene)<=set(q.index),(set(a.chrom)-chrom,list(set(a.gene)-set(q.index))[:3])
  assert (a.chrom.values==q.loc[a.gene,'chrom'].values).all()and(a.strand.values==q.loc[a.gene,'strand'].values).all()
  a['intervals']=a[coords].agg(','.join,axis=1) if len(a)else ''
  a['signature']=a.type+'|'+a.chrom+'|'+a.strand+'|'+a.intervals
  a['target']=a.chrom+'|'+a.strand+'|'+a[coords[0]]+'|'+a[coords[1]]
  a['classID']=a['ID']
  a['origin']='GTF'
  if tag in ('full','novelSS'):
   assert a.classID.is_unique
   for ident in ('novelJunction','novelSpliceSite'):
    aux=pd.read_table(folder/('fromGTF.'+ident+'.'+typ+'.txt'),dtype=str,keep_default_na=False)
    valid=a.classID.isin(aux.ID)
    assert valid.sum()==len(aux) and a.loc[valid,'origin'].eq('GTF').all()
    assert (a[valid].set_index('ID').loc[aux.ID,list(aux.columns)[1:]].values==aux.iloc[:,1:].values).all()
    a.loc[valid,'origin']=ident
  columns=['IJC_SAMPLE_1','SJC_SAMPLE_1','IJC_SAMPLE_2','SJC_SAMPLE_2','IncFormLen','SkipFormLen']
  a['duplicate']=a.duplicated('signature',keep=False)
  ambig=set(a.loc[a.duplicate].groupby('signature')['gene'].nunique().loc[lambda x:x>1].index)
  dup=a.duplicate & ~a.signature.isin(ambig)
  if dup.any():
   assert (a.loc[dup].groupby('signature')[columns].nunique()<=1).all(axis=None)
  n=len(a);namb=int(a.signature.isin(ambig).sum())
  if namb:a.loc[a.signature.isin(ambig)].to_csv(r/(sp+'.'+tag+'.'+typ+'.ambiguous.tsv.gz'),sep='\t',index=False)
  a=a[~a.signature.isin(ambig)].drop_duplicates('signature').copy()
  checks.append([sp,tag,typ,n,namb,n-namb-len(a),len(a),'|'.join(coords)])
  if not len(a):continue
  lf=a.IncFormLen.astype(float).to_numpy()[:,None];ls=a.SkipFormLen.astype(float).to_numpy()[:,None];assert np.all(lf>0) and np.all(ls>0)
  icols={'SE':['upstream_to_target_count','target_to_downstream_count','upstream_to_downstream_count'],'MXE':['upstream_to_first_count','first_to_downstream_count','upstream_to_second_count','second_to_downstream_count']}.get(typ,[])
  if typ in ['A5SS','A3SS']:icols=['long_to_flanking_count','short_to_flanking_count']
  if typ=='RI':icols=['upstream_to_intron_count','intron_to_downstream_count','upstream_to_downstream_count']
  lengths=[len(z)for z in ns]
  if icols:
   inf=np.stack([a[cl].str.split(',',expand=True).to_numpy(dtype=np.int64)for cl in icols],axis=-1)
   assert inf.shape==(len(a),sum(lengths),len(icols))
   minJ=inf.min(axis=2)
  else:minJ=np.ones((len(a),sum(lengths)),dtype=int)
  for j,t in enumerate(tissues,1):
   names=ns[j-1];ij,sj=[a[k+'_SAMPLE_'+str(j)].str.split(',',expand=True).to_numpy(dtype=np.int64)for k in ['IJC','SJC']]
   assert ij.shape==sj.shape==(len(a),len(names))
   psi=np.divide(ij*ls,ij*ls+sj*lf,out=np.full(ij.shape,np.nan),where=(ij+sj)>0)
   for i,name in enumerate(names):a[name+'_PSI']=np.round(psi[:,i],6)
   if 'IncLevel'+str(j) in a:
    reported=a['IncLevel'+str(j)].str.split(',',expand=True).replace('NA',np.nan).to_numpy(dtype=float)
    assert not (np.abs(reported-psi)>.000501).any(),(typ,j)
   lo=(ij+sj>=10)&(psi>=.1)
   both=(psi>=.1)&(psi<=.9)&(ij>0)&(sj>0)
   cm=minJ[:,sum(lengths[:j-1]):sum(lengths[:j])] if icols else np.minimum(ij,sj)
   for i,name in enumerate(names):a[name+'_minimum_junction_support']=cm[:,i]
   if tag=='full':assert bool(icols)
   req=both&(cm>=1)
   for key,ok in [('main',lo),('aggregate',both&(ij+sj>=10)),('strict20',(psi>=.1)&(ij+sj>=20)),('complete_paths',req&(ij+sj>=10)),('both_forms',lo&(ij>=1)&(sj>=1)),('all_junctions',lo&(cm>=1)),('minor3',req&(ij+sj>=10)&(ij>=3)&(sj>=3)),('two_each',req&(ij+sj>=10)&(cm>=2))]:
    a[t+'_'+key]=ok.sum(axis=1)
  use=['gene','type','classID','origin','chrom','strand','intervals','target','signature']+columns+[k+'_PSI' for x in ns for k in x]+[k+'_minimum_junction_support' for x in ns for k in x]+[t+'_'+v for t in tissues for v in ['main','aggregate','strict20','complete_paths','both_forms','all_junctions','minor3','two_each']]
  rows.append(a[use])
 raw=pd.concat(rows,ignore_index=True)
 assert raw.signature.is_unique
 if tag=='full':
  raw.to_csv(r/(sp+'.events.tsv.gz'),sep='\t',index=False,compression={'method':'gzip','compresslevel':2},na_rep='NA')
 if tag=='novelSS':raw.to_csv(r/(sp+'.expanded_events.tsv.gz'),sep='\t',index=False,compression={'method':'gzip','compresslevel':2},na_rep='NA')
 for t in tissues:
  keep=raw[raw[t+'_main']>=2]
  if tag in ('full','novelSS'):
   classes=pd.DataFrame([{'sp':sp,'tissue':t,'run':tag,'type':k,'events':int((keep.type==k).sum()),'GSG_events':int(((keep.type==k)&keep.gene.isin(sets[sp]['GSGs'])).sum()),'SRC_events':int(((keep.type==k)&keep.gene.isin(sets[sp]['SRC_paralogs'])).sum()),'strict_count':int(((raw.type==k)&(raw[t+'_complete_paths']>=2)).sum())}for k in evtypes])
   classes.to_csv(r/(sp+'.'+t+'.'+tag+'.classes.tsv'),sep='\t',index=False)
  cnt=keep.groupby('gene').size()
  q[t+'_'+tag]=cnt.reindex(q.index,fill_value=0)
  if tag in ('full','novelSS'):
   stem=t+('_' if tag=='full' else '_novel_')
   for et in evtypes:
    sub=raw[raw.type==et]
    q[stem+et]=sub[sub[t+'_main']>=2].groupby('gene').size().reindex(q.index,fill_value=0)
    q[stem+'strict_'+et]=sub[sub[t+'_complete_paths']>=2].groupby('gene').size().reindex(q.index,fill_value=0)
   assert q[t+'_'+tag].equals(q[[stem+et for et in evtypes]].sum(axis=1))
   q[stem+'strict']=q[[stem+'strict_'+et for et in evtypes]].sum(axis=1)
  if tag=='full':
   for et in evtypes:q[t+'_'+et]=keep[keep.type==et].groupby('gene').size().reindex(q.index,fill_value=0)
   assert (q[t+'_full']==q[[t+'_'+et for et in evtypes]].sum(axis=1)).all()
   q[t+'_SE_targets']=keep[keep.type=='SE'].groupby('gene').target.nunique().reindex(q.index,fill_value=0)
   for k in ['aggregate','strict20','complete_paths','both_forms','all_junctions','minor3','two_each']:
    q[t+'_'+k]=raw[raw[t+'_'+k]>=2].groupby('gene').size().reindex(q.index,fill_value=0)
   q[t+'_positive']=(q[t+'_full']>0).astype(int)
   q[t+'_rank']=q.sort_values([t+'_full','gene_id_num'],ascending=[False,True])[t+'_full'].rank(method='first',ascending=False).astype(int)
   print(sp,t,'positive',len(cnt),'all',len(keep),'GSG',q.loc[q.is_target==1,t+'_full'].sum())
 return checks
def quantify(sp):
 q=count_matrix(sp)
 folder=d/'calls'/'standard'/sp/'output'
 checks=parse(sp,folder,q,'full')
 pd.DataFrame(checks,columns=['species','run','type','rows','multi_gene_rows','dup_same_gene','unique','coordinates']).to_csv(r/(sp+'.audit.tsv'),index=False,sep='\t')
 q.sort_values('Testis_rank').to_csv(r/(sp+'.genes.tsv'),sep='\t',index_label='gene',na_rep='NA')

if __name__=='__main__':
 for sp in species:quantify(sp)
