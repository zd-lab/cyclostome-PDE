"""Assemble gene-level covariates. Run from the analysis root after prepare.py."""
import numpy as np, pandas as pd, collections as co, csv,re
from pathlib import Path
wd=Path(__file__).resolve().parent
d=wd/'data';f=wd/'final'
def loadfa(p):
 fa={}
 for l in p.open():
  if l.startswith('>'):
   g=re.search(r'g\d+',l)[0]
   assert g not in fa
   fa[g]=''
  else:fa[g]+=l.strip().rstrip('*')
 return fa
def readgff(p):
 xy={};cd=co.defaultdict(list)
 for row in p.open():
  a=row.strip().split('\t')
  if len(a)<9 or a[2] not in ('gene','CDS'):continue
  g=re.search(r'g\d+',a[8])[0]
  if a[2]=='gene':xy[g]=(a[0],a[6],a[3],a[4])
  else:cd[g].append((int(a[3]),int(a[4])))
 return {g:(seq,(st,l,r,tuple(sorted(cd[g])))) for g,(seq,st,l,r) in xy.items()}
def table(name):return pd.read_csv(d/name,sep='\t',index_col='gene')
def write(z,p):z.to_csv(p,sep='\t',lineterminator='\n',index=True,na_rep='NA')
for sp,cl,ff in [('Ebu','Eptatretus_burgeri','hagfish'),('Lmo','Lampetra_morii','lamprey')]:
 v=pd.read_table(f/(sp+'_features.tsv'),index_col='gene')
 fam={};solo={}
 for fn in ['June_Orthogroups.tsv','June_Orthogroups_UnassignedGenes.tsv']:
  for r in csv.DictReader((d/fn).open(),delimiter='\t'):
   for ident in r[cl].split(','):
    if not ident.strip():continue
    g=ident.strip().split('_')[-1]
    assert g not in fam
    fam[g]=r['Orthogroup'];solo[g]=int('Unassigned' in fn)
 assert set(v.index)==set(fam)
 v['orthogroup']=pd.Series(fam)
 v['unassignedOG']=pd.Series(solo)
 cn=v[v.is_GSG==0].orthogroup.value_counts()
 v['copies']=v.orthogroup.map(cn).fillna(0).astype(int)
 v['span']=v.end-v.start+1
 named={}
 for l in (d/(sp+'_annot.gff')).open():
  if '\tgene\t' not in l:continue
  pid=re.search(r'ID=(g\d+)([^;]*)',l); named[pid[1]]=int(len(pid[2])>1)
 assert set(v.index)==set(named)
 v['named']=pd.Series(named)
 # Map each final model back using the original strand, CDS intervals, protein sequence
 # and the inferred one-to-one contig correspondence. Only unique mappings are retained.
 curr=readgff(d/(ff+'.gff'));past=readgff(d/(sp+'_original.gff'))
 ca=loadfa(d/(sp+'.aa'));pa=loadfa(d/(sp+'_original.aa'))
 assert set(curr)==set(ca)==set(v.index) and set(past)==set(pa)
 where=co.defaultdict(list); pids=co.defaultdict(list)
 for g,(seq,key) in past.items():where[(key,pa[g])].append(g);pids[pa[g]].append(g)
 corr=co.defaultdict(co.Counter)
 for g,(seq,key) in curr.items():
  hit=where[key,ca[g]]
  if len(hit)==1:corr[seq][past[hit[0]][0]]+=1
 print(sp,'ambiguous seq keys',sum(len(t)>1 for t in corr.values()))
 idmap={};rule={}
 for g,(seq,key) in curr.items():
  hit=where[key,ca[g]]
  if len(hit)>1 and len(corr[seq])==1:hit=[z for z in hit if past[z][0] in corr[seq]]
  if len(hit)==1:idmap[g]=hit[0];rule[g]='sequence_and_CDS'
  elif g in past and past[g][1]==key and len(pa[g])==len(ca[g])+1 and ca[g] in pa[g] and (not corr[seq] or past[g][0] in corr[seq]):
   idmap[g]=g;rule[g]='same_ID_and_CDS_terminal_AA'
  elif len(pids[ca[g]])==1:
   z=pids[ca[g]][0]
   def rel(k): return tuple((l-k[3][0][0],r-k[3][0][0])for l,r in k[3])
   if rel(key)==rel(past[z][1]):idmap[g]=z;rule[g]='unique_peptide_and_relative_CDS'
 dup=co.Counter(idmap.values())
 for g,z in list(idmap.items()):
  if dup[z]>1:del idmap[g];del rule[g]
 v['original_gene']=pd.Series(idmap)
 v['match_rule']=pd.Series(rule).reindex(v.index).fillna('unmapped')
 ev=table(sp+'_proof.tsv');assert set(ev.index)==set(past)
 v=v.join(ev,on='original_gene',how='left')
 v['prot']=np.where(v.original_gene.isna(),-1,(v.protein_introns+v.prot_start+v.prot_stop>0).astype(int))
 v['rna']=np.where(v.original_gene.isna(),-1,(v.rna_introns>0).astype(int))
 v['annot']=np.where(v.original_gene.isna(),'unmapped',np.where(v.prot==1,'protein',np.where(v.rna==1,'RNA_only','no_match')))
 v['dup']=np.minimum(v.copies,3)
 a=v[v.expressed==1]
 print(a.groupby('is_target').agg({'prot':['size','mean'],'rna':'mean','named':'mean','copies':'mean'}))
 print('evidence source',a.match_rule.value_counts().to_dict(),a.annot.value_counts().to_dict(),a[a.prot<0].index.tolist()[:8])
 print('copy categories',pd.crosstab(a.is_target,a.dup))
 assert (a.copies>0).all() and a.is_GSG.sum()==0
 assert (a.prot==-1).sum()==0
 write(v,f/(sp+'_catalog.tsv'))
