from pathlib import Path
import csv,collections,re,sys,math,json
import numpy as np
wd=Path(__file__).resolve().parent
d=wd/'data';out=wd/'final';out.mkdir(exist_ok=True)
def save(p,rows):
 with p.open('w',encoding='utf8',newline='')as h:csv.writer(h,delimiter='\t',lineterminator='\n').writerows(rows)
def tbl(n):
 return [r for r in list(csv.reader((d/f'S{n}.tsv').open(encoding='utf8'),delimiter='\t'))[2:] if r and r[0]]
for sp,ff,no,pair in [('Ebu','hagfish',11,13),('Lmo','lamprey',12,15)]:
 with (d/(sp+'_input.tsv')).open(encoding='utf8')as fh:
  it=csv.reader(fh,delimiter='\t')
  head=next(it);vals=[[r[0]]+[float(t)for t in r[1:]]for r in it]
 assert len(head)==(32 if sp=='Ebu'else 24)
 ids=[r[0] for r in vals]
 mat=np.array([r[1:]for r in vals],dtype=float)
 assert np.all(np.isfinite(mat))and (mat>=0).all() and len(set(ids))==len(ids)
 assert len(set(head))==len(head)
 samp=head[1:];tiss=[v.rsplit('_',1)[0] for v in samp]
 save(out/(sp+'_samples.tsv'),[['sample','tissue','suffix']]+[[s,t,s.rsplit('_',1)[1]] for s,t in zip(samp,tiss)])
 gff={};cds=collections.defaultdict(list);tx=collections.defaultdict(set)
 for line in (d/(ff+'.gff')).open():
  l=line.strip().split('\t')
  if len(l)<9:continue
  if l[2]=='gene':
   k=re.search(r'ID=(g\d+);?',l[8])[1]
   assert k not in gff
   gff[k]=(l[0],int(l[3]),int(l[4]),l[1],l[6])
  if l[2]=='CDS':
   m=re.search(r'Parent=((g\d+)\.t\d+)',l[8]); k=m[2];tx[k].add(m[1]);cds[k].append((int(l[3]),int(l[4])))
 assert set(gff)==set(ids)
 gs={l[1 if no==11 else 3]:l for l in tbl(no)}
 assert len(gs)==len(tbl(no))
 assert set(gs)<=set(gff)
 xy=[k for k,l in gs.items() if tuple(map(int,(l[3:5] if no==11 else l[1:3])))!=gff[k][1:3]]
 assert not xy
 pairrows=tbl(pair)
 pg=set(x.strip().split('_')[-1] for l in pairrows for x in l[0].split(',') if x.strip())
 targets=set(x.strip().split('_')[-1] for l in pairrows for x in l[1].split(',') if x.strip())
 paired=set(x.strip().split('_')[-1] for l in pairrows if l[1].strip() for x in l[0].split(',') if x.strip())
 assert pg<=set(gs)and targets<=set(gff)
 assert len(targets)==(435 if sp=='Ebu'else 367)
 assert not (targets & set(gs))
 target=targets-set(gs)
 # Arithmetic means within each tissue on untransformed TPM. Avoid rounding prior to filtering.
 tissues=list(dict.fromkeys(tiss))
 assert len(tissues)==(15 if sp=='Ebu'else 13)
 if sp=='Lmo':assert 'Eye_g' in samp
 groups=[[j for j,v in enumerate(tiss) if v==t] for t in tissues]
 avg=np.column_stack([mat[:,jj].mean(axis=1) for jj in groups])
 assert np.isfinite(avg).all()
 tpm={g for g,v in zip(ids,avg)if v.max()>=1-1e-12}
 use=tpm-set(gs)
 assert not use&set(gs)
 save(out/(sp+'_tissue_means.tsv'),[['gene']+tissues]+[[g]+list(y)for g,y in zip(ids,avg)])
 save(out/(sp+'_tissue_design.tsv'),[['tissue','n','samples']]+[[t,len(jj),','.join(samp[j]for j in jj)]for t,jj in zip(tissues,groups)])
 if sp=='Lmo':
  alt=avg[:,[i for i,t in enumerate(tissues) if t!='Eye']]
  print('Lmo exclusively passing via Eye',sum(g in use and v.max()<1-1e-12 for g,v in zip(ids,alt)),sum(g in use&target and v.max()<1-1e-12 for g,v in zip(ids,alt)))
 summary=dict(species=sp,all_genes=len(ids),samples=len(samp),n_tissues=len(set(tiss)),excluded_gsg=len(gs),coords_match=len(gs)-len(xy),listed_gsg=len(pg),paired_gsg=len(paired),pairs_SRC=len(targets),overlap_GSG=len(targets&set(gs)),non_GSG=len(ids)-len(gs),tissue_TPM_ge1=len(use),target_retained=len(use&target),max_equal_one=int(sum(g not in gs and abs(y.max()-1.)<1e-12 for g,y in zip(ids,avg))))
 print(summary,flush=True)
 (out/(sp+'_input.json')).write_text(json.dumps(summary,indent=2))
 features=[['gene','seq','start','end','source','strand','is_GSG','is_target','passes_TPM','expressed','meanTPM','balancedTPM','CDSbp','transcript','nCDS']]
 useidx=[]
 for i,k in enumerate(ids):
  x=mat[i];blocks=sorted(cds[k]);un=[]
  for start,end in blocks:
   if un and start<=un[-1][1]+1:un[-1][1]=max(un[-1][1],end)
   else:un.append([start,end])
  ln=sum(b-a+1 for a,b in un)
  balanced=float(avg[i].mean())
  if k in use:useidx.append(i)
  features.append([k,*gff[k],int(k in gs),int(k in target),int(k in tpm),int(k in use),x.mean(),balanced,ln,','.join(sorted(tx[k])),len(un)])
 save(out/(sp+'_features.tsv'),features)
 print('TX',collections.Counter(len(tx[k])for k in ids),'CDS zero',sum(not cds[k] for k in ids),flush=True)
 save(out/(sp+'_TPM.tsv'),[head]+[vals[i]for i in useidx])
 save(out/(sp+'_omitted.tsv'),[['gene','reason']]+[[k,'S'+str(no)+' GSG' if k in gs else 'max tissue mean TPM < 1'] for k in ids if k not in use])
