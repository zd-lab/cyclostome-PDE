"""Normalize exon records for rMATS using an independently cross-checked shared transcript per gene."""
from check_basis import *
def make(sp,reference,user,target,lengths):
 old=parse(reference);src=parse(user)
 if sp=='Ebu':
  assert parse(user,'CDS')==src
  assert (set(src)-set(old))=={'g7064'}
  assert sum(j-i+1 for c,sd,ex in src['g7064'].values()for i,j in ex)==4
 else:
  assert parse(user,'CDS')==src
  mapping=dict(line.split()for line in (here/'data/remap.tsv').read_text().splitlines())
  assert set(src)==set(old)
  rename={g:mapping.get(g,g) for g in old}
  assert set(rename.values())==set(src)
  src={g:{g+'.'+k.split('.')[-1]:x for k,x in src[raw].items()}for g,raw in rename.items()}
 linked={};coords={};report=[];allids=set();extras=0;nex=0;unique=0
 for g,x in old.items():
  assert len(x)==1
  t=next(iter(x));anchor=x[t]
  prev,strand,oldex=anchor;raw,ss,ex=src[g][t]
  assert strand==ss and len(ex)==len(oldex)
  delta=oldex[0][0]-ex[0][0]
  assert all(start+delta==i and stop+delta==k for (start,stop),(i,k) in zip(ex,oldex))
  assert linked.setdefault((raw,prev,delta),True)
  assert prev in lengths
  coords[g]={}
  for tr,(c,z,ee) in src[g].items():
   assert c==raw and ss==z and tr not in allids
   allids.add(tr)
   shift=tuple((i+delta,k+delta)for i,k in ee)
   assert all(0<i<=k<=lengths[prev] for i,k in shift),(g,tr,prev,shift[0],shift[-1],lengths[prev])
   assert all(a[1]<b[0]for a,b in zip(shift,shift[1:]))
   coords[g][tr]=(prev,strand,shift);nex+=len(ee)
  assert coords[g][t]==anchor
  unique+=len(set(coords[g].values()))
  extra=len(coords[g])-1;extras+=extra
  report.append([sp,g,t,raw,prev,strand,delta,len(ex),len(coords[g]),len(set(coords[g].values())),len(set(itertools.chain.from_iterable(x[2]for x in coords[g].values()))),int(prev!=raw or delta!=0),rename[g] if sp=='Lmo' else g])
 if sp=='Lmo':assert len(allids)==27098
 stem=target/(sp+'.gtf')
 with stem.open('w',encoding='utf8',newline='\n')as fo:
  for g,G in coords.items():
   for t,(c,z,ex)in G.items():
    for n,(i,j)in enumerate(ex):
     attrs='gene_id "'+g+'"; transcript_id "'+t+'"; exon_number "'+str(n+1 if z=='+'else len(ex)-n)+'";'
     print(c,'BRAKER','exon',i,j,'.',z,'.',attrs,sep='\t',file=fo)
 assert parse(stem)==coords
 with (target/(sp+'.audit.tsv')).open('w',encoding='utf8',newline='')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n')
  w.writerow('species gene anchor source_seq reference_seq strand delta anchor_exons transcripts exon_paths distinct_exons changed source_gene'.split());w.writerows(report)
 meta=dict(genes=len(coords),transcripts=len(allids),distinct_paths=unique,additional=extras,exons=nex,multi=sum(x[8]>1 for x in report),anchor_change=sum(x[11]for x in report),seq_change=sum(x[3]!=x[4]for x in report),nonzero_offset=sum(x[6]!=0 for x in report),anchor_exact=sum(x[t]==old[g][t]for g,x in coords.items()for t in old[g]),file_sha256=hashlib.sha256(stem.read_bytes()).hexdigest())
 print('OK',sp,meta,flush=True)
 (target/(sp+'.metrics.json')).write_text(json.dumps(meta,indent=1))
 return meta
import itertools
