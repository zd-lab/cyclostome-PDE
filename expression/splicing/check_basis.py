from pathlib import Path
from collections import defaultdict,Counter
import sys,csv,json,re,hashlib,math
here=Path(__file__).resolve().parent;d=here/'data'
gx=re.compile(r'gene_id "([^"]+)"')
tx=re.compile(r'transcript_id "([^"]+)"')
def parse(p,feat='exon'):
 by=defaultdict(lambda:defaultdict(list));bad=[];loci={};n=0
 with p.open(encoding='utf-8')as f:
  for l in f:
   if l.startswith('#'):continue
   a=l.rstrip('\r\n').split('\t')
   if len(a)<9 or a[2]!=feat:continue
   n+=1;g=gx.search(a[8]);t=tx.search(a[8])
   if not g or not t:bad.append(l[:160]);continue
   g=g[1];t=t[1];ch=a[0];sd=a[6];e=(int(a[3]),int(a[4]))
   if loci.setdefault((g,t),(ch,sd))!=(ch,sd):bad.append(l[:160]);continue
   by[g][t].append(e)
 for g in by:
  for t,ex in list(by[g].items()):
   by[g][t]=(*loci[g,t],tuple(sorted(ex)))
 assert len(bad)==0,(len(bad),bad[:2])
 print(p.name,feat,'rows',n,'genes',len(by),'tx',len(loci),'multi',sum(len(a)>1 for a in by.values()),'overlaps',sum(any(a[1]>=b[0]for a,b in zip(es,es[1:]))for aa in by.values()for c,s,es in aa.values()))
 return by
