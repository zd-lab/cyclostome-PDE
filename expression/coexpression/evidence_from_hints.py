import re,collections,sys
from pathlib import Path
# Optional. Provide the two original BRAKER hintsfile.gff files as command line arguments.
assert len(sys.argv)==3
for sp,src in zip(['Ebu','Lmo'],sys.argv[1:]):
 d=Path('data')
 fn=sp+'_original.gff'
 ex=collections.defaultdict(list);info={}
 def chrom(st):
  return st
 for raw in (d/fn).open():
  a=raw.strip().split('\t')
  if len(a)<9 or a[2] not in ['gene','CDS']:continue
  x=re.search('(?:ID=|Parent=)(g[0-9]+)',a[-1])[1]
  if a[2]=='gene':info[x]=(chrom(a[0]),a[6])
  else:ex[x].append((int(a[3]),int(a[4])))
 look=collections.defaultdict(list);lengths={}
 for gid,s in info.items():
  b=sorted(ex[gid]);intr=[(l[1]+1,r[0]-1) for l,r in zip(b,b[1:])if l[1]+1<r[0]]
  lengths[gid]=len(intr)
  for v in intr:look[(s[0],s[1],'intron',*v)].append(gid)
  for what,iv in zip(['start','stop'] if s[1]=='+'else ['stop','start'],[(b[0][0],b[0][0]+2),(b[-1][1]-2,b[-1][1])]):
   look[(s[0],s[1],what,*iv)].append(gid)
 matches=collections.defaultdict(set);ct=collections.Counter()
 for row in Path(src).open():
  a=row.strip().split('\t')
  if len(a)<9 or a[2]not in ('intron','start','stop') or a[1]not in ('ProtHint','b2h'):continue
  key=(a[0],a[6],a[2],int(a[3]),int(a[4]))
  if key not in look:continue
  for gid in look[key]:
   matches[gid,a[1],a[2]].add(key)
 with open(d/(sp+'_proof.tsv'),'w')as fh:
  print('gene','n_introns','protein_introns','rna_introns','prot_start','prot_stop',sep='\t',file=fh)
  for g in info:
   vals=[len(matches[g,t,k])for t,k in [('ProtHint','intron'),('b2h','intron'),('ProtHint','start'),('ProtHint','stop')]]
   print(g,lengths[g],*vals,sep='\t',file=fh)
   ct.update({i:1 for i,z in enumerate(vals) if z})
 print(sp,ct)
