import os,json,gzip,hashlib,collections,time,csv,sys,pysam
from pathlib import Path
A=Path(sys.argv[1]);O=Path(sys.argv[2]);I=O
f=pysam.FastaFile(str(A/'Ebu.jing.genome.final.fa'));h=pysam.FastaFile(str(A/'genome.FINAL.fasta'),filepath_index=str(I/'historical.fai'))
p=pysam.FastaFile(str(A/'genome.fa'),filepath_index=str(I/'prescaffold.fai'))
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def digest(fa,n):
 q=hashlib.sha256()
 for a in range(0,fa.get_reference_length(n),1000000):q.update(fa.fetch(n,a,min(a+1000000,fa.get_reference_length(n))).upper().encode())
 return q.hexdigest()
def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
final=collections.defaultdict(list)
for n,L in zip(f.references,f.lengths):final[(L,digest(f,n))].append(n)
raw=json.load(gzip.open(O/'original_to_historical_components.json.gz','rt'));old_by_name=collections.defaultdict(list)
for rows in raw.values():
 for r in rows:
  name=r['scaffold'];i=int(name.split('_')[-1]);old='HiC_scaffold_'+str(i if r['group']=='SRC' else i+1 if r['group']=='GRS' else i)
  old_by_name[old].append(r)
segments={};whole=[];split=[];unresolved=[];used=set()
for n,L in zip(h.references,h.lengths):
 matches=final.get((L,digest(h,n)),[])
 if len(matches)==1:
  segments[n]=[dict(old_start=0,old_end=L,final_scaffold=matches[0],final_start=0,final_end=L,orientation='+',evidence='exact_whole_sequence_SHA256')];used.update(matches);whole.append((n,matches[0],L))
 else:
  segments[n]=[]
  for r in sorted(old_by_name[n],key=lambda x:x['start']):
   seq=h.fetch(n,r['start'],r['end']).upper();matches=[(z,'+') for z in final.get((len(seq),sha(seq)),[])]+[(z,'-') for z in final.get((len(seq),sha(rc(seq))),[])]
   if len(matches)==1:
    z,st=matches[0];segments[n].append(dict(old_start=r['start'],old_end=r['end'],final_scaffold=z,final_start=0,final_end=len(seq),orientation=st,evidence='exact_component_sequence_SHA256'));used.add(z);split.append((n,r['start'],r['end'],z,st))
   else:unresolved.append(dict(old_scaffold=n,old_start=r['start'],old_end=r['end'],candidates=matches))
new=collections.defaultdict(list);checked=0;left=[]
for source,rows in raw.items():
 for r in rows:
  i=int(r['scaffold'].split('_')[-1]);old='HiC_scaffold_'+str(i if r['group']=='SRC' else i+1 if r['group']=='GRS' else i)
  seg=[z for z in segments[old] if z['old_start']<=r['start'] and r['end']<=z['old_end']]
  if len(seg)!=1:left.append(r);continue
  z=seg[0];rr=dict(r);rr['scaffold']=z['final_scaffold'];rr['group']=r['group'] if r['group'] in ['SRC','GRS'] else 'unplaced'
  if z['orientation']=='+':rr['start']=r['start']-z['old_start'];rr['end']=r['end']-z['old_start']
  else:rr['start']=z['old_end']-r['end'];rr['end']=z['old_end']-r['start'];rr['strand']='-' if r['strand']=='+' else '+'
  seq=p.fetch(source,r['source_start'],r['source_end']).upper();seq=seq if rr['strand']=='+' else rc(seq)
  if seq!=f.fetch(rr['scaffold'],rr['start'],rr['end']).upper():raise RuntimeError('Component sequence mismatch '+source+' '+rr['scaffold'])
  new[source].append(rr);checked+=1
with gzip.open(O/'original_to_final_components.json.gz','wt') as out:json.dump(dict(new),out)
(O/'historical_to_final_sequence_segments.json').write_text(json.dumps(segments,indent=2))
summary={'status':'complete','whole_historical_sequences_matched':len(whole),'historical_sequences_matched_by_split_components':sorted(set(z[0] for z in split)),'split_components_matched':len(split),'unresolved_historical_components':unresolved,'final_sequences_accounted_for':len(used),'final_sequence_count':len(f.references),'final_sequences_unaccounted_for':sorted(set(f.references)-used),'source_component_sequences_exactly_verified':checked,'source_components_unresolved':len(left),'whole_matches':whole,'split_matches':split,'time':time.strftime('%Y-%m-%dT%H:%M:%S%z')}
(O/'02c_reference_translation.done.json').write_text(json.dumps(summary,indent=2));print(json.dumps({k:v for k,v in summary.items() if k not in ['whole_matches','split_matches']},ensure_ascii=False),flush=True)
