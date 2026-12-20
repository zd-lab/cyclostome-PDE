import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import re,csv,json,gzip,time,bisect,collections,multiprocessing as mp
from pathlib import Path
import numpy as np,pysam
import sys
REF=sys.argv[1];BAM=Path(sys.argv[2]);BASE=O=Path(sys.argv[3]);T=O/'long_parts'
Q=[0,1,5,10,15,20,25,30]
METRICS=['left_anchor','right_anchor','continuous_bridge','nonrepeat_continuous_bridge','collinear_SA_link','nonrepeat_collinear_SA_link','continuous_or_collinear','nonrepeat_continuous_or_collinear']
def read(p):return list(csv.DictReader(open(p),delimiter='\t'))
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def amount(blocks,a,b,pref=None):
 return sum((int(pref[min(y,b)]-pref[max(x,a)]) if pref is not None else min(y,b)-max(x,a)) for x,y in blocks if min(y,b)>max(x,a))
def segment(n,start,strand,cigar,mq):
 ops=[(int(x),o) for x,o in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]
 if not ops or ''.join(str(x)+o for x,o in ops)!=cigar:raise ValueError('CIGAR parse')
 qlen=sum(x for x,o in ops if o in 'MISH=X');qs=0
 for x,o in ops:
  if o in 'SH':qs+=x
  else:break
 qe=qlen
 for x,o in reversed(ops):
  if o in 'SH':qe-=x
  else:break
 p=start;blocks=[]
 for x,o in ops:
  if o in 'M=X':blocks.append((p,p+x));p+=x
  elif o in 'DN':p+=x
 return dict(scaffold=n,start=start,end=p,strand=strand,cigar=cigar,mapq=mq,qlen=qlen,qs=qs,qe=qe,blocks=blocks)
def put(d,k,name,q):
 if q>d[k].get(name,-1):d[k][name]=q

def run(n):
 dest=T/(n+'.json')
 if dest.exists():return json.loads(dest.read_text())
 t0=time.time();gaps=[(int(z['start']),int(z['end'])) for z in read(BASE/'grs_gaps.tsv') if z['scaffold']==n];starts=[a for a,b in gaps]
 with pysam.FastaFile(REF) as fa:seq=fa.fetch(n).upper()
 L=len(seq);mask=np.frombuffer(seq.encode(),dtype='S1')!=b'N'
 for a,b in json.load(gzip.open(BASE/'grs_repeat_union.json.gz','rt'))[n]:mask[a:b]=False
 pref=np.concatenate((np.zeros(1,dtype=np.int64),np.cumsum(mask,dtype=np.int64)));supp=[collections.defaultdict(dict) for _ in gaps];stats=collections.Counter();hist=collections.Counter();pairs={}
 with pysam.AlignmentFile(str(BAM),'rb',threads=1) as bam:
  for r in bam.fetch(n):
   stats['all_records']+=1
   if stats['all_records']%100000==0:(T/(n+'.progress.json')).write_text(json.dumps({'scaffold':n,'records_scanned':stats['all_records'],'elapsed_seconds':time.time()-t0}))
   if r.flag&(4|256|512|1024):continue
   if r.mapping_quality==255:stats['unavailable_MAPQ255']+=1;continue
   if r.reference_end is None:continue
   stats['primary_or_supplementary_records']+=1;hist[r.mapping_quality]+=1
   own=segment(n,r.reference_start,'-' if r.is_reverse else '+',r.cigarstring,r.mapping_quality)
   segs=[own];seen={(n,own['start'],own['strand'],own['cigar'])}
   if r.has_tag('SA'):
    stats['records_with_SA']+=1
    for entry in r.get_tag('SA').strip(';').split(';'):
     f=entry.split(',')
     if len(f)<6:stats['invalid_SA_entries']+=1;continue
     if f[0]!=n:continue
     if int(f[4])==255:stats['unavailable_SA_MAPQ255']+=1;continue
     z=segment(f[0],int(f[1])-1,f[2],f[3],int(f[4]))
     if z['qlen']!=own['qlen']:stats['SA_full_query_length_mismatch']+=1;continue
     k=(z['scaffold'],z['start'],z['strand'],z['cigar'])
     if k not in seen:segs.append(z);seen.add(k)
   candidate=set()
   for z in segs:candidate.update(range(bisect.bisect_left(starts,z['start']-2000),bisect.bisect_right(starts,z['end']+2000)))
   for j in candidate:
    a,b=gaps[j];left=max(0,a-2000);right=min(L,b+2000);d=supp[j];al=amount(own['blocks'],left,a);ar=amount(own['blocks'],b,right);name=r.query_name;q=own['mapq']
    if al>=1000:put(d,'left_anchor',name,q)
    if ar>=1000:put(d,'right_anchor',name,q)
    if al>=1000 and ar>=1000:
     put(d,'continuous_bridge',name,q);put(d,'continuous_or_collinear',name,q)
     if amount(own['blocks'],left,a,pref)>=200 and amount(own['blocks'],b,right,pref)>=200:put(d,'nonrepeat_continuous_bridge',name,q);put(d,'nonrepeat_continuous_or_collinear',name,q)
    lefts=[];rights=[]
    for z in segs:
     zl=amount(z['blocks'],left,a);zr=amount(z['blocks'],b,right)
     if zl>=1000 and zr<1000 and a-2000<=z['end']<=b+2000:lefts.append(z)
     if zr>=1000 and zl<1000 and a-2000<=z['start']<=b+2000:rights.append(z)
    for l in lefts:
     for t in rights:
      if l is t or l['strand']!=t['strand'] or l['qlen']!=t['qlen']:continue
      if t['qs']<l['qs'] or t['qe']<=l['qe']:continue
      qgap=t['qs']-l['qe']
      if qgap< -200:continue
      q=min(l['mapq'],t['mapq']);nr=amount(l['blocks'],left,a,pref)>=200 and amount(t['blocks'],b,right,pref)>=200
      put(d,'collinear_SA_link',name,q);put(d,'continuous_or_collinear',name,q)
      if nr:put(d,'nonrepeat_collinear_SA_link',name,q);put(d,'nonrepeat_continuous_or_collinear',name,q)
      key=(j,name)
      z=dict(scaffold=n,gap_start=a,read_name=name,minimum_MAPQ=q,query_gap=qgap,nonrepeat_anchors=int(nr),left_ref_start=l['start'],left_ref_end=l['end'],right_ref_start=t['start'],right_ref_end=t['end'],strand=l['strand'],full_query_length=l['qlen'],left_query_start=l['qs'],left_query_end=l['qe'],right_query_start=t['qs'],right_query_end=t['qe'])
      if key not in pairs or pairs[key]['minimum_MAPQ']<q:pairs[key]=z
 rows=[]
 for j,(a,b) in enumerate(gaps):
  for q in Q:
   d=dict(scaffold=n,gap_start=a,gap_end=b,MAPQ=q,left_flank_nonrepeat_bp=int(pref[a]-pref[max(0,a-2000)]),right_flank_nonrepeat_bp=int(pref[min(L,b+2000)]-pref[b]))
   for k in METRICS:d[k]=sum(v>=q for v in supp[j][k].values())
   rows.append(d)
 with gzip.open(T/(n+'.split_links.tsv.gz'),'wt') as f:
  fields=['scaffold','gap_start','read_name','minimum_MAPQ','query_gap','nonrepeat_anchors','left_ref_start','left_ref_end','right_ref_start','right_ref_end','strand','full_query_length','left_query_start','left_query_end','right_query_start','right_query_end']
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(pairs.values())
 info={'scaffold':n,'rows':rows,'stats':dict(stats),'MAPQ_histogram':dict(hist),'elapsed_seconds':time.time()-t0}
 temp=dest.with_suffix('.tmp');temp.write_text(json.dumps(info));temp.replace(dest)
 (T/(n+'.progress.json')).write_text(json.dumps({'scaffold':n,'records_scanned':stats['all_records'],'complete':True,'elapsed_seconds':time.time()-t0}))
 print('long_complete',n,dict(stats),round(time.time()-t0,1),flush=True);return info

def main():
 t0=time.time();targets=[x['scaffold'] for x in read(BASE/'grs_structure_repeat_summary.tsv')]
 manifest={'status':'running','thresholds':Q,'BAM':str(BAM),'workers':8,'start_time':time.strftime('%Y-%m-%dT%H:%M:%S%z')};(O/'long.started.json').write_text(json.dumps(manifest,indent=2))
 with mp.Pool(8) as pool:results=list(pool.imap(run,targets))
 rows=[z for d in results for z in d['rows']];write(O/'long_gradient_joins.tsv',rows)
 histrows=[{'scaffold':d['scaffold'],'MAPQ':int(q),'primary_or_supplementary_alignment_records':v} for d in results for q,v in sorted(d['MAPQ_histogram'].items(),key=lambda kv:int(kv[0]))];write(O/'long_alignment_MAPQ_histogram.tsv',histrows)

if __name__=='__main__':
 T.mkdir(exist_ok=False)
 main()
