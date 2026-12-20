import csv,sys,bisect,gzip,json
from pathlib import Path
O=Path(sys.argv[2])
def loadmap():
    raw=json.load(gzip.open(O/'original_to_final_components.json.gz','rt'));data={};starts={}
    for name,rows in raw.items():
        rows.sort(key=lambda x:x['source_start']);key=name.encode();data[key]=rows;starts[key]=[r['source_start'] for r in rows]
    return data,starts,{n for n,rows in data.items() if any(r['group']=='GRS' for r in rows)}
def mapped(name,pos,data,starts):
    rows=data.get(name)
    if not rows:return None
    j=bisect.bisect_right(starts[name],pos)-1
    if j<0:return None
    r=rows[j]
    if not r['source_start']<=pos<r['source_end']:return None
    # Juicer reports strand-adjusted contact positions, not uniformly leftmost SAM starts.
    # Exclude positions within150bp of either component boundary, regardless of strand.
    if pos-r['source_start']<150 or r['source_end']-1-pos<150:return None
    offset=pos-r['source_start'] if r['strand']=='+' else r['source_end']-1-pos
    return r['scaffold'],r['start']+offset,r['group']

data,starts,target_contigs=loadmap()
with open(sys.argv[1],'rb') as f,gzip.open(O/'same_scaffold_00.tsv.gz','xt') as out:
    for line in f:
        x=line.split(None,12)
        if len(x)<13 or x[1] not in target_contigs or x[5] not in target_contigs:continue
        qa,qb=int(x[8]),int(x[11])
        if not (0<=qa<255 and 0<=qb<255):continue
        p1,p2=int(x[2])-1,int(x[6])-1
        if x[1]==x[5] and (x[3]==x[7] or abs(p1-p2)<1000):continue
        a=mapped(x[1],p1,data,starts);b=mapped(x[5],p2,data,starts)
        if a is None or b is None or a[2]!='GRS' or a[0]!=b[0] or abs(a[1]-b[1])<1000:continue
        print(a[0],a[1],b[1],min(qa,qb),sep='\t',file=out)
