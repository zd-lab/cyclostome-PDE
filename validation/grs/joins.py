from pathlib import Path
from collections import Counter,defaultdict
from bisect import bisect_right
import sys,csv,numpy as np,json,gzip
base,cache,longs,here=map(Path,sys.argv[1:])
here.mkdir(parents=True,exist_ok=True)
thresholds=[1,5,10,15,20,25,30]
def tsv(name,rows):
    with (here/name).open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
groups=defaultdict(list)
for r in csv.DictReader((base/'grs_components.tsv').open(encoding='utf-8-sig'),delimiter='\t'):
    for k in ['start','end','length']:r[k]=int(r[k])
    groups[r['scaffold']].append(r)
for v in groups.values():v.sort(key=lambda r:r['start'])
labels={key:'Scaf'+key.rsplit('_',1)[-1] for key in groups}
back={s:k for k,s in labels.items()}
st={k:[c['start'] for c in v] for k,v in groups.items()}
en={k:[c['end'] for c in v] for k,v in groups.items()}
assert len(st)==8 and sum(map(len,st.values()))==198
rep=json.load(gzip.open(base/'grs_repeat_union.json.gz','rt'))
masks={}
mats={}
for ref,sc in labels.items():
    mask=np.zeros(en[ref][-1],dtype=np.bool_)
    for a,b in rep[ref]:mask[a:b]=1
    masks[ref]=mask
    size=(len(mask)+9999)//10000
    mats[ref]=np.zeros((size,size),dtype=int)
hist=Counter();local=Counter();nr=Counter();nrl=Counter()
nobs=0;nq=0
paths=sorted((cache).glob('same_scaffold_*.tsv.gz'))
assert paths
for path in paths:
    with gzip.open(path,'rt') as f:
        for lineno,line in enumerate(f,1):
            nobs+=1
            ref,x,y,raw=line.split()
            x,y=sorted((int(x),int(y)))
            q=int(raw)
            if q<1:continue
            nq+=1
            assert q<255 and y-x>=1000
            a,b=bisect_right(st[ref],x)-1,bisect_right(st[ref],y)-1
            assert 0<=a<=b and st[ref][a]+150<=x<en[ref][a]-150 and st[ref][b]+150<=y<en[ref][b]-150
            mats[ref][x//10000,y//10000]+=1
            if a==b:continue
            hist[ref,a,b,q]+=1
            if b==a+1:
                inside=(x>=en[ref][a]-25000 and y<st[ref][b]+25000)
                outside=not (masks[ref][x] or masks[ref][y])
                local[ref,a,b,q]+=int(inside)
                nr[ref,a,b,q]+=int(outside)
                nrl[ref,a,b,q]+=int(outside and inside)

for ref,M in mats.items():
    np.savetxt(here/(labels[ref]+'_matrix.tsv'),M+np.triu(M,1).T,fmt='%d',delimiter='\t')
totals={(ref,q):np.zeros((len(g),len(g)),dtype=int) for ref,g in groups.items() for q in thresholds}
for (ref,i,j,Q),cnt in hist.items():
    for q in thresholds:
        if q<=Q:totals[ref,q][i,j]+=cnt

rows=[]
for r in csv.DictReader(longs.open(),delimiter='\t'):
    ref=r['scaffold'];k=en[ref].index(int(r['gap_start']))+1;q=int(r['MAPQ'])
    if q not in thresholds:continue
    M=totals[ref,q]
    def cum(counter):return sum(counter.get((ref,k-1,k,threshold),0) for threshold in range(q,255))
    rows.append(dict(scaffold=ref,join_no=k,min_MAPQ=q,long_reads=int(r['continuous_or_collinear']),
        local=cum(local),direct=int(M[k-1,k]),across=int(M[:k,k:].sum()),
        nonrepeat_direct=cum(nr),nonrepeat_local=cum(nrl)))
assert len(rows)==len({(r['scaffold'],r['join_no'],r['min_MAPQ']) for r in rows})==190*len(thresholds)
tsv('joins.tsv',rows)
summary=[]
for q in thresholds:
    subset=[r for r in rows if r['min_MAPQ']==q]
    summary.append(dict(min_MAPQ=q,joins=len(subset),**{key:sum(r[key]>0 for r in subset)
        for key in ['long_reads','local','direct','across','nonrepeat_direct','nonrepeat_local']}))
tsv('join_summary.tsv',summary)
print(summary[0])
