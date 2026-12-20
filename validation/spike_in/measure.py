from core import *
from itertools import islice
from collections import Counter
tissue=sys.argv[1]
ts=load(O/"initial_regions.tsv")
by=defaultdict(list); seqs={}; events={}; names={}; sizes={}; props=defaultdict(list)
for x in ts:
    x["start"]=int(x["start"]);x["end"]=int(x["end"])
    k=x["key"];n=x["end"]-x["start"];sizes[k]=n
    events[k]=np.zeros((2,n+1),dtype=np.int32);names[k]=[set(),set()]
    by[x["chrom"]].append(x)
for c in by:by[c].sort(key=lambda t:t["start"])
ends={c:[x["end"] for x in a] for c,a in by.items()}
cigar=re.compile(r"(\d+)([MIDNSHP=X])")
proc=sp.Popen(["samtools","view","-@","3","-F","2308","-q","5","-M","-L",str(W/"targets.bed"),str(I/(tissue+".bam"))],stdout=sp.PIPE)
insert=[]
rf=0
for line in proc.stdout:
    row=line.split(b"\t",11)
    nm,flag,ch,pos,q,cg,nch,pn,tlen=row[:9]
    ch=ch.decode();pos=int(pos)-1;flag=int(flag);q=int(q);tl=int(tlen);strict=q>=30 and (flag&1536)==0
    arr=by.get(ch)
    if not arr:continue
    ix=bisect.bisect_right(ends[ch],pos)
    if ix==len(arr):continue
    ops=cigar.findall(cg.decode())
    blocks=[];z=pos
    for length,op in ops:
        L=int(length)
        if op in "M=X":
            blocks.append((z,z+L));z+=L
        elif op in "DN":z+=L
    for target in arr[ix:]:
        lo=target["start"];hi=target["end"];k=target["key"]
        if lo>=z:break
        hits=0
        for a,b in blocks:
            a=max(a,lo);b=min(b,hi)
            if b<=a:continue
            i,j=a-lo,b-lo;ev=events[k]
            ev[0,i]+=1;ev[0,j]-=1
            if strict:ev[1,i]+=1;ev[1,j]-=1
            hits+=b-a
        if hits:
            if target["kind"]=="candidate" and (flag&2) and nch==b"=":
                names[k][0].add(nm)
                if strict:names[k][1].add(nm)
            if target["kind"]=="normalizer" and strict and (flag&2) and (flag&64) and 150<=abs(tl)<=1200:
                rf+=1
                if rf%29==0:insert.append(abs(tl))
assert proc.wait()==0
res=[];store={}
for x in ts:
    k=x["key"];a=np.cumsum(events[k][:,:-1],axis=1,dtype=np.int32);store[k]=a
    row=dict(key=k,kind=x["kind"],chrom=x["chrom"],start=x["start"],end=x["end"])
    for z,tag in [(0,"mq5"),(1,"mq30")]:
        aa=a[z];row[tag+"_mean"]=round(float(aa.mean()),5);row[tag+"_median"]=float(np.median(aa))
        row[tag+"_breadth1"]=round(float((aa>=1).mean()),6);row[tag+"_breadth10"]=round(float((aa>=10).mean()),6)
        row[tag+"_proper_templates"]=len(names[k][z]) if x["kind"]=="candidate" else ""
    res.append(row)
dump("depth_"+tissue+".tsv",res)
np.savez_compressed(str(W/("perbase_"+tissue+".npz")),**store)
assert len(insert)>500
rng=random.Random({"muscle":6601,"liver":6602,"testis":6603}[tissue])
sub=rng.sample(insert,min(len(insert),5000))
np.save(str(W/("insert_"+tissue+".npy")),np.array(sub,dtype=np.int16))
print(tissue,"regions",len(res),"sampled insert median",float(np.median(sub)),"normalizer median",np.median([x["mq5_mean"] for x in res if x["kind"]=="normalizer"]))
