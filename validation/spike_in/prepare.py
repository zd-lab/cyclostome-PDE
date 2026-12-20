from core import *
rng=random.Random(245010)
ai=list(parts(single(LOW,"*.DNAcopyout.len")))
segs=list(parts(single(TESTIS_MUSCLE,"*.DNAcopyout.len")))
candidates=[dict(chrom=c,start=x,end=y,score=sc,key="candidate_"+str(i+1).zfill(2),kind="candidate") for i,(c,x,y,sc,n) in enumerate([a for a in ai if abs(a[3])>2])]
candby={x["chrom"]:x for x in candidates};assert len(candby)==len(candidates)==33
tmp=defaultdict(list)
for c,x,y,s,n in segs:
    if s>2:tmp[c].append((x,y))
sg={}
for c,intervals in tmp.items():
    merged=[]
    for x,y in sorted(intervals):
        if merged and x<=merged[-1][1]: merged[-1]=(merged[-1][0],max(merged[-1][1],y))
        else: merged.append((x,y))
    sg[c]=merged
targets=candidates[:]
for j in range(1,19):
    c="Ebu_jing_chr_"+str(j);L=FAI[c][0]
    for i,x in enumerate([L//4,3*L//4]):
        for delta in range(0,500000,20000):
            lo=x+delta;hi=lo+20000
            if any(a<hi and b>lo for a,b in sg.get(c,[])):continue
            if fasta(c,lo,hi).count("N")>100:continue
            targets.append(dict(chrom=c,start=lo,end=hi,key="SRC%02d_%s"%(j,i+1),kind="normalizer"));break
cal=[]
for j in range(19,27):
    c="Ebu_jing_chr_"+str(j);L=FAI[c][0]
    poss=[]
    for i in range(18000,L-18000,5000):
        x=i-5000;y=i+5000
        if any(a<=x and b>=y for a,b in sg.get(c,[])):
            if c in candby and candby[c]["start"]<i+15000 and candby[c]["end"]>i-15000:continue
            seq=fasta(c,i-15000,i+15000)
            if seq[10000:20000].count("N")>0:continue
            poss.append(i)
    rng.shuffle(poss)
    chosen=[]
    for i in poss:
        if all(abs(i-u)>35000 for u in chosen):
            chosen.append(i)
            cal.append(dict(chrom=c,start=i-15000,end=i+15000,key="G%02d_%02d"%(j,len(chosen)),kind="calibration"))
        if len(chosen)==6:break
targets+=cal
assert len(cal)>=12,len(cal)
dump("initial_regions.tsv",[{k:t[k] for k in ["key","kind","chrom","start","end"]} for t in targets])
with open(str(W/"targets.bed"),"w") as f:
    order={x:i for i,x in enumerate(FAI)}
    for t in sorted(targets,key=lambda a:(order[a["chrom"]],a["start"])):
        f.write("%s\t%d\t%d\n"%(t["chrom"],t["start"],t["end"]))
