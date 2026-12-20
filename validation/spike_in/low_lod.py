from core import *
from statistics import median
import math
batch=int(sys.argv[1]); assert 1<=batch<=6
dst=W/("b%02d"%batch);dst.mkdir(exist_ok=True)
tissues=("muscle","liver");dep={t:median(float(x["mq5_mean"]) for x in load(O/("depth_"+t+".tsv")) if x["kind"]=="normalizer") for t in tissues}
ac=dep["liver"]/dep["muscle"]
targets=[r for r in load(O/"target_regions.tsv") if r["kind"]=="calibration"]
sizes=(500,2000,5000,10000,20000);fractions=(.10,.25,.50,.75,1.00)
def chrom_no(ch):return int(ch.rsplit("_",1)[1])
ids={chrom_no(c):c for c in FAI if c.startswith("Ebu_jing_chr_") and chrom_no(c)>=19}
def native_tracks():
    raw=np.load(W/"whole_grs_archive.npz");out={}
    for j,c in ids.items():
        a=raw[c];x=np.r_[0,np.flatnonzero(np.any(a[:,1:]!=a[:,:-1],axis=0))+1,a.shape[1]]
        out[j]=(x,a[0,x[:-1]],a[1,x[:-1]])
    return out
tracks=native_tracks()
def overlay(track,events,side):
    x,m,l=track
    if not events:return track
    ev=np.concatenate(events);starts=ev[:,2];ends=ev[:,3]
    xx=np.unique(np.concatenate((x,starts,ends)))
    ix=np.searchsorted(x,xx[:-1],side="right")-1
    aa=m[ix].astype(np.int32);bb=l[ix].astype(np.int32)
    ds=np.bincount(np.searchsorted(xx,starts),minlength=len(xx))-np.bincount(np.searchsorted(xx,ends),minlength=len(xx))
    (aa if side=="muscle" else bb)[:] += np.cumsum(ds[:-1],dtype=np.int32)
    keep=np.r_[True,(aa[1:]!=aa[:-1])|(bb[1:]!=bb[:-1])]
    return np.r_[xx[:-1][keep],xx[-1]],aa[keep],bb[keep]
def windows(track):
    x,m,l=track;s=np.diff(x);y=((m>=47)|(l>=50))&(m<=426)&(l<=450)
    v=s*y;c=np.r_[0,np.cumsum(v,dtype=np.int64)];cm=np.r_[0,np.cumsum(v*m,dtype=np.int64)];cl=np.r_[0,np.cumsum(v*l,dtype=np.int64)]
    rows=[];i=0
    while i<len(s):
        j=min(len(s),int(np.searchsorted(c,c[i]+500)));n=int(c[j]-c[i]);span=int(x[j]-x[i])
        if n and span>=500:
            a=cm[j]-cm[i];b=cl[j]-cl[i]
            if a==0:a=min(b,50)
            if b==0:b=min(a,50)
            rows.append((int(x[i]),span,n,a/n,b/n,a/b))
        i=j
    return rows
def local_fraction(track,lo,hi):
    x,m,l=track
    b=max(0,np.searchsorted(x,lo,side="right")-1);e=np.searchsorted(x,hi,side="left")
    lengths=np.minimum(x[b+1:e+1],hi)-np.maximum(x[b:e],lo)
    ok=((m[b:e]>=47)|(l[b:e]>=50))&(m[b:e]<=426)&(l[b:e]<=450)
    return float(lengths[ok].sum())/(hi-lo)
native_windows={j:windows(tracks[j]) for j in ids}
# Preserve the rounding of the historical control track before renormalization.
control=[]
with single(LOW,"*.ratio_per_w_CC0_a47_A426_b50_B450_v500_l500").open() as f:
    next(f)
    for line in f:
        a=line.split()
        if a[0]=="Ebu_jing_chr_1" and 2000000<=int(a[1])<=6000000:
            score=float("%f"%math.log2(1.04*float(a[6])))+math.log2(ac/1.04)
            control.append([int(a[1]),score])
        if len(control)==3000:break
assert len(control)==3000
np.savetxt(dst/"cbs_noise.tsv",control,fmt=["%d","%.8f"],delimiter="\t")
truth=[];geom={};bank={};maps={}
for t in tissues:
    gm=np.load(W/("low_"+t+"_geometry.npz"));ev=np.load(W/("low_"+t+"_allgrs.npz"))
    for loc in targets:
        c=chrom_no(loc["chrom"]);center=(int(loc["start"])+int(loc["end"]))//2
        for L in sizes:
            tag=f"L.{loc['key']}.{L}";k=(t,loc["key"],L);ee=ev[tag];gg=gm[tag];lo=center-L//2;hi=lo+L
            e=ee[(ee[:,1]==c)&(ee[:,4]>=30)]
            mp=np.maximum(0,np.minimum(e[:,3],hi)-np.maximum(e[:,2],lo)).sum()/gg.sum()
            maps[k]=float(mp)
            if int(loc["key"][-2:])==batch:geom[k]=gg;bank[k]=ee
with (dst/"cbs_windows.tsv").open("w") as ft:
    ft.write("case\tch\tpos\tscore\n")
    scenarios=[("no_spike",0,0,0)]+[(t,L,f,r) for t in tissues for L in sizes for f in fractions for r in range(1,5)]
    for ci,(t,L,f,rep) in enumerate(scenarios):
        # Preserve the original IDs and RNG seeds while running full-depth trials only.
        if f!=1:continue
        tag=f"C{ci:03d}";events=defaultdict(list)
        if t!="no_spike":
            for loc in targets:
                if int(loc["key"][-2:])!=batch:continue
                c=chrom_no(loc["chrom"]);k=t,loc["key"],L;gg=geom[k];e=bank[k]
                pr=dep[t]*L*f/gg.sum();assert 0<pr<=1
                rng=np.random.RandomState(2450000+batch*20000+(0 if t=="muscle" else 7000)+sizes.index(L)*700+rep*70+c)
                sel=rng.rand(len(gg))<pr
                picked=e[sel[e[:,0]]]
                for kk in np.unique(picked[:,1]):events[int(kk)].append(picked[picked[:,1]==kk])
        ts={j:overlay(tracks[j],events[j],t) for j in ids}
        win={j:windows(ts[j]) if events[j] else native_windows[j] for j in ids}
        for j,rr in win.items():
            for pos,span,n,m,l,ratio in rr:ft.write(f"{tag}\t{ids[j]}\t{pos}\t{math.log2(ac*ratio):.8f}\n")
        for loc in targets:
            i=chrom_no(loc["chrom"]);cen=(int(loc["start"])+int(loc["end"]))//2
            for length in (sizes if t=="no_spike" else (L,)):
                lo=cen-length//2;hi=lo+length
                truth.append(dict(case=tag,tissue=t,rep=rep,fraction=f,length=length,chrom=loc["chrom"],locus=loc["key"],start=lo,end=hi,spiked=int(t!="no_spike" and int(loc["key"][-2:])==batch),valid=local_fraction(ts[i],lo,hi),map30=maps[("muscle" if t=="no_spike" else t,loc["key"],length)]))
        if ci%50==0:print(batch,ci,flush=True)
dump(dst/"truth.tsv",truth)
