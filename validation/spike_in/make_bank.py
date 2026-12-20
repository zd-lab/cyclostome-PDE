from core import *
mode="low";tissue=sys.argv[1];offset={"muscle":1,"liver":2}[tissue]
rng=np.random.RandomState(2452210+offset)
F=[gzip.open(I/f"{tissue}_R{j}.fq.gz","rb") for j in (1,2)]
quals=[]
for pair in range(2048):
    ab=[]
    for h in F:
        a=[h.readline().strip() for _ in range(4)];assert 0<len(a[1])==len(a[3])
        ab.append(np.frombuffer(a[3],dtype="u1"))
    quals.append(ab)
lengths=np.array([[len(a),len(b)] for a,b in quals],dtype=np.int32);R=int(lengths.max())
qual=np.full((len(quals),2,R),33,dtype=np.uint8)
for i,pair in enumerate(quals):
    for j,v in enumerate(pair):qual[i,j,:len(v)]=v
meanbases=float(lengths.sum(axis=1).mean());[f.close() for f in F]
inserts=np.load(str(W/("insert_"+tissue+".npy")));how="36 SRC reference windows"
assert len(inserts)>500
lookup=np.full(256,4,dtype=np.uint8)
for j,ch in enumerate(b"ACGT"):lookup[ch]=j
chars=np.frombuffer(b"ACGTN",dtype=np.uint8);comp=np.array([3,2,1,0,4],dtype=np.uint8)
idx=np.arange(R)[None,:];errp=np.power(10.,-np.arange(94)/10.)
runs=[]; out=[open(str(W/("%s_%s_R%d.fq"%(mode,tissue,j))),"wb") for j in [1,2]]
expect={};bank_depth=330
def make(tag,seq,L,padding):
    source=lookup[np.frombuffer(seq.encode(),dtype=np.uint8)]
    n=int(round(L*bank_depth/meanbases))
    inds=inserts[(inserts<=L)&(inserts>=R)]
    assert len(inds)>0
    geom=np.empty(n,dtype=np.int16)
    for beg in range(0,n,1500):
        m=min(1500,n-beg);tl=rng.choice(inds,m)
        st=np.floor(rng.rand(m)*(L-tl+1)).astype(int)
        start=st+padding;pend=start+tl-R
        a=source[start[:,None]+idx];b=comp[source[pend[:,None]+idx][:,::-1]]
        flip=rng.rand(m)<.5
        qi=rng.randint(0,len(qual),size=m);qlens=lengths[qi]
        lf=np.where(flip,qlens[:,1],qlens[:,0]);lr=np.where(flip,qlens[:,0],qlens[:,1]);true=lambda x,n:np.maximum(0,np.minimum(x+n,L)-np.maximum(x,0))
        geom[beg:beg+m]=true(st,lf)+true(st+tl-lr,lr)
        tmp=a[flip].copy();a[flip]=b[flip];b[flip]=tmp
        sampleq=qual[qi]
        keys=[("@"+tag+"."+str(i)+"\n").encode() for i in range(beg,beg+m)]
        for j,seqs in enumerate([a,b]):
            qq=sampleq[:,j,:]
            bad=(rng.rand(m,R)<errp[qq-33])&(seqs<4)
            seqs[bad]=(seqs[bad]+rng.randint(1,4,size=int(bad.sum())))%4
            data=chars[seqs]
            out[j].writelines(keys[k]+data[k,:qlens[k,j]].tobytes()+b"\n+\n"+qq[k,:qlens[k,j]].tobytes()+b"\n" for k in range(m))
    expect[tag]=geom
    return n
targets=load(O/"target_regions.tsv");controls=[t for t in targets if t["kind"]=="normalizer"]
if mode=="low":
    for t in targets:
        if t["kind"]!="calibration":continue
        cen=(int(t["start"])+int(t["end"]))//2
        for L in (500,2000,5000,10000,20000):
            seq=fasta(t["chrom"],cen-L//2,cen+L//2);tag="L."+t["key"]+"."+str(L)
            make(tag,seq,L,0)
for fh in out:fh.close()
np.savez_compressed(str(W/(mode+"_"+tissue+"_geometry.npz")),**expect)
savej(O/(mode+"_"+tissue+"_library.json"),dict(seed=2452210+offset,insert_source=how,insert_median=float(np.median(inserts)),insert_quantiles=[float(x) for x in np.percentile(inserts,[5,95])],quality_pairs=len(qual),read_length_range=[int(lengths.min()),R],mean_pair_bases=meanbases,input_templates=sum(map(len,expect.values())),bank_depth=bank_depth if mode=="low" else None))
print("generated",mode,tissue,sum(map(len,expect.values())),flush=True)
