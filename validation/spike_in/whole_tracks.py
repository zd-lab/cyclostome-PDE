from core import *
tr=LOW/"sample1_sample2.unionbedcv"
def order(c):
    p=c.rsplit(b"_",1)
    return (0 if p[0].endswith(b"chr") else 1,int(p[1]))
n=os.stat(str(tr)).st_size
arrays={}
with open(str(tr),"rb") as f:
    for j in range(19,27):
        ch="Ebu_jing_chr_"+str(j);L=FAI[ch][0];key=(0,j);lo=0;hi=n
        while hi-lo>65536:
            mid=(lo+hi)//2;f.seek(mid);f.readline();line=f.readline()
            if order(line.split(b"\t",1)[0])<key:lo=mid
            else:hi=mid
        f.seek(max(0,lo-65536));f.readline()
        arr=np.zeros((2,L),dtype=np.int32);prev=0;found=0
        while True:
            l=f.readline()
            if not l:break
            f0,s,e,a,b=l.split();ok=order(f0)
            if ok<key:continue
            if ok>key:break
            s=int(s);e=int(e);assert s==prev and e>s and e<=L,(ch,s,prev);prev=e;found+=1
            arr[0,s:e]=int(a);arr[1,s:e]=int(b)
        assert prev==L,(ch,prev,L)
        arrays[ch]=arr;print(ch,"bp",L,"raw runs",found,flush=True)
np.savez_compressed(str(W/"whole_grs_archive.npz"),**arrays)
