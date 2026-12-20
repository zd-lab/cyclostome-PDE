from core import *
from array import array
t=sys.argv[1]
ge=np.load(W/("low_"+t+"_geometry.npz"))
events={k:array("i") for k in ge.files};ids={"Ebu_jing_chr_"+str(j):j for j in range(19,27)}
ops=re.compile(br"(\d+)([MIDNSHP=X])")
for line in sys.stdin.buffer:
    if line.startswith(b"@"):continue
    row=line.split(b"\t",11)
    flag=int(row[1]);q=int(row[4]);ch=ids.get(row[2].decode())
    if flag&2308 or q<5 or ch is None:continue
    tag,ii=row[0].decode().rsplit(".",1);i=int(ii);pos=int(row[3])-1;ev=events[tag]
    for nn,o in ops.findall(row[5]):
        n=int(nn)
        if o in (b"M",b"=",b"X"):
            ev.extend([i,ch,pos,pos+n,q]);pos+=n
        elif o in (b"D",b"N"):pos+=n
np.savez_compressed(W/("low_"+t+"_allgrs.npz"),**{k:np.frombuffer(v,dtype=np.int32).reshape(-1,5) for k,v in events.items()})
print("Mapped blocks for",t,flush=True)
