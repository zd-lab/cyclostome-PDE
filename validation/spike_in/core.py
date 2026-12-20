from pathlib import Path
import bisect, csv, gzip, json, os, random, re, subprocess as sp, sys
from collections import defaultdict
import numpy as np
ROOT=Path(os.environ['SPIKE_ROOT']).resolve()
I=ROOT/'inputs';O=ROOT/'outputs';W=ROOT/'work'
REF=I/'testis.fa';LOW=I/'muscle_liver';TESTIS_MUSCLE=I/'testis_muscle'
W.mkdir(parents=True,exist_ok=True);O.mkdir(parents=True,exist_ok=True)
FAI={a[0]:tuple(map(int,a[1:])) for a in (l.split() for l in open(str(REF)+".fai"))}
def fasta(ch,lo,hi):
    size,offset,width,line=FAI[ch]
    assert 0<=lo<hi<=size
    with open(str(REF),"rb") as f:
        f.seek(offset+lo//width*line+lo%width)
        n=hi-lo
        return f.read(n+(n//width+2)*(line-width)).replace(b"\n",b"").replace(b"\r",b"")[:n].decode("ascii").upper()
def dump(name,rows,fields=None):
    rows=list(rows)
    if not fields: fields=list(rows[0])
    with open(str(O/name),"w") as w:
        cw=csv.DictWriter(w,fieldnames=fields,delimiter="\t",lineterminator="\n");cw.writeheader();cw.writerows(rows)
def load(path):
    with open(str(path)) as f:return list(csv.DictReader(f,delimiter="\t"))
def savej(path,value):
    with open(str(path),"w") as f:json.dump(value,f,ensure_ascii=False,indent=2)
def parts(path):
    with open(str(path)) as f:
        next(f)
        for row in f:
            c,n,b,l,s=row.split()
            yield c,int(b),int(b)+int(l),float(s),int(n)
def single(path,pat):
    a=list(path.glob(pat));assert len(a)==1,(pat,len(a));return a[0]
