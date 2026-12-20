from pathlib import Path
import re,json,collections,itertools,hashlib,sys
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
d=root/'data'; r=root/'results'; r.mkdir(exist_ok=True)
sets=json.loads((d/'sets.json').read_text(encoding='utf8'))
samples=pd.read_table(d/'samples.tsv')
evtypes=['SE','A5SS','A3SS','MXE','RI']
species=['Ebu','Lmo']; tissues=['Testis','Ovary']
def ids(sp,t):return sorted(samples.loc[(samples.sp==sp)&(samples.tissue==t),'id'])
