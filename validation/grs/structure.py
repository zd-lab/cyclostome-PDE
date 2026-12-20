import os,re,json,gzip,csv,time,hashlib,subprocess,collections,bisect,sys
from pathlib import Path
import numpy as np,pysam
A=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(parents=True,exist_ok=True);I=O
REF=A/'Ebu.jing.genome.final.fa';PRE=A/'genome.fa'
TARGET=['Ebu_jing_chr_'+str(i) for i in range(19,27)];SRC=['Ebu_jing_chr_'+str(i) for i in range(1,19)]
W=10000

def tsv(name,rows,fields):
    with open(O/name,'w') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
def merge(v):
    out=[]
    for a,b in sorted(v):
        if out and a<=out[-1][1]:out[-1][1]=max(out[-1][1],b)
        else:out.append([a,b])
    return out
def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def hashfa(f,n):
    h=hashlib.sha256()
    for a in range(0,f.get_reference_length(n),1000000):h.update(f.fetch(n,a,min(a+1000000,f.get_reference_length(n))).upper().encode())
    return h.hexdigest()
fa=pysam.FastaFile(str(REF));lens=dict(zip(fa.references,fa.lengths))
for file,idx in [(PRE,I/'prescaffold.fai'),(A/'genome.FINAL.fasta',I/'historical.fai')]:
    if not idx.exists():subprocess.run(['samtools','faidx','--fai-idx',str(idx),str(file)],check=True)
pre=pysam.FastaFile(str(PRE),filepath_index=str(I/'prescaffold.fai'))
hist=pysam.FastaFile(str(A/'genome.FINAL.fasta'),filepath_index=str(I/'historical.fai'))
headers={};groups=[];families=collections.defaultdict(list)
for ln in open(A/'genome.FINAL.assembly'):
    if ln.startswith('>'):
        x=ln.split();n=int(x[1]);name=x[0][1:];size=int(x[2]);headers[n]={'name':name,'length':size}
        if name.startswith('hic_gap_'):continue
        base=name.split(':::')[0];m=re.search(r':::fragment_(\d+)',name);families[base].append((int(m.group(1)) if m else 0,n))
    elif ln.strip():groups.append(list(map(int,ln.split())))
for base,items in families.items():
    pos=0
    for k,n in sorted(items):headers[n].update(source=base,source_start=pos,source_end=pos+headers[n]['length']);pos+=headers[n]['length']
    if pre.get_reference_length(base)!=pos:raise RuntimeError('Fragment lengths do not reconstruct original contig '+base)
validated={};manifest=[];components=[];gaps=[];summary=[];lift=collections.defaultdict(list)
for gi,g in enumerate(groups,1):
    dest='Ebu_jing_chr_'+str(gi) if gi<=18 else ('Ebu_jing_chr_'+str(gi-1) if 20<=gi<=27 else 'historical_scaffold_'+str(gi))
    cl='SRC' if gi<=18 else ('GRS' if 20<=gi<=27 else 'other')
    pos=0;recon=[];pieces=[];gg=[]
    for part,sid in enumerate(g,1):
        d=headers[abs(sid)];end=pos+d['length'];strand='+' if sid>0 else '-'
        if d['name'].startswith('hic_gap_'):
            if cl=='GRS':
                recon.append('N'*d['length']);gg.append(dict(scaffold=dest,start=pos,end=end,length=end-pos,part=part));manifest.append([dest,pos+1,end,part,'N',d['length'],'scaffold','yes','proximity_ligation'])
        else:
            z=dict(scaffold=dest,start=pos,end=end,part=part,component_id=abs(sid),component=d['name'],source=d['source'],source_start=d['source_start'],source_end=d['source_end'],strand=strand,length=d['length'],group=cl)
            lift[d['source']].append(z)
            if cl=='GRS':
                s=pre.fetch(d['source'],d['source_start'],d['source_end']).upper();recon.append(s if strand=='+' else rc(s));pieces.append(z);manifest.append([dest,pos+1,end,part,'W',d['source'],d['source_start']+1,d['source_end'],strand])
        pos=end
    if cl in ['SRC','GRS']:
        original='HiC_scaffold_'+str(gi)
        if pos!=lens[dest] or pos!=hist.get_reference_length(original):raise RuntimeError('Historical and final scaffold length mismatch '+dest)
        if hashfa(fa,dest)!=hashfa(hist,original):raise RuntimeError('Historical and final sequence mismatch '+dest)
        validated[dest]={'historical':original,'sha256':hashfa(fa,dest)}
    if cl=='GRS':
        s=''.join(recon);actual=fa.fetch(dest).upper()
        if s!=actual:raise RuntimeError('Reconstructed component sequence differs from final FASTA '+dest)
        components.extend(pieces);gaps.extend(gg)
        lengths=sorted([p['length'] for p in pieces],reverse=True);cs=np.cumsum(lengths);n50=lengths[np.searchsorted(cs,sum(lengths)*.5)]
        summary.append(dict(scaffold=dest,length=len(s),non_N=len(s)-s.count('N'),N_bp=s.count('N'),N_runs=len(list(re.finditer('N+',s))),placed_components=len(pieces),source_contigs=len(set(p['source'] for p in pieces)),join_gaps=len(gg),gap_bp=sum(g['length'] for g in gg),component_N50=int(n50),largest_component=max(lengths),sequence_reconstruction='exact_match'))
    if gi%1000==0:print('assembly_groups',gi,flush=True)
with open(O/'grs.reconstructed.agp','w') as f:
    f.write('##agp-version 2.1\n# Reconstructed from genome.FINAL.assembly and sequence-validated against Ebu.jing.genome.final.fa.\n# Gap lengths preserve fixed N placeholders; they do not estimate physical gap sizes.\n# proximity_ligation records assembly provenance, not independent validation of each join.\n')
    for r in manifest:f.write('\t'.join(map(str,r))+'\n')
with gzip.open(O/'original_to_historical_components.json.gz','wt') as f:json.dump(dict(lift),f)
(O/'reference_version_validation.json').write_text(json.dumps(validated,indent=2))
tsv('grs_components.tsv',components,list(components[0]));tsv('grs_gaps.tsv',gaps,list(gaps[0]))
print('component_sequences_validated',len(TARGET),flush=True)
# Repeat union counts; overlapping RepeatMasker hits are counted only once.
intervals=collections.defaultdict(list);classes=collections.defaultdict(lambda:collections.Counter());parsed=0
repeat=A/'Ebu.jing.genome.final.fas.out'
for line in open(repeat):
    x=line.split()
    if len(x)<14 or not x[0].isdigit():continue
    n=x[4]
    if n not in TARGET and n not in SRC:continue
    a,b=int(x[5])-1,int(x[6]);intervals[n].append((a,b));parsed+=1
    if n in TARGET:classes[n][x[10]]+=1
counts={};unions={}
for n in SRC+TARGET:
    merged=merge(intervals.pop(n,[]));v=np.zeros((lens[n]+W-1)//W,dtype=np.int64)
    for a,b in merged:
        for j in range(a//W,(b-1)//W+1):v[j]+=min(b,(j+1)*W)-max(a,j*W)
    counts[n]=v
    if n in TARGET:unions[n]=merged
with gzip.open(O/'grs_repeat_union.json.gz','wt') as f:json.dump(unions,f)
winrows=[];tracts=[];telos=[]
rotations=sorted(set(s[i:]+s[:i] for s in ['TTAGGG','CCCTAA'] for i in range(6)))
patterns=[re.compile('(?:'+p+'){5,}') for p in rotations]
for row in summary:
    n=row['scaffold'];s=fa.fetch(n).upper();mask=np.zeros(len(s),dtype=np.bool_)
    for a,b in unions[n]:mask[a:b]=True
    row['repeat_union_bp']=int(mask.sum());row['repeat_fraction_length']=float(mask.mean());row['repeat_fraction_non_N']=float(mask.sum()/row['non_N'])
    raw=[]
    for pat in patterns:raw.extend((m.start(),m.end()) for m in pat.finditer(s))
    tr=merge(raw)
    row['canonical_tract_count']=len(tr);row['canonical_tract_bp']=sum(b-a for a,b in tr);row['nearest_canonical_tract_left_distance_bp']=min([a for a,b in tr]) if tr else 'NA';row['nearest_canonical_tract_right_distance_bp']=min([len(s)-b for a,b in tr]) if tr else 'NA'
    for a,b in tr:tracts.append(dict(scaffold=n,start=a,end=b,length=b-a,distance_to_nearest_end=min(a,len(s)-b),terminal_10kb=min(a,len(s)-b)<10000))
    for end,seq in [('left',s[:10000]),('right',s[-10000:])]:
        best=max([m.end()-m.start() for pat in patterns for m in pat.finditer(seq)]+[0]);telos.append(dict(scaffold=n,end=end,window_bp=len(seq),longest_exact_canonical_tract_bp=best))
        row[end+'_terminal_max_tract_bp']=best
    for a in range(0,len(s),W):
        b=min(a+W,len(s));z=s[a:b];non=len(z)-z.count('N');winrows.append(dict(scaffold=n,start=a,end=b,non_N_bp=non,repeat_bp=int(mask[a:b].sum()),GC_fraction_non_N=(z.count('G')+z.count('C'))/non if non else 'NA',DpnII_sites=len(list(re.finditer('GATC',z)))))
# Canonical motif scanning in SRC ends provides reference context, not a completeness certificate.
for n in SRC:
    L=lens[n]
    for end,a,b in [('left',0,min(10000,L)),('right',max(0,L-10000),L)]:
        seq=fa.fetch(n,a,b).upper();best=max([m.end()-m.start() for pat in patterns for m in pat.finditer(seq)]+[0]);telos.append(dict(scaffold=n,end=end,window_bp=len(seq),longest_exact_canonical_tract_bp=best))
tsv('grs_structure_repeat_summary.tsv',summary,list(summary[0]))
tsv('canonical_telomere_end_windows.tsv',telos,list(telos[0]))
tsv('grs_windows_10kb.tsv',winrows,list(winrows[0]))
tsv('canonical_telomere_tracts.tsv',tracts,['scaffold','start','end','length','distance_to_nearest_end','terminal_10kb'])
