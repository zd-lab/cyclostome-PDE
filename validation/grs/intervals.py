from pathlib import Path
from openpyxl import load_workbook
import csv,json,re,collections
import sys
O=Path(sys.argv[2]);w=load_workbook(sys.argv[1],read_only=True,data_only=True)
rows=[];lengths={}
for z in w['Sheet1'].iter_rows(min_row=3,values_only=True):
 source,L,a,b,span,score=z[:6]
 if source is None:continue
 n=re.sub(r'Ebu_testis_(chr|scaffold)(\d+)$',r'Ebu_jing_\1_\2',source);L=int(L);a=int(a);b=int(b)
 if not 0<=a<=b<=L or b-a!=int(span):raise RuntimeError('Invalid published interval '+source)
 lengths[n]=L
 if float(score)<=2:continue
 m=re.fullmatch(r'Ebu_jing_chr_(\d+)',n);group='GRS19_26' if m and 19<=int(m.group(1))<=26 else 'other_anchored_SRC_labels' if m and int(m.group(1))<=18 else 'unplaced'
 rows.append(dict(scaffold=n,start=a,end=b,length=b-a,score=float(score),location_class=group,source_sheet='Table S10 Sheet1',coordinate_convention='0-based half-open as supplied interval endpoints'))
w.close()
def write(name,rows):
 with open(O/name,'w',encoding='utf-8',newline='') as out:
  writer=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
write('published_germline_intervals_S10.tsv',rows)
by=collections.defaultdict(list)
for z in rows:by[z['scaffold']].append(z)
overlap=0
for n,v in by.items():
 previous=-1
 for z in sorted(v,key=lambda z:z['start']):
  if z['start']<previous:overlap+=1
  previous=max(previous,z['end'])
if overlap:raise RuntimeError('Overlapping published intervals require union calculation')
sums=[]
for group in sorted(set(z['location_class'] for z in rows)):
 v=[z for z in rows if z['location_class']==group];sums.append(dict(location_class=group,segments=len(v),scaffolds=len(set(z['scaffold'] for z in v)),called_span_bp=sum(z['length'] for z in v)))
write('published_germline_intervals_by_class.tsv',sums)
gaps=list(csv.DictReader(open(O/'grs_gaps.tsv',encoding='utf-8'),delimiter='\t'));grs=[]
for n in ['Ebu_jing_chr_'+str(i) for i in range(19,27)]:
 v=by[n];span=sum(z['length'] for z in v);gap=sum(max(0,min(z['end'],int(g['end']))-max(z['start'],int(g['start']))) for z in v for g in gaps if g['scaffold']==n)
 grs.append(dict(scaffold=n,scaffold_span_bp=lengths[n],called_span_bp=span,called_span_fraction=span/lengths[n],called_span_overlapping_join_N_placeholders_bp=gap))
write('published_GRS_intervals_and_gap_placeholders.tsv',grs)
summary={'published_score_cutoff':'>2','total_called_span_bp':sum(z['length'] for z in rows),'by_location_class':sums,'GRS_called_span_bp':sum(z['called_span_bp'] for z in grs),'GRS_total_span_bp':sum(z['scaffold_span_bp'] for z in grs),'GRS_called_span_fraction':sum(z['called_span_bp'] for z in grs)/sum(z['scaffold_span_bp'] for z in grs),'GRS_called_span_overlapping_join_N_placeholders_bp':sum(z['called_span_overlapping_join_N_placeholders_bp'] for z in grs),'warning':'Published interval spans are not independent evidence for assembly joins or biological bases in N placeholders. The raw DNAcopy start/end marker positions and published full interval endpoints use different conventions; do not substitute their direct span sums.'}
(O/'published_S10_reconciliation.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(summary,ensure_ascii=False))
