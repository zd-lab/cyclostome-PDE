from pathlib import Path
import csv,math,sys,shutil,collections,hashlib,json
wd=Path(__file__).resolve().parent
d=wd/'data';run=wd/'run'
prev=wd/'run'
run=wd/'classification';run.mkdir(exist_ok=True)
def csvout(name,rows):
 with (run/name).open('w',encoding='utf-8-sig' if name.endswith('.csv') else 'utf8',newline='') as fh:
  w=csv.DictWriter(fh,fieldnames=list(rows[0]),delimiter=',' if name.endswith('.csv') else '\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
def classify(p,lf):
 if p=='NA' or lf=='NA':return 'NA'
 if float(p)>=.05 or abs(float(lf))<1:return 'not sig'
 return 'up' if float(lf)>=1 else 'down'
combined=[];summ=[];changes=[];cross=[]
for g in ['GSG','SRC']:
 for sp,table in [('Ebu','S27'),('Lmo','S28')]:
  key=sp+'_'+g
  if g=='GSG':
   with (d/(table+'.tsv')).open(encoding='utf8') as f:
    next(f);raw=list(csv.DictReader(f,delimiter='\t'))
   source='Table '+table
   clean=[]
   for row in raw:
    rd=dict(GeneID=row['Gene ID'],log2FoldChange=row['log2(fc)'],pvalue=row['PValue'],padj=row['FDR'])
    rd['State']=classify(rd['padj'],rd['log2FoldChange'])
    assert rd['State']=={'up':'up','down':'down','normal':'not sig'}[row['State']]
    clean.append(rd)
  else:
   source='DESeq2 1.50.2 '+key
   with (prev/(key+'.tsv')).open(encoding='utf8')as f:clean=list(csv.DictReader(f,delimiter='\t'))
  assert len({x['GeneID'] for x in clean})==len(clean)
  ar=[]
  for row in clean:
   val=row['padj'];p=row['pvalue'];lf=row['log2FoldChange'];old=classify(p,lf);new=classify(val,lf)
   assert new==row['State']
   if val!='NA':
    cap=float(val)<sys.float_info.min
    y=-math.log10(max(sys.float_info.min,float(val)))
    if 'Plot_Y'in row:assert math.isclose(float(row['Plot_Y']),y,abs_tol=1e-11)
    assert 0<=float(p)<=float(val)<=1
   else:y='NA';cap='NA'
   r=dict(Figure='5A' if g=='GSG' else 'S64',Set=key,Source=source,GeneID=row['GeneID'],log2FoldChange=lf,pvalue=p,padj=val,Nominal=old,State=new,Reason=row.get('Reason','tested'),Plot_Y=y,Display_capped=cap)
   ar.append(r)
   if val!='NA' and old!=new:changes.append(r)
   if val!='NA' and float(p)<.05<=float(val):cross.append(r)
  combined.extend(ar)
  csvout(key+'.tsv',ar)
  ev=[r for r in ar if r['State']!='NA']
  x=collections.Counter(r['Nominal'] for r in ev);y=collections.Counter(r['State'] for r in ev)
  assert sum(r['Nominal'] in ['up','down'] and r['State']=='NA' for r in ar)==0
  rec=dict(Set=key,Input=len(ar),Comparable=len(ev),NA=len(ar)-len(ev),P_up=x['up'],FDR_up=y['up'],Delta_up=y['up']-x['up'],P_down=x['down'],FDR_down=y['down'],Delta_down=y['down']-x['down'],P_not_sig=x['not sig'],FDR_not_sig=y['not sig'],FDR_up_pct=round(y['up']*100/len(ev),2),FDR_down_pct=round(y['down']*100/len(ev),2))
  summ.append(rec)
  print(rec)
assert len(changes)==9 and all(r['Figure']=='S64' for r in changes)
csvout('FDR_summary.csv',summ);csvout('FDR_all_genes.csv',combined)
csvout('FDR_changed_genes.csv',changes)
print('S27/S28 crossed only',[(x['GeneID'],x['log2FoldChange'])for x in cross if x['Figure']=='5A'])
print('Changed',[(x['Set'],x['GeneID']) for x in changes])
print('cap',sum(r['Display_capped']==True for r in combined))
