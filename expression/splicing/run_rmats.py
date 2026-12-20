from project import *
import l_project
import pysam,os,sys,time,subprocess,concurrent.futures as cf,traceback,resource
base=Path(__file__).resolve().parent
import argparse
cli=argparse.ArgumentParser(description='Run primary paired rMATS analysis for both species.')
cli.add_argument('rmats',type=Path,help='Path to rmats.py in the active Python environment')
args=cli.parse_args()
tool={'rmats.py':str(args.rmats.resolve(strict=True))}
work=base/'data/calls'
b=base/'data'
for n in ['ref','logs','tmp']:(work/n).mkdir(parents=True,exist_ok=True)
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',TMPDIR=str(work/'tmp'))
def log(*x):print(time.strftime('%F %T'),*x,flush=True)
def basis(sp):
 inp=b/('Ebu.braker.gtf' if sp=='Ebu' else 'Lmo.full.gtf')
 old=b/'rmats'/sp
 lengths=None
 samples=list(csv.DictReader((b/'samples.tsv').open(),delimiter='\t'))
 for t in ['Testis','Ovary']:
  loc=old/(t+'.txt')
  names=[s['id'] for s in samples if s['sp']==sp and s['tissue']==t]
  paths=[Path(u) for u in loc.read_text().strip().split(',')]
  assert [p.parent.name for p in paths]==sorted(names)
  for p in paths:
   assert p.is_absolute() and p.is_file()
   with pysam.AlignmentFile(str(p),'rb')as f:
    ht=dict(zip(f.references,f.lengths))
    if lengths is None:lengths=ht
    assert lengths==ht
 fmake=make if sp=='Ebu' else l_project.make
 fmake(sp,b/(sp+'.previous.gtf'),inp,work/'ref',lengths)

def runone(sp,mode):
 d=work/mode/sp;src=b/'rmats'/sp
 if d.exists():raise FileExistsError(d)
 for x in ['tmp','output']:(d/x).mkdir(parents=True,exist_ok=True)
 args=[sys.executable,tool['rmats.py'],'--task','both','--gtf',work/'ref'/(sp+'.gtf'),'--tmp',d/'tmp','--od',d/'output','--libType','fr-unstranded','-t','paired','--readLength','150','--variable-read-length','--statoff','--individual-counts','--nthread','10','--b1',src/'Testis.txt','--b2',src/'Ovary.txt']
 logfile=work/'logs'/(sp+'.'+mode+'.log')
 log('START',sp,mode)
 with logfile.open('w')as f:subprocess.run([str(x)for x in args],stdout=f,stderr=subprocess.STDOUT,check=True,cwd=str(d))
 counts={}
 for k in ['SE','A5SS','A3SS','MXE','RI']:
  file=d/'output'/(k+'.MATS.JC.txt')
  with file.open()as f:
   header=next(f)
   assert 'IJC_SAMPLE_1'in header and 'IncLevel2'in header
   counts[k]=sum(1 for _ in f)
 assert sum(counts.values())>0
 (d/'complete.json').write_text(json.dumps(counts))
 log('COMPLETE',sp,mode,counts)
 return True
if __name__=='__main__':
 for sp in ['Ebu','Lmo']:
  basis(sp)
  runone(sp,'standard')
