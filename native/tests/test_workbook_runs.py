#!/usr/bin/env python3
"""Exercise the actual Q/Fp/F31/zero CLIs against one shared workbook."""
import csv,hashlib,importlib.util,os,subprocess,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('book',ROOT/'tools/update_workbook.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
def cell(path,sheet,address):
 p=module.Package(path);r=module.ET.fromstring(p.parts[p.sheets[sheet]]);c=next((x for x in r.iter(module.TAG('c')) if x.get('r')==address),None);return module.value_of(c,p.strings)
with tempfile.TemporaryDirectory(prefix='hurwitz-e2e-') as d:
 d=Path(d);book=d/'same results.xlsx';combined=d/'combined';env=dict(os.environ);env.pop('HUR_THREAD_BUDGET',None);env.pop('HUR_CERT_WORKERS',None)
 def run(exe,label,group='dihedral',size=3,k=2,n=4,extra=(),expected=0,process_env=None):
  args=[str(ROOT/'build'/exe),'--group',group,'--m' if group=='dihedral' else '--d',str(size),'--k',str(k),'--n',str(n),'--workers','12','--memory-gb','2','--checkpoint-dir',str(d/label),'--combined-dir',str(combined),'--xlsx',str(book),'--progress','quiet',*extra]
  p=subprocess.run(args,cwd=d,env=process_env or env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
  assert p.returncode==expected,p.stdout[-4000:]
  return args,p
 run('hurwitz-fp31','fp31');assert cell(book,'D3_full','B3')=='<=2 (31)'
 run('hurwitz-fp','fp101',extra=['--prime','101']);assert cell(book,'D3_full','B3')=='<=2 (31)'
 run('hurwitz-q','q');assert cell(book,'D3_full','B3')=='2';assert cell(book,'D3_full','C4')=='6'
 before=cell(book,'D3_full','D5');run('hurwitz-q','qsmall',k=0,n=2);assert cell(book,'D3_full','D5')==before
 digest=hashlib.sha256(book.read_bytes()).hexdigest();run('hurwitz-q','q',n=3);assert hashlib.sha256(book.read_bytes()).hexdigest()==digest
 # Distinct group processes share the same workbook lock and preserve both results.
 processes=[]
 for size in [7,9]:
  args=[str(ROOT/'build/hurwitz-fp31'),'--group','dihedral','--m',str(size),'--k','1','--n','2','--workers','12','--memory-gb','2','--checkpoint-dir',str(d/('D'+str(size))),'--combined-dir',str(combined),'--xlsx',str(book),'--progress','quiet']
  processes.append(subprocess.Popen(args,cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True))
 for p in processes:
  text=p.communicate()[0];assert p.returncode==0,text
 package=module.Package(book);assert {'D7_full','D7_whole','D9_full','D9_whole'}.issubset(package.sheets)
 run('hurwitz-zero','zero',group='symmetric',size=3,k=4,n=15,extra=['--zero-target','15','--zero-backend','adaptive'])
 assert cell(book,'S3_full','F16')=='0';assert cell(book,'S3_full','J28')=='';assert cell(book,'D3_full','B3')=='2'
 # --no-xlsx keeps the ledger/CSV mode available without touching the book.
 digest=book.read_bytes();run('hurwitz-fp31','csv-only',group='dihedral',size=11,k=0,n=1,extra=['--no-xlsx']);assert book.read_bytes()==digest
 assert (combined/'D11_records.csv').exists()
 # Heartbeat diagnostics show both the requested and effective budgets.
 limited=dict(env,HUR_THREAD_BUDGET='2',HUR_CERT_WORKERS='12')
 # Keep elimination active across a heartbeat; the tiny k=3 run can finish
 # between samples and legitimately emit phase/CPU lines without a step.
 args,p=run('hurwitz-fp31','progress',group='dihedral',size=3,k=6,n=9,extra=['--no-xlsx','--progress','compact','--progress-seconds','0.002'],process_env=limited)
 assert 'max_threads=12' in p.stdout and 'compute_budget=2' in p.stdout,p.stdout[:1500]
 assert 'CPU=' in p.stdout and 'step=' in p.stdout,p.stdout[-4000:]
 print('PASS native Q/F31/F101, multiple degrees/groups, concurrent writers, resume, zero certificate, CSV-only mode and CPU/budget progress')
