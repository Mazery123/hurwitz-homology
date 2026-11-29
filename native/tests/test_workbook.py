#!/usr/bin/env python3
import csv,hashlib,importlib.util,shutil,subprocess,sys,tempfile,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];TOOL=ROOT/'tools/update_workbook.py'
spec=importlib.util.spec_from_file_location('book',TOOL);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
HEADER=['group','n','degree','space','coefficient_field','value','source_kmax','source_csv']
def write_ledger(directory,group,rows):
 directory.mkdir(exist_ok=True,parents=True)
 with (directory/(group+'_records.csv')).open('w',newline='') as out:
  w=csv.writer(out);w.writerow(HEADER)
  for n,k,space,field,value in rows:w.writerow([group,n,k,space,field,value,max(k,2),'test'])
def run(directory,destination,group,ok=True):
 p=subprocess.run([sys.executable,str(TOOL),'--combined-dir',str(directory),'--xlsx',str(destination),'--group',group],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 assert (p.returncode==0)==ok,p.stdout
 return p

def read(path,sheet,address):
 p=module.Package(path);root=module.ET.fromstring(p.parts[p.sheets[sheet]]);c=next((c for c in root.iter(module.TAG('c')) if c.get('r')==address),None);return module.value_of(c,p.strings)
with tempfile.TemporaryDirectory(prefix='hurwitz-book-') as work:
 work=Path(work);directory=work/'csv';book=work/"book with spaces 'quote.xlsx"
 rows=[(1,0,'full','Q',7),(1,0,'full','p31',9),(1,1,'full','p31',9),(1,1,'full','p101',8),(3,2,'whole','p31',0)]
 write_ledger(directory,'S99',rows);run(directory,book,'S99')
 assert read(book,'S99_full','B2')=='7';assert read(book,'S99_full','C2')=='<=8 (101)';assert read(book,'S99_whole','D4')=='0';assert read(book,'S99_whole','B2')==''
 digest=hashlib.sha256(book.read_bytes()).hexdigest();run(directory,book,'S99');assert hashlib.sha256(book.read_bytes()).hexdigest()==digest,'idempotence changed file'
 rows.append((1,1,'full','p31',8));write_ledger(directory,'S99',rows);run(directory,book,'S99');assert read(book,'S99_full','C2')=='<=8 (31)'
 rows.append((1,1,'full','Q',6));rows.append((5,10,'whole','Q',10**20+1));write_ledger(directory,'S99',rows);run(directory,book,'S99');assert read(book,'S99_full','C2')=='6';assert read(book,'S99_whole','L6')==str(10**20+1)
 assert read(book,'S99_full','L1')=='b10';assert read(book,'S99_full','L6')==''
 before=book.read_bytes();bad=[r for r in rows if not (r[0]==1 and r[1]==1 and r[3]=='Q')]+[(1,1,'full','Q',5)];write_ledger(directory,'S99',bad);run(directory,book,'S99',False);assert book.read_bytes()==before
 write_ledger(directory,'S99',rows);write_ledger(directory,'D99',[(1,0,'full','p31',11)])
 ps=[subprocess.Popen([sys.executable,str(TOOL),'--combined-dir',str(directory),'--xlsx',str(book),'--group',g,'--quiet']) for g in ['S99','D99']]
 assert all(p.wait()==0 for p in ps);assert read(book,'D99_full','B2')=='<=11 (31)';assert read(book,'S99_full','C2')=='6';assert 'D99_whole' in module.Package(book).sheets
 assert book.with_name(book.name+'.bak').is_file()
 # Existing unrelated worksheets must remain byte-for-byte intact.
 original=module.Package(book)
 write_ledger(directory,'A4_3A',[(3,2,'full','p31',9)])
 run(directory,book,'A4_3A');updated=module.Package(book)
 for name,path in original.sheets.items():assert updated.parts[path]==original.parts[path]
 assert read(book,'A4_3A_full','D4')=='<=9 (31)'
 assert module.display(module.better(module.parse_cell('>=4'),module.parse_cell('<=7 (31)'),'test'))=='>=4; <=7 (31)'
 assert module.display(module.better(module.parse_cell('>=4; <=7 (31)'),module.parse_cell('<=4 (101)'),'test'))=='4'
 try:module.better(module.parse_cell('>=8'),module.parse_cell('<=7 (31)'),'test')
 except ValueError:pass
 else:raise AssertionError('contradictory bounds accepted')
print('PASS workbook precedence, best bounds/primes, zeros, blanks, new degrees/groups, large integers, idempotence, conflicts, concurrent updates and existing-workbook preservation')
