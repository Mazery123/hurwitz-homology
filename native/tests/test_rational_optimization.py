"""Exact outputs, cache/pool ablations, and a v5 partial-CRT checkpoint."""
import csv,hashlib,subprocess,tempfile,zipfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def run(path,group,d,k,n,extra=(),expect=0):
 command=[str(ROOT/'build/hurwitz-q'),'--group',group,'--d' if group=='symmetric' else '--m',str(d),
  '--k',str(k),'--n',str(n),'--workers','3','--memory-gb','4','--no-combined',
  '--checkpoint-dir',str(path),*extra]
 result=subprocess.run(command,text=True,capture_output=True,timeout=180)
 assert result.returncode==expect,(command,result.stdout[-5000:],result.stderr)
 if expect:return result
 report=next(path.glob('results_*/betti.csv'))
 return list(csv.DictReader(report.open())),result

with tempfile.TemporaryDirectory(prefix='hurwitz-rational-optimization-') as tmp:
 tmp=Path(tmp)
 policies=[['--q-filter','off','--q-cache-passes','off'],
  ['--q-filter','on','--q-exact-cache','small'],
  ['--q-filter','on','--q-exact-cache','big','--q-check-workers','3'],
  ['--q-filter','on','--q-exact-cache','big','--q-cache-mb','0','--q-check-workers','0']]
 for group,d,k,n in [('symmetric',3,6,8),('symmetric',4,3,5),('dihedral',5,3,6)]:
  reference=None
  for i,flags in enumerate(policies):
   rows,result=run(tmp/f'{group}-{d}-{i}',group,d,k,n,flags+['--progress-seconds','0.01'])
   if reference is None:reference=rows
   assert rows==reference,(group,d,flags)
   assert 'Q_PASS ' in result.stdout and 'certified=' in result.stdout and 'restarts_this_run=' in result.stdout
   # Cycle choices and committed checkpoints must also be deterministic.
   hashes={p.parent.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (tmp/f'{group}-{d}-{i}').glob('component_*/state.bin')}
   if i==0:reference_hashes=hashes
   assert hashes==reference_hashes,(group,d,flags,'different exact maps')
  print('PASS rational policies, exact checkpoint identity and progress:',group,d,flush=True)
 # Resuming with different checker resources preserves the exact source basis.
 resume=tmp/'resume'
 run(resume,'symmetric',3,6,6,[])
 rows,result=run(resume,'symmetric',3,6,9,['--q-exact-cache','big','--q-check-workers','3'])
 expected=list(csv.DictReader((ROOT/'tests/S3_reference.csv').open()))[:9]
 assert rows==expected
 fresh=tmp/'fresh'
 fresh_rows,_=run(fresh,'symmetric',3,6,9,['--q-exact-cache','big','--q-check-workers','1'])
 assert fresh_rows==rows
 for p in resume.glob('component_*/state.bin'):
  assert p.read_bytes()==(fresh/p.relative_to(resume)).read_bytes()
 print('PASS rational resume with changed checker workers; exact state bytes equal a fresh run',flush=True)
