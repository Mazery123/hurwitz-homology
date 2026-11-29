from pathlib import Path
import csv,json,importlib.util,subprocess,time,tempfile
CODE=Path(__file__).resolve().parents[1]
EXE=CODE/'build/hurwitz-staircase-fp31'
if not EXE.exists():EXE=CODE/'build/hurwitz-staircase'
_TEST_TEMP=tempfile.TemporaryDirectory(prefix='explicit-cone-tests-')
TEST_OUT=Path(_TEST_TEMP.name)
spec=importlib.util.spec_from_file_location('bar_oracle',CODE/'tests/test_staircase.py')
bar=importlib.util.module_from_spec(spec);spec.loader.exec_module(bar)

def read(path):
 with path.open() as f:return {(tuple(json.loads(r['multidegree'])),int(r['homological_degree'])):r for r in csv.DictReader(f)}

def run(name,blocks,N,I,cap):
 directory=TEST_OUT/name;directory.mkdir(parents=True,exist_ok=True)
 cmd=[str(EXE),'--blocks',','.join(map(str,blocks)),'--N',str(N),'--I',str(I),'--max-weight',str(cap),'--all-groups','--workers','2','--memory-gb','3','--checkpoint-dir',str(directory),'--validation','--progress','quiet']
 p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240);assert p.returncode in (0,2),p.stdout
 old=read(directory/'queries.csv')
 p=subprocess.run(cmd+['--explicit-cones','--verify-reductions'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240);assert p.returncode in (0,2),p.stdout
 new=read(directory/'queries.csv');assert old.keys()==new.keys()
 j=len(blocks);A=2*j
 for key,q in new.items():
  prior=old[key];v=int(q['upper_Fp']);assert int(q['normalized_n'])==sum(key[0])-A and int(q['normalized_i'])==key[1]-j
  if prior['exact_Fp']=='1':assert q['lower_Fp']==q['upper_Fp']==prior['upper_Fp'],(name,key,q,prior)
  elif q['exact_Fp']=='1':assert int(prior['lower_Fp'])<=v<=int(prior['upper_Fp'])
 checked=0
 for path in (directory/'explicit_cones').rglob('*.json'):
  q=json.loads(path.read_text());d=[dict(c) for c in q['boundary_columns']];degrees=q['cell_h'];h=q['actual_h']
  for i,col in enumerate(d):
   squared={}
   for k,x in col.items():
    assert degrees[k]==degrees[i]-1
    for r,y in d[k].items():squared[r]=(squared.get(r,0)+x*y)%31
   assert not any(squared.values())
  outgoing=bar.rank([d[i] for i,k in enumerate(degrees) if k==h]);incoming=bar.rank([d[i] for i,k in enumerate(degrees) if k==h+1])
  assert (degrees.count(h),outgoing,incoming,degrees.count(h)-outgoing-incoming)==(q['chain_dimension_h'],q['rank_d_h'],q['rank_d_h_plus_1'],q['betti'])
  assert q['normalized_n']==q['actual_m']-q['A'] and q['normalized_i']==h-q['j'];checked+=1
 print('PASS',name,'query positions',len(new),'independent cone boundary checks',checked,flush=True)
 return new,directory

if __name__=='__main__':
 results=[]
 for case in [('single',(2,),4,2,6),('double',(2,2),4,1,7),('mixed',(3,2),4,1,7),('triple',(2,2,2),3,0,9)]:
  rows,directory=run(*case);results.append((case[0],len(rows)))
  if case[0]=='mixed':
   expected=bar.oracle((3,2))((4,3),2)
   assert [int(rows[(4,3),h]['upper_Fp']) for h in range(3)]==expected
   print('PASS mixed active independent explicit cobar cone',expected,flush=True)
  if case[0]=='triple':
   expected=bar.oracle((2,2,2),two_sided_three=True)((2,2,2),3,(0,1,2))
   assert [int(rows[(2,2,2),h]['upper_Fp']) for h in range(4)]==expected
   assert rows[(3,3,3),2]['method']!='explicit_cone_boundary_ranks'
   assert not list((directory/'explicit_cones').rglob('cone_mask7_h2_3_3_3.json'))
   print('PASS Section 4 two-sided triple check and missing-coherence guard',expected,flush=True)
 (TEST_OUT/'summary.json').write_text(json.dumps({'all_passed':True,'cases':results})+'\n')
