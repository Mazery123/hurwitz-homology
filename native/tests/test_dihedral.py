"""Regression against S3, direct braid orbits, and a direct small bar complex."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
import csv
import math
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]

def solve(exe,m,k,n,directory):
    command=[str(ROOT/'build'/exe),'--m',str(m),'--k',str(k),'--n',str(n),
             '--no-combined','--space','both','--threads','2','--memory-gb','5',
             '--checkpoint-dir',str(directory)]
    p=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
    if p.returncode:
        raise RuntimeError(p.stdout)
    paths=list(directory.glob('results_*/betti.csv'))
    assert len(paths)==1
    return list(csv.DictReader(paths[0].open()))

def orbits(m,n):
    size=m**n
    parent=list(range(size))
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    def code(w):
        value=0
        for a in w:value=value*m+a
        return value
    full=set()
    for w in product(range(m),repeat=n):
        i=code(w)
        if math.gcd(m,*(a-w[0] for a in w))==1:full.add(i)
        for j in range(n-1):
            a,b=w[j:j+2]
            v=w[:j]+(b,(2*b-a)%m)+w[j+2:]
            x,y=find(i),find(code(v))
            if x!=y:parent[x]=y
    return len({find(i) for i in range(size)}),len({find(i) for i in full})

def rank(a,p=31):
    a=[row[:] for row in a];r=0
    for j in range(len(a[0]) if a else 0):
        pivot=next((i for i in range(r,len(a)) if a[i][j]%p),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r]
        inv=pow(a[r][j]%p,-1,p);a[r]=[x*inv%p for x in a[r]]
        for i in range(r+1,len(a)):
            if a[i][j]%p:
                v=a[i][j]%p;a[i]=[(x-v*y)%p for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r

def direct_bar_weight3(m):
    @lru_cache(None)
    def shuffle(a,b):
        if not a:return {b:1}
        if not b:return {a:1}
        out=defaultdict(int)
        for w,v in shuffle(a[1:],b).items():out[(a[0],)+w]+=v
        acted=tuple((2*b[0]-x)%m for x in a)
        for w,v in shuffle(acted,b[1:]).items():out[(b[0],)+w]+=(-1)**len(a)*v
        return {w:v for w,v in out.items() if v}
    words=list(product(range(m),repeat=3));idx={w:i for i,w in enumerate(words)}
    d2=[[0]*(2*m**3) for _ in words]
    d3=[[0]*m**3 for _ in range(2*m**3)]
    for j,w in enumerate(words):
        for v,c in shuffle(w[:1],w[1:]).items():d2[idx[v]][j]+=c
        for v,c in shuffle(w[:2],w[2:]).items():d2[idx[v]][m**3+j]+=c
        for v,c in shuffle(w[:1],w[1:2]).items():d3[m**3+idx[v+w[2:]]][j]+=c
        for v,c in shuffle(w[1:2],w[2:]).items():d3[idx[w[:1]+v]][j]-=c
    r2,r3=rank(d2),rank(d3)
    return [m**3-r3,2*m**3-r2-r3,m**3-r2]

with tempfile.TemporaryDirectory(prefix='dihedral-validation-') as temporary:
    tmp=Path(temporary)
    expected=list(csv.DictReader((ROOT/'tests'/'S3_reference.csv').open()))
    for exe in ['hurwitz-fp31','hurwitz-q']:
        rows=solve(exe,3,3,8,tmp/exe)
        for got,want in zip(rows,expected):
            for space in ['whole','full']:
                for h in range(4):assert got[f'{space}_b{h}']==want[f'{space}_b{h}']
        print(exe,': D3=S3 regression passed',flush=True)
    d5=solve('hurwitz-q',5,2,5,tmp/'D5_Q')
    for n,row in enumerate(d5,1):
        whole,full=orbits(5,n)
        assert (int(row['whole_b0']),int(row['full_b0']))==(whole,full)
    direct=direct_bar_weight3(5)
    assert [int(d5[2][f'whole_b{h}']) for h in range(3)]==direct
    print('D5 direct braid orbits through n=5 and direct weight-3 bar complex passed:',direct,flush=True)
    d9=solve('hurwitz-q',9,0,3,tmp/'D9_Q')
    for n,row in enumerate(d9,1):
        assert (int(row['whole_b0']),int(row['full_b0']))==orbits(9,n)
    print('D9 direct orbit and proper-subgroup inversion checks passed',flush=True)
    for m in (2,4,6):
        rows=solve('hurwitz-q',m,1,4,tmp/f'D{m}_even')
        for n,row in enumerate(rows,1):
            assert (int(row['whole_b0']),int(row['full_b0']))==orbits(m,n)
    print('Even dihedral groups: direct orbit and inversion checks passed',flush=True)
