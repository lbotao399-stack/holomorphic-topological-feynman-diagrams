"""Check all five-input rows with first part nine. Run from the nine directory."""
import argparse
import os
import csv
import sys
import subprocess
from pathlib import Path
from runpy import run_path
from first9 import f, source, widths
from cup import one, compile_cup

assert __debug__
os.chdir(Path(__file__).resolve().parent)
parser=argparse.ArgumentParser()
parser.add_argument('--rank',action='store_true',help='re-evaluate all 195 quotient matrix pairs')
parser.add_argument('--frame',action='store_true',help='run both primes on the two-wave projections')
parser.add_argument('--degree',type=int,choices=(1,2,3,4))
args=parser.parse_args()
if not Path('five1009').exists():
    subprocess.run(['c++','-std=c++20','-O3','-DPRIME=1009',str(source.with_suffix('.cpp')),'-o','five1009'],check=True)
if not Path('cup1009').exists():compile_cup(1009)
if args.rank and not Path('compact1009').exists():subprocess.run([sys.executable,'-B','compact.py','1009'],check=True)
def worker(binary):
    return subprocess.Popen(['./'+binary],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
with worker('five1009') as p,worker('cup1009') as q:
    for h,mu,adj in [(4,(5,2,0),(2,36,34,136,101)),
                     (3,(2,2,1),(0,10,10,48,37)),
                     (3,(3,1,1),(0,18,18,82,63))]:
        r=4-h
        assert one((p,q),h,r,mu)==0
        (_,b),(c,x),(d,y)=[f['rank'](p,mu,j,r,sum(mu)+1,0) for j in (h-2,h-1,h)]
        assert (b,c,x,d,y)==adj and b+x==c and d-x-y==1
    ranks=[f['rank'](p,(9,-2,-3),j,2,5,0) for j in (1,2,3,4)]
    assert ranks==[(0,0),(0,0),(21,19),(25,6)]
    p.stdin.close();q.stdin.close()
subprocess.run([sys.executable,'-B','point-exact.py'],check=True)
subprocess.run([sys.executable,'-B','witness.py'],check=True)
data=[]
with Path('first9.tsv').open() as src:
    table=csv.reader(src,delimiter='\t')
    next(table)
    for row in table:data.append(tuple(map(int,row)))
with worker('compact1009' if args.rank else 'five1009') as p:
    for h in range(1,5):
        exp={a:(r,S,maxS) for a,r,S,maxS in widths(h)}
        rows=[v for v in data if v[0]==h]
        assert len(rows)==len(exp) and set(exp)=={v[1:4] for v in rows}
        for _,i,j,k,S,d,x,y,c,r in rows:
            a=(i,j,k)
            t,low,high=exp[a]
            assert low<=S<=high and d==x+y+c+r
            if c:
                assert h in (3,4) and S=={3:5,4:7}[h]
                mu=[m for m in f['PREVIOUS'][h] if sum(m)==S]
                assert c==sum(f['prodL'](m,sum(a)+1-S).get(a,0) for m in mu)
            assert r=={(4,9,0,-4):1,(3,9,-2,-3):2}.get((h,i,j,k),0)
            if args.rank and (not args.degree or args.degree==h):
                got=f['check'](p,a,h,t,S)
                assert got==(d,x,y,c+r),(h,a,t,S,got)
        print('summary',h,len(rows),*[sum(x) for x in list(zip(*rows))[5:]],flush=True)
    p.stdin.close()
if args.frame:
    for prime in (1009,1013):
        for prog in ('marked-two','joint9','high9'):
            subprocess.run([sys.executable,'-B',prog+'.py','--prime',str(prime)],check=True)
