"""Exact old-credit cap and rational recompose for one safe B64 cluster."""
from pathlib import Path
import json,re
from fractions import Fraction as F
from subprocess import run
from math import isqrt
P=Path(__file__).resolve().parent
n='ht_mixed_K5_B64_owned_cluster8_select_20261221'
a,b=[json.loads((P/(n+'.'+s+'.json')).read_text().splitlines()[0]) for s in ('parent','child')]
for obj,N,J,L in ((a,64,12,64),(b,128,6,256)):
 assert (obj['B0'],obj['J0'],obj['leaves'])==(N,J,[L]*3)
 assert obj['siteCells']==[9216]*3 and obj['refine']==0 and obj['NM']==1
 assert N*J==768 and b['total']>a['total']>0
def load(s,N):
 log=(P/(n+'.'+s+'.log')).read_text()
 out=re.findall(r'^entry (\d) (\d+) (\d+) (.*)$',log,re.M)
 assert len(out)==3*N*N
 A={}
 for g,i,j,x in out:
  k=tuple(map(int,(g,i,j)));assert k not in A
  A[k]=F(float(x));assert A[k]>=0
 assert len(A)==3*N*N and all(0<=g<3 and 0<=i<N and 0<=j<N for g,i,j in A)
 return A
q=2**120
A=load('parent',64)
load('child',256)
def get(g):
 r=[[A[g,i,j]*q for j in range(64)] for i in range(64)]
 assert all(x.denominator==1 for u in r for x in u)
 return [[x.numerator for x in u] for u in r]
x,y,w=map(get,range(3))
old=F(sum(wij*sum(xik*yjk for xik,yjk in zip(xi,yj))
          for xi,wi in zip(x,w) for wij,yj in zip(wi,y)),32*q**3)
assert old>F(a['total'])
new=F(b['total'])
gain=new-old
assert gain>F('1.30e-11')
raw=F('.0007199839263976472')+gain
D=10**25;k=raw.numerator*D//raw.denominator
s=f'{k//D}.{k%D:025d}'
pi=F('3.141592653589793')
scale=256*pi*F(isqrt(pi.numerator*D*D//pi.denominator),D)
assert scale*gain>F('1.85e-8')
print('old exact upper of B64 credited raw cluster',old,flush=True)
print('new exact directed raw lower',new,flush=True)
print('exact raw gain',gain,float(gain),flush=True)
print('physical gain lower',float(scale*gain),flush=True)
print('outward raw new floor',s,flush=True)
run(['python3',str(P/'ht_mixed_K5_modes_8plus_exact_recomposition_20261221.py'),s],check=True)
