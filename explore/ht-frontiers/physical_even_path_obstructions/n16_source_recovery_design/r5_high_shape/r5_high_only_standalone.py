#!/usr/bin/env python3
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
from hashlib import sha256
import json,sys
sys.set_int_max_str_digits(0)
b=Path(sys.argv[1]).read_bytes()
assert sha256(b).hexdigest()=='f5d52a1684b4aba5a2de879701ee4874f8e1671d402252225c02b9ce9af32883'
d=json.loads(b);assert d['kind']=='r5-high-affine-projection' and d['t']=='1/5'
B={k:tuple(map(F,v)) for k,v in d['inputs'].items()}
R=[{k:F(a) for k,a in q.items()} for q in d['rows']]
def lo(w):
 r={}
 for j,x in enumerate(w):
  for k,y in R[j].items():r[k]=r.get(k,0)+x*y
 assert not r.keys() & {'J','T1'}
 return sum(min(x*l,x*u) for k,x in r.items() for l,u in [B[k]])
def vec(w,d):
 return [F(0)]*d+[F(factorial(j),factorial(j-d))*w[j-d] for j in range(d,8)]
def pp(i,k,n,l,u):
 return sum(F(comb(k,j)*comb(n-k,i-j),comb(n,i))*l**(k-j)*u**j for j in range(max(0,i-n+k),min(i,k)+1))
def lowcells(k,fun,N):
 n=7-k
 return min(lo(vec([fun(j)*pp(i,j,n,F(h,4),F(h+1,4)) for j in range(n+1)],k)) for i in range(n+1) for h in range(N))
M=[F(factorial(k),5**k*factorial(k+10))*sum((-1)**(10-i)*comb(10,i)*i**(10+k) for i in range(11)) for k in range(8)]
m1=lowcells(3,lambda j:1,13)
m2=min(lo(vec([-comb(j,i)*F(13,4)**(j-i) if j>=i else 0 for j in range(4)],4)) for i in range(4))
m3=lo(vec([-4**j for j in range(5)],3))
m4=lowcells(2,lambda j:M[j],16)
m5=min(lo(vec([-comb(j,i)*M[j]*4**(j-i) if j>=i else 0 for j in range(5)],3)) for i in range(5))
assert min(m1,m2,m3,m4,m5)>0
print('strict lower-margin floors: pure positive third, shifted negative fourth, pure negative at 4, heated K at y<=4, heated negative H at y>=4')
print(*(x.__floor__() for x in (m1,m2,m3,m4,m5)))
