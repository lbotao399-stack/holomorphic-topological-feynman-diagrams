#!/usr/bin/env python3
import argparse,json,hashlib
from fractions import Fraction as F
from math import comb
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('r3_box',type=Path);args=p.parse_args()
def ip(z):return 1 if z[0]>0 else -1 if z[1]<0 else 0
def add(v):
 v=list(v);return tuple(sum(z[j] for z in v) for j in (0,1))
def mul(c,a):return tuple(sorted(x*a for x in c))
def mom(r,n):
 a=[F(1)]+[F(0)]*n
 for _ in range(2*r):a=[sum(a[j]*F(comb(k,j),k-j+1) for j in range(k+1)) for k in range(n+1)]
 return [a[k]/r**k for k in range(n+1)]
def bern(n,i,k,l,u):
 return sum(F(comb(k,h)*comb(i,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(i,k)+1))
def sm(w,y,k,M,kind):
 v=sum(comb(k,j)*M[k-j]*w**j*y**(k-j) for j in range(k+1))
 e=1 if kind=='w' else 0;f=1-e
 d=sum(comb(k,j)*M[k-j]*(j if e else k-j)*w**(j-e)*y**(k-j-f) for j in range(e,k-f+1))
 return v,d
def cells(C,M,B,kind,depth=12):
 n=len(C)-1
 report=[]
 def trial(B):
  l,u,a,b=B
  W=[[bern(n,i,k,l,u) for k in range(n+1)] for i in range(n+1)]
  Y=[[bern(n,i,k,a,b) for k in range(n+1)] for i in range(n+1)]
  e=int(kind=='w');f=1-e
  shapes=[]
  for wi in W:
   for yj in Y:
    shapes.append([(sum(comb(k,j)*M[k-j]*wi[j]*yj[k-j] for j in range(k+1)),
                    sum(comb(k,j)*M[k-j]*(j if e else k-j)*wi[j-e]*yj[k-j-f] for j in range(e,k-f+1))) for k in range(n+1)])
  mid=[sm((l+u)/2,(a+b)/2,k,M,kind) for k in range(n+1)]
  dirs=[(1,0),(0,1)]+[(d,-v) for v,d in mid if v or d]
  for i,j in dirs:
   v=[add(mul(C[k],i*x+j*y) for k,(x,y) in enumerate(sh)) for sh in shapes]
   if min(t[0] for t in v)>0:return (i,j),min(t[0] for t in v)
   if max(t[1] for t in v)<0:return (-i,-j),-max(t[1] for t in v)
 def rec(B,n):
  s=trial(B)
  if s:report.append((B,s));return
  if not n:raise ValueError(('unresolved',B,kind))
  l,u,a,b=B
  if u-l>=b-a:
   c=(l+u)/2;rec((l,c,a,b),n-1);rec((c,u,a,b),n-1)
  else:
   c=(a+b)/2;rec((l,u,a,c),n-1);rec((l,u,c,b),n-1)
 rec(B,depth);return report
M=mom(3,7)
assert M[:3]==[1,1,F(19,18)]
# Marginal intervals both straddle zero but one normal excludes the whole rectangle.
S=[(F(1),F(1)),(F(-1),F(1))]
assert ip((F(-1),F(3)))==ip((F(-1),F(1)))==0
syn=cells(S,M,(F(9,10),F(11,10),F(1),F(1)),'w')
assert len(syn)==1 and all(syn[0][1][0])
# Known fold in synthetic P(z)=(z-4)^2-1/2, at w=1,y=3.
P=[F(31,2),F(-8),F(1)]
v,d=zip(*(sm(F(1),F(3),k,M,'w') for k in range(3)))
assert sum(a*b for a,b in zip(P,v))==sum(a*b for a,b in zip(P,d))==0
try:cells([(x,x) for x in P],M,(F(1),F(1),F(3),F(3)),'w',0)
except ValueError:pass
else:raise AssertionError('synthetic exact fold was incorrectly excluded')
raw=args.r3_box.read_bytes()
C=[tuple(map(F,v)) for v in json.loads(raw)['coefficients']]
# Outward round input bounds only, avoiding enormous denominators in a portable check.
E=10**12;C=[(F(l.numerator*E//l.denominator,E),-F(-u.numerator*E//u.denominator,E)) for l,u in C]
tests=[('r3 high-root neighborhood',(6,8,F(4,5),F(6,5)),'w'),
       ('r3 low-y boundary-entry neighborhood',(0,0,F(23,10000),F(234,100000)),'y'),
       ('r3 high-y boundary-entry neighborhood',(0,0,F(64,10),F(71,10)),'y')]
out={}
for name,B,kind in tests:
 R=cells(C,M,tuple(map(F,B)),kind)
 out[name]=[[list(map(str,b)),list(map(str,d)),str(v)] for b,(d,v) in R]
 print(name,len(R),'certified cells','combined rows',sum(bool(d[0] and d[1]) for _,(d,_) in R))
print('synthetic rectangle certificate',syn)
print('synthetic exact fold is unresolved as required')
print('r3 SHA',hashlib.sha256(raw).hexdigest())
Path('receipt.json').write_text(json.dumps(out,indent=2)+'\n')
# Independent positive root count at the fixed rational gauge y=1.
P=[add(mul(C[k],comb(k,j)*M[k-j]) for k in range(j,len(C))) for j in range(len(C))]
DP=[mul(P[j],j) for j in range(1,len(P))]
def rng(Q,l,u):
 n=len(Q)-1
 b=[add(mul(v,bern(n,i,k,l,u)) for k,v in enumerate(Q)) for i in range(n+1)]
 return min(z[0] for z in b),max(z[1] for z in b)
R=F(32)
assert P[-1][1]+sum(max(map(abs,z))*R**(j-7) for j,z in enumerate(P[:-1]))<0
count=[]
def rc(l,u,n):
 if ip(rng(P,l,u)):count.append((l,u,0));return
 f,g=ip(rng(P,l,l)),ip(rng(P,u,u));d=ip(rng(DP,l,u))
 if f and g and d:count.append((l,u,int(f!=g)));return
 if not n:raise ValueError(('root count unresolved',l,u))
 t=(l+u)/2;rc(l,t,n-1);rc(t,u,n-1)
rc(F(0),R,12)
assert sum(z[2] for z in count)==1
print('independent r3 positive root count at y=1:',count)
Path('root_count.json').write_text(json.dumps([list(map(str,v)) for v in count],indent=2)+'\n')
