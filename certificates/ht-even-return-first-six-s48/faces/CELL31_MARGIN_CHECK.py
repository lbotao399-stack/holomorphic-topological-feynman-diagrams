#!/usr/bin/env python3
"""Portable scalar-only onset proof: no installed project, paths, old tensors or quadrature."""
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import factorial,comb
from pathlib import Path
assert __debug__
BASE=Path(__file__).resolve().parent
class Lin(dict):
 def __add__(self,q):
  if q==0:return self
  L=Lin(self)
  for k,v in q.items():L[k]=L.get(k,0)+v
  return Lin({k:v for k,v in L.items() if v})
 __radd__=__add__
 def __mul__(self,c):return Lin({k:v*c for k,v in self.items() if v*c})
 __rmul__=__mul__
 def box(self,B):
  z=[sorted((v*B[k][0],v*B[k][1])) for k,v in self.items()]
  return sum(q[0] for q in z),sum(q[1] for q in z)
def mul(a,b):
 return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k) for k in range(len(a)+len(b)-1)]
def powB(k,n,i,L,U):
 return sum(F(comb(k,j)*comb(n-k,i-j),comb(n,i))*L**(k-j)*U**j for j in range(max(0,i-n+k),min(i,k)+1))
MU={0:[F(1)],2:[F(0),F(1,6)],4:[F(0),F(0),F(1,12),-F(1,60)],6:[F(0),F(0),F(0),F(5,72),-F(1,24),F(1,126)]}
a=(BASE/'affine_inputs.json').read_bytes()
assert sha256(a).hexdigest()=='02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'
j=json.loads(a)
assert (j['tag'],j['degree'],j['normalization'])==('physical-even-path-aligned-affine-primitive-box',7,'10^28 r^-7 Q(r,rz,0)')
B={k:tuple(map(F,lr)) for k,lr in j['variables'].items()}
# Match the already-certified physical moderate chart exactly on the intersection.
old=(BASE/'axis_exterior_portable.json').read_bytes()
assert sha256(old).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
o=json.loads(old)
assert j['normalization']==o['normalization']
assert j['polys']==[o['affineCoefficients'][str(i)] for i in range(8)]
OB={k:tuple(map(F,lr)) for k,lr in o['boxes'].items()}
assert set(B)==set(OB) and len(B)==36
assert all(OB[k][0]<=B[k][0]<=B[k][1]<=OB[k][1] for k in B if k!='O5')
assert OB['O5'][0]-B['O5'][0]==B['O5'][1]-OB['O5'][1]==F(5,633825300114114700748351602688)
B['O5']=OB['O5']

import sys
assert len(sys.argv)==2
eps=F(sys.argv[1]);assert eps==F(1,1000000000)
C={k:[Lin({v:F(c) for v,c in z.items()}) for z in L] for k,L in enumerate(j['polys'])}
assert len(C)==8 and all(len(v)<=8-k for k,v in C.items())
assert all(l<=r for l,r in B.values())
assert set(B)=={k for L in C.values() for q in L for k in q}
# This is independent triangular monomial error, not inflated primitive boxes.
for k in range(8):
    C[k] += [Lin()]*(8-k-len(C[k]))
    for v in range(8-k):
        q=f'Err{k}_{v}'
        B[q]=(-eps,eps)
        C[k][v] += Lin({q:F(1)})
print('shared direct triangular perturbation',str(eps), 'slots',sum(8-k for k in range(8)))
from math import prod
H={}
for k in range(8):
 for j in MU:
  if j<=k:
   for i,q in enumerate(mul(C[k],MU[j])):
    H[i,k-j,j]=H.get((i,k-j,j),Lin())+q*comb(k,j)
def dd(e):
 D={}
 for key,q in H.items():
  if all(k>=d for k,d in zip(key,e)):
   fac=prod(factorial(k)//factorial(k-d) for k,d in zip(key,e))
   D[tuple(k-d for k,d in zip(key,e))]=q*fac
 return D
def bounds(S,*boxes):
 sizes=[]
 for axis,I in enumerate(boxes):
  n=max(k[axis] for k in S);T={}
  W=[[powB(k,n,i,*I) for k in range(n+1)] for i in range(n+1)] if I[0]!=I[1] else [[I[0]**k for k in range(n+1)]]
  sizes.append(len(W))
  for k,q in S.items():
   for j,row in enumerate(W):
    w=row[k[axis]]
    if w:
     z=(*k[:axis],j,*k[axis+1:]);T[z]=T.get(z,Lin())+q*w
  S=T
 vals=[S.get(k,Lin()).box(B) for k in product(*(range(n) for n in sizes))]
 return min(a for a,b in vals),max(b for a,b in vals)
zlo=F('3.63151');zhi=F('3.86287')
assert bounds(dd((0,0,0)),(0,0),(zlo,zlo),(0,0))[0]>0
assert bounds(dd((0,0,0)),(0,0),(zhi,zhi),(0,0))[1]<0
Z=Lin()
# All coefficients of z^7 H(t,z+A*t,z), including exact root relation on A7.
Q={}
def add(k,r,v):
 W=Q.setdefault(k,{})
 W[r]=W.get(r,Z)+v
for (i,h,k),q in H.items():
 for j in range(h+1):
  key=(i+j,j)
  add(key,7+h-j+k,Lin({name:v*comb(h,j) for name,v in q.items() if name!='A7'}))
  x=-q.get('A7',0)*comb(h,j)
  if x:
   for l in range(7):add(key,h-j+k+l,Lin({'A'+str(l):x,f'Err{l}_0':x}))
   add(key,h-j+k+7,Lin({'Err7_0':x}))
assert Q[0,0]=={} or not any(Q[0,0].values())
# Degree-one coefficients are E and D. Candidate path A=E/(-D).
def pair(a,b):return a[0]+b[0],a[1]+b[1]
def rang(x,y):
 S=[a*b for a in x for b in y];return min(S),max(S)
def normal(x,q):return rang(x,(q,q))
def rnd(x):
 # nearest dyadic toward 0, exact residual goes in interval remainder
 scale=1<<80;return F(int(x*scale),scale)
class Aff:
 def __init__(self,c=0,l=None,e=(F(0),F(0))):
  c=F(c);self.c=rnd(c);l=l or {};L={k:rnd(v) for k,v in l.items() if v}
  ri=sum((abs(v-L[k]) for k,v in l.items() if v),F(0))
  o=(e[0]+c-self.c-ri,e[1]+c-self.c+ri)
  den=1<<80
  self.e=(F((o[0]*den).__floor__(),den),F((o[1]*den).__ceil__(),den))
  self.l={k:v for k,v in L.items() if v}
 @classmethod
 def var(cls,key,x):
  l,u=x;return cls((l+u)/2,{key:(u-l)/2})
 def dev(self):
  r=sum(map(abs,self.l.values()));return pair((-r,r),self.e)
 def box(self):return pair((self.c,self.c),self.dev())
 def __add__(self,b):
  if not isinstance(b,Aff):b=Aff(b)
  c=dict(self.l)
  for k,v in b.l.items():c[k]=c.get(k,F(0))+v
  return Aff(self.c+b.c,c,pair(self.e,b.e))
 __radd__=__add__
 def __mul__(self,b):
  if not isinstance(b,Aff):return Aff(self.c*b,{k:v*b for k,v in self.l.items()},normal(self.e,b))
  c={k:b.c*v for k,v in self.l.items()}
  for k,v in b.l.items():c[k]=c.get(k,F(0))+self.c*v
  return Aff(self.c*b.c,c,pair(pair(normal(self.e,b.c),normal(b.e,self.c)),rang(self.dev(),b.dev())))
 __rmul__=__mul__
 def inv(self):
  s=self.c;D=self.dev();l,u=self.box()
  assert l>0 and s>0
  return Aff(1/s,{k:-v/s**2 for k,v in self.l.items()},pair(normal(self.e,-1/s**2),(F(0),max(abs(D[0]),abs(D[1]))**2/(s*s*l))))
def pol(V,z):
 p=Aff()
 for k in reversed(range(max(V)+1)):
  p=p*z+V.get(k,Aff())
 return p

T=(F(1,64),F(1,48)); kappa=F(4)
d=F(15,394); lo=zlo+(zhi-zlo)*F(31,32); hi=zhi
assert F(1,64)<=T[0]<T[1]<=F(1,40)
assert F(18,5)<lo<hi<F(17,4)
assert F(77633,20480)<lo+T[0]*F(167,16)
assert hi+T[1]*(F(977,80)+kappa*T[1])<F(682021,163840)
# Published exact previous edge31 lower residual on this same tail.
G=F(1541042856314808101605913689117873,1208925819614629174706176)
print("prior lower q(t,A)/t² and implied mean-value derivative budget",G,G/kappa,flush=True)
m=(lo+hi)/2; x=Aff.var('dz',(lo-m,hi-m)); V={n:Aff.var(n,lr) for n,lr in B.items()}
def ev(P):
 T={}
 for k,L in P.items():
  for j in range(k+1):
   T[j]=T.get(j,Z)+L*(comb(k,j)*m**(k-j))
 return pol({j:sum((V[n]*w for n,w in L.items()),Aff()) for j,L in T.items()},x)
D=ev(Q[1,1])*(-1); E=ev(Q[1,0])
assert D.box()[0]>0
A=E*D.inv()
assert A.box()[0]>0

# q(t,A+κt)/t² = -κD + sum_{k>=2,j} t^{k-2} Q_kj(z) (A+κt)^j.
n=max(k-2+j for k,j in Q if k>=2)
W=[[powB(k,n,i,*T) for k in range(n+1)] for i in range(n+1)]
controls=[]
for i in range(n+1):
 P={}
 for (k,j),S in Q.items():
  if k<2:continue
  for l in range(j+1):
   w=W[i][k-2+j-l]*comb(j,l)*kappa**(j-l)
   if not w:continue
   R=P.setdefault(l,{})
   for g,L in S.items():R[g]=R.get(g,Z)+L*w
 controls.append((pol({j:ev(S) for j,S in P.items()},A)+D*(-kappa)).box())
L=min(lo for lo,hi in controls)
print("high positive margin residual floor",L,flush=True)
assert L>0
assert 2<lo-d<hi-d<4 and F(167,16)+48*d+kappa/64>F(2,100)
def face(b,d):
 t=F(1,b);c=(48*t-1)*d+kappa*t/64;R={}
 for (i,j,k),q in H.items():
  for l in range(j+1):
   for u in range(j-l+1):
    for v in range(k+1):
     w=t**(i+l)*comb(j,l)*comb(j-l,u)*c**(j-l-u)*comb(k,v)*(-d)**(k-v)
     if not w: continue
     g=u+v
     R[l,g+7]=R.get((l,g+7),Z)+Lin({n:w*x for n,x in q.items() if n!='A7'})
     x=-w*q.get('A7',0)
     if x:
      for e in range(7):
       R[l,g+e]=R.get((l,g+e),Z)+Lin({'A'+str(e):x,f'Err{e}_0':x})
      R[l,g+7]=R.get((l,g+7),Z)+Lin({'Err7_0':x})
 return {key:L for key,L in R.items() if L}


R=face(2,d)
P={l:{g:L for (j,g),L in R.items() if j==l} for l in range(max(j for j,g in R)+1)}
U=pol({l:ev(S) for l,S in P.items()},A).box()[1]
print("low shifted actual-face residual ceiling",U,flush=True)
assert U<0
print("PASS cell31 r2 actual outer-face comparison by certified high κ/s surplus",flush=True)
