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
import sys
assert len(sys.argv)==3; assert sys.argv[2] in ("central","edges","interior")
eps=F(sys.argv[1]);assert eps>=0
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
delta=F(1,32)
X=((F(0),F(1,4096)),(zlo-delta,zhi+delta),(F(2),F(5)))
from itertools import combinations_with_replacement
A={}
from math import prod
# Work in coordinates (v,z,d), y=z-d, xi=v+4(z-z_lo)+b*d.
# Here b is the target root count; using b removes d from that root's h.
Z=Lin()
def power(P,n):
 Q={(0,0,0):F(1)}
 for _ in range(n):
  M={}
  for a,q in Q.items():
   for b,p in P.items():
    k=tuple(x+y for x,y in zip(a,b));M[k]=M.get(k,F(0))+q*p
  Q={k:v for k,v in M.items() if v}
 return Q
def transformed(r,b):
 U={};t=F(1,r)
 h={(1,0,0):t,(0,1,0):1+4*t,(0,0,0):-4*t*zlo,(0,0,1):b*t-1}
 y={(0,1,0):F(1),(0,0,1):F(-1)}
 HP=[power(h,k) for k in range(8)];YP=[power(y,k) for k in range(8)]
 for (i,j,k),q in H.items():
  q=q*t**i
  if not q:continue
  for (a,c,d),u in HP[j].items():
   for (aa,cc,dd),v in YP[k].items():
    K=(a+aa,c+cc+7,d+dd);g=u*v
    U[K]=U.get(K,Z)+Lin({x:g*w for x,w in q.items() if x!='A7'})
    if 'A7' in q:
     c0=-g*q['A7']
     U[K]=U.get(K,Z)+Lin({'Err7_0':c0})
     for l in range(7):
      L=(K[0],K[1]-7+l,K[2])
      U[L]=U.get(L,Z)+Lin({'A'+str(l):c0,f'Err{l}_0':c0})
 return U
def diff(A,B,c):return {k:A.get(k,Z)+B.get(k,Z)*(-c) for k in set(A)|set(B)}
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
# Same z and delta directions for both rows; v7 and v8 are independent.
D=(F(0),F(7,1224))
B0=B.copy()
def fromlin(l):
 return sum((Aff.var(k,B0[k])*w for k,w in l.items()),Aff())
def derivative(P,i):
 out={}
 for k,q in P.items():
  if k[i]:
   v=list(k); v[i]-=1
   out[tuple(v)]=q*k[i]
 return out
def linear_value(P,xyz):
 return sum((q*prod(x**k for x,k in zip(xyz,e)) for e,q in P.items() if q),Lin())
def nominal(l):
 return sum(v*(B0[k][0]+B0[k][1])/2 for k,v in l.items())
def anchored(P,boxes,row):
 # Subtract one exact affine primitive anchor and nominal first coordinate jet.
 # Directed Bernstein then encloses the complete residual, including
 # all uncertain-coefficient x coordinate products and higher derivatives.
 ctr=tuple((a+b)/2 for a,b in boxes)
 g=tuple(nominal(linear_value(derivative(P,i),ctr)) for i in range(3))
 W=dict(P)
 B['deterministic_unit']=(F(1),F(1))
 o=(0,0,0)
 l=linear_value(P,ctr)
 W[o]=W.get(o,Lin())+l*(-1)+Lin({'deterministic_unit':sum(m*x for m,x in zip(g,ctr))})
 for i,m in enumerate(g):
  e=tuple(int(j==i) for j in range(3))
  W[e]=W.get(e,Lin())+Lin({'deterministic_unit':-m})
 lo,hi=bounds(W,*boxes)
 jet=sum((Aff.var(k,(-((b-a)/2),(b-a)/2))*m
          for k,(a,b),m in zip((f'v{row}','common_z','common_delta'),boxes,g)),Aff())
 return fromlin(l)+jet+Aff(e=(lo,hi))
cells=(4,) if sys.argv[2]=='central' else ((0,7) if sys.argv[2]=='edges' else (1,2,3,5,6))
for i in cells:
 I=(zlo+(zhi-zlo)*F(i,8),zlo+(zhi-zlo)*F(i+1,8))
 print('CELL',i,flush=True)
 PVs={}
 for r,V in [(7,(F('11.12'),F('12.35'))),(8,(F('11.04'),F('12.29')))]:
  P=transformed(r,r); PV=derivative(P,0); PD=derivative(P,2)
  L=bounds(P,(V[0],V[0]),I,D)[0]
  U=bounds(P,(V[1],V[1]),I,D)[1]
  print(r,'upper root faces',L,U,flush=True)
  assert L>0>U
  M=bounds(PV,V,I,D)[1]
  print(r,'negative slope upper bound',M,flush=True)
  assert M<0
  PVs[r]=(PV,PD,V)
 a,b=7,8
 A=[]; N=[]
 for r in (a,b):
  PV,PD,V=PVs[r]
  A.append(anchored(PV,(V,I,D),r))
  N.append(anchored(PD,(V,I,D),r))
 C=A[0]*A[1]*F(-37,10) + N[1]*A[0]*(-1) + N[0]*A[1]
 lo,hi=C.box()
 print('direct shared response numerator enclosure',lo,hi,flush=True)
 assert hi<0
 assert F(2709,100000)-F(47,10)*D[1]==F(3227,15300000)>0
print('PASS stage',sys.argv[2],'r7/r8 differential gap loss derivative < 47/10 on exact cells',cells,flush=True)
