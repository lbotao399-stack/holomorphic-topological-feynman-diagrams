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
assert len(sys.argv)==3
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
# Both rows at SAME raw source; use target (b=7) tilt for each.
a,b=6,7
D=(F(7,300),F(7,204)); V=(F('11.12'),F('12.35'))
P,Q=transformed(a,b),transformed(b,b)
assert 2<zlo-D[1]<zhi-D[0]<F(33,8)
assert V[0]+b*D[0]>b*F(1,100)
stages={'block1': (1, 2, 3, 4, 5), 'block2': (6, 7, 8, 9, 10), 'block3': (11, 12, 13, 14, 15), 'block4': (16, 17, 19, 20), 'block5': (21, 22, 23, 24, 25), 'block6': (26, 27, 28, 29, 30), 'block7': (31,)}
cells=stages[sys.argv[2]]
for i in cells:
 z=(zlo+(zhi-zlo)*F(i,32),zlo+(zhi-zlo)*F(i+1,32))
 print('CELL',i,flush=True)
 L=bounds(Q,(V[0],V[0]),z,D)[0]
 U=bounds(Q,(V[1],V[1]),z,D)[1]
 print('opposite physical target bracket signs',L,U,flush=True)
 assert L>0>U
 Qv={(j-1,k,l):c*j for (j,k,l),c in Q.items() if j}
 M=bounds(Qv,V,z,D)[1]
 print('target upper derivative maximum',M,flush=True)
 assert M<0
 R=diff(P,Q,F(157,100))
 C=bounds(R,V,z,D)[0]
 print('shared same-source contrast lower',C,flush=True)
 assert C>0
print('PASS s48 enlarged tail disjoint remainder stage',': same-source r6/r7 positive contrast on exact cells',cells,flush=True)
