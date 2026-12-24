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
delta=F(1,32)
X=((F(0),F(1,4096)),(zlo-delta,zhi+delta),(F(2),F(5)))
from itertools import combinations_with_replacement
A={}
from math import prod
def heatW(t,w):
 S={}
 for (i,h,j),q in H.items():
  for k in range(h+1):
   n=j+k;S[0,0,n]=S.get((0,0,n),Lin())+q*(t**i*comb(h,k)*w**(h-k))
 return S
def lim15(t):
 S={}
 for (i,h,k),q in H.items():
  for j in range(h+1):
   n=j+k;S[0,n,n*0]=S.get((0,n,0),Lin())+q*(t**i*comb(h,j)*(15*t)**(h-j))
 return bounds(S,(0,0),(zlo,zhi),(0,0))[1]
W=F(1,100); Y=(F(203,50),F(33,8))
assert F('3.86287')+(F(977,80)+F(1,4))/48 < Y[1]
for r in range(1,8):
 P=heatW(F(1,r),W)
 pure=bounds(P,(0,0),(0,0),(0,0))[0]
 short=bounds(P,(0,0),(0,0),Y)[0]
 print(r,'pure and short upper divider exact lower controls',pure,short,flush=True)
 assert pure>0 and short>0
print('PASS rows 1 to 7 early upper divider signs on [4.06,4.125]',flush=True)
