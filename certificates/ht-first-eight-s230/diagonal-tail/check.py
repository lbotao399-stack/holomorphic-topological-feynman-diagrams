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
assert len(sys.argv)==2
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
# H(t, h, y) -> H(t, z+q*t, z+q*t), normalized by z^7
# after substituting the perturbed limiting-root relation for A7.
q=F(73,6)
T=(F(1,240),F(1,230))
J=32
assert F(0)<q-8 and F(18,5)<zlo and zhi+(q-8)*T[1]<F(41,10)
assert 2<zlo and zhi+q*T[1]<F(21,5) and T[1]<F(1,64)
Z=Lin()
R={}
def add(e,l):
 R[e]=R.get(e,Z)+l
for (i,h,k),c in H.items():
 deg=h+k
 for n in range(deg+1):
  v=comb(deg,n)*q**n
  z=deg-n
  t=i+n
  add((t,z+7,0),Lin({a:u*v for a,u in c.items() if a!='A7'}))
  old=-v*c.get('A7',0)
  if old:
   for j in range(7):
    add((t,z+j,0),Lin({'A'+str(j):old,'Err'+str(j)+'_0':old}))
   add((t,z+7,0),Lin({'Err7_0':old}))
assert not any(l for (t,z,_),l in R.items() if t==0)
Q={(t-1,z,0):k for (t,z,_),k in R.items() if t and k}
assert Q and min(t for t,z,_ in Q)==0
U=None
for j in range(J):
 I=(zlo+(zhi-zlo)*F(j,J),zlo+(zhi-zlo)*F(j+1,J))
 a,b=bounds(Q,T,I,(F(0),F(0)))
 print(j,'normalized diagonal upper control',b,flush=True)
 assert b<0
 U=b if U is None else max(U,b)
print('strict maximum upper control',U,flush=True)
assert zhi+q/230<F(19579,5000)
print('PASS finite diagonal cap q=73/6 on t in [1/240,1/230]',flush=True)
