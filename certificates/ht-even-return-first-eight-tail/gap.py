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
D=(F(0),F(0,1))
for a,b,c,V in [(6,7,F(157,100),(F("11.12"),F("12.35"))),(7,8,F(145,100),(F("11.04"),F("12.29"))) ]:
 P,Q=({k:v for k,v in transformed(r,b).items() if k[2]==0 and v} for r in (a,b));W=diff(P,Q,c)
 ll,uu,con=None,None,None
 gap=None
 for i in range(4):
  I=(zlo+(zhi-zlo)*F(i,4),zlo+(zhi-zlo)*F(i+1,4))
  L=bounds(Q,(V[0],V[0]),I,D)[0]; U=bounds(Q,(V[1],V[1]),I,D)[1]
  C=bounds(W,V,I,D)[0]
  assert bounds(P,(F(13),F(13)),I,D)[1]<0
  derivative={(j-1,k,l):q*j for (j,k,l),q in P.items() if j}; M=max(map(abs,bounds(derivative,(F(11),F(13)),I,D))); print("gap",a,b,i,float(C/M),flush=True); gap=C/M if gap is None else min(gap,C/M)
  ll=L if ll is None else min(ll,L);uu=U if uu is None else max(uu,U); con=C if con is None else min(con,C)
  print(a,b,i,float(L),float(U),float(C),flush=True)
 assert ll>0>uu and con>0
 assert gap>F(1,40); print("gap min",a,b,gap,float(gap),flush=True)
 print('final',a,b,str(ll),str(uu),str(con),float(con),flush=True)

print('PASS exact fixed limiting gauge for counts 6,7,8')
