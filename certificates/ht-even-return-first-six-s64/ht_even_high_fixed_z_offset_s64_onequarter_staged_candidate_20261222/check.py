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
assert len(sys.argv)==3; assert sys.argv[2] in ("pilot","edge","block1","block2","block3")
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
T=(F(1,96),F(1,64))
J=64
# Both true candidate points are within the verified tilted high chart.
assert F(41,4)>8 and zlo>F(18,5)
assert zhi+(F(977,80)+F(1,4)-8)*T[1]<F(41,10)
assert F(2)<zlo<zhi<F(21,5) and T[1]<=F(1,64)
def cell_affine(I):
 z=Aff.var('z',I)
 P=[Aff(1)]
 for i in range(17):
  P.append(P[-1]*z)
 V={k:Aff.var(k,v) for k,v in B.items()}
 C0={ij:sum((P[k]*sum((V[n]*w for n,w in L.items()),Aff())
              for k,L in S.items() if L),Aff())
     for ij,S in Q.items() if ij!=(0,0)}
 D=C0[1,1]*(-1)
 E=C0[1,0]
 assert D.box()[0]>0
 A=E*D.inv()
 assert A.box()[0]>0
 return C0,D,A
def residual(C0,A,c):
 Ap=[Aff(1)]
 for _ in range(7):
  Ap.append(Ap[-1]*(A+c))
 S={}
 for (k,j),v in C0.items():
  if k>=2:
   S[k-2]=S.get(k-2,Aff())+v*Ap[j]
 return S
def tbox(S):
 n=max(S)
 controls=[sum((q*powB(k,n,i,*T) for k,q in S.items()),Aff()).box()
           for i in range(n+1)]
 return min(a for a,b in controls),max(b for a,b in controls)
lower=None
upper=None
cells={"pilot":(0,),"edge":(63,),"block1":range(1,22),"block2":range(22,43),"block3":range(43,63)}[sys.argv[2]]
for i in cells:
 I=(zlo+(zhi-zlo)*F(i,J),zlo+(zhi-zlo)*F(i+1,J))
 C0,D,A=cell_affine(I)
 # q(t,A)/t^2 contains no constant/linear source substitution errors:
 # q(0,*) cancels by exact perturbed root relation; q_t(0,A)=E-D*A=0.
 L=tbox(residual(C0,A,F(0)))[0]
 print(i,'positive lower-offset residual floor',L,flush=True)
 assert L>0
 # q(t,A+c)/t has exact linear-origin constant -c*D.
 c=F(1,4)
 Uterms={k+1:q for k,q in residual(C0,A,c).items()}
 Uterms[0]=(-c)*D
 U=tbox(Uterms)[1]
 print(i,'negative upper-offset residual ceiling',U,flush=True)
 assert U<0
 lower=L if lower is None else min(lower,L)
 upper=U if upper is None else max(upper,U)
print('exact common floors/ceilings',lower,upper,flush=True)
print('PASS finite high fixed-z A < Xi(s,z) < A+1/4 on selected cells and t in [1/96,1/64]',flush=True)
