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
delta=F(2,25)
X=((F(0),F(1,400)),(zlo-delta,zhi+delta),(F(2),F(5)))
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
tau=F(1,64);T=(F(0),tau); Y=(F(2),F(21,5)); X=(F(18,5),F(41,10))
alpha=F(8)
def twist(S,a):
 U={}
 for (i,j,k),q in S.items():
  for l in range(j+1):
   key=(i+j-l,l,k)
   U[key]=U.get(key,Lin())+q*(comb(j,l)*a**(j-l))
 return U
def tb(e,X0=X,Y0=Y,T0=T):return bounds(twist(dd(e),alpha),T0,X0,Y0)
for x in X:
 v=tb((0,0,0),(x,x))
 print('face',str(x),*map(float,v))
m=F((-tb((0,1,0))[1]).__floor__())
for k in ((1,0,0),(0,1,0),(0,0,1),(0,2,0)):
 print('derivative',k,*map(float,tb(k)))
axis=bounds(H,T,(Y[1],Y[1]),(Y[1],Y[1]))
print('axis',*map(float,axis))
def sup(e):return F(max(map(abs,tb(e))).__ceil__())
Mt,My,Mty,Mth,Mhy=(sup(e) for e in ((1,0,0),(0,0,1),(1,0,1),(1,1,0),(0,1,1)))
Lt,Ly=Mt/m,My/m
Q=(Mty+Mth*Ly+Mhy*Lt)/m
print('m Lt Ly ratio left',m,*map(float,(Lt,Ly,Q*tau,X[0]-Y[0]+tau*(alpha-Lt))))
L=tb((0,0,0),(X[0],X[0])); R=tb((0,0,0),(X[1],X[1]))
assert L[0]>0>R[1] and axis[1]<0
assert tb((1,0,0))[0]>0 and tb((0,1,0))[1]<0 and tb((0,0,1))[1]<=0 and tb((0,2,0))[1]<0
assert Q*tau<1
left=X[0]-Y[0]+tau*min(F(0),alpha-Lt)
assert left>0 and X[0]+tau*alpha<Y[1]
print('exact one-sided correction',str(Q*tau))
print('exact raw count lower at y=2',str(left))
print('PASS all s>r>=64')
# Eliminate upper alternatives independently on the same enlarged affine model.
Yfull=(F(2),F(5))
tail={(i,6-j,k):q for (i,j,k),q in twist(dd((0,1,0)),alpha).items()}
tv=bounds(tail,T,(F(0),1/(Y[1]-alpha*T[1])),Yfull)
print('upper physical tail derivative certificate',float(tv[1]))
# Axis derivative beyond y=4.2, with x=y-8t >=4.075.
def axispoly():
 d={}
 for (i,j,k),q in H.items():
  if j+k:d[i,j+k-1,0]=d.get((i,j+k-1,0),Lin())+q*(j+k)
 return d
ax=bounds(axispoly(),T,(Y[1],Yfull[1]),(0,0))
print('far axis derivative',float(ax[1]))
assert tv[1]<0 and ax[1]<0
print('tail and far-axis gates PASS')
