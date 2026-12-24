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
C={k:[Lin({v:F(c) for v,c in z.items()}) for z in L] for k,L in enumerate(j['polys'])}
assert len(C)==8 and all(len(v)<=8-k for k,v in C.items())
assert all(l<=r for l,r in B.values())
assert set(B)=={k for L in C.values() for q in L for k in q}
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
for d in (1,2,3):
 for ids in combinations_with_replacement(range(3),d):
  key=tuple(ids.count(i) for i in range(3))
  I=bounds(dd(key),*X)
  A[key]=F(max(abs(x) for x in I).__ceil__())
  print(key,*map(float,I),"abs bound",A[key],flush=True)
  if key==(0,1,0): dh=F((-I[1]).__floor__())
print(dh)
Mt,Mh,My=(A[k] for k in ((1,0,0),(0,1,0),(0,0,1)))
Mtt,Mth,Mty,Mhh,Mhy,Myy=(A[k] for k in ((2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)))
Mttt,Mtth,Mtty,Mthh,Mthy,Mtyy,Mhhh,Mhhy,Mhyy,Myyy=(A[k] for k in ((3,0,0),(2,1,0),(2,0,1),(1,2,0),(1,1,1),(1,0,2),(0,3,0),(0,2,1),(0,1,2),(0,0,3)))
Lt,Ly=Mt/dh,My/dh
Ltt=(Mtt+2*Mth*Lt+Mhh*Lt**2)/dh
Lty=(Mty+Mth*Ly+Mhy*Lt+Mhh*Lt*Ly)/dh
Lttt=(Mttt+3*Mtth*Lt+3*Mthh*Lt**2+Mhhh*Lt**3+3*(Mth+Mhh*Lt)*Ltt)/dh
Ltty=(Mtty+Mtth*Ly+2*Mthy*Lt+2*Mthh*Lt*Ly+Mhhy*Lt**2+Mhhh*Lt**2*Ly+(Mhy+Mhh*Ly)*Ltt+2*(Mth+Mhh*Lt)*Lty)/dh
print('implicit derivative ceilings',*[q.__ceil__() for q in (Lt,Ly,Ltt,Lty,Lttt,Ltty)])
localLt=F(20);localLtt=F(42)
localLttt=(Mttt+3*Mtth*localLt+3*Mthh*localLt**2+Mhhh*localLt**3+3*(Mth+Mhh*localLt)*localLtt)/dh
print('bootstrap local third derivative',localLttt.__ceil__())
assert dh>0 and X[0][1]*Mt<delta*dh
tau=F(1,60000); eta=F(1,200000)
# Independent positive a1 and exact relation h_tt(0,z)=2 F from the signed second-order proof.
pr=BASE/'CRITICAL_FIRST_GAUGE_SECOND_ORDER.md'
lg=BASE/'root_second_certified.log'
aa=BASE/'a1_witness.log'
assert sha256(aa.read_bytes()).hexdigest()=="eac70a9d100f87b313a0ab3b085019dee0a126e41b78edb4bec147c56d06284f"
assert sha256(pr.read_bytes()).hexdigest()=='580003504b811bcb5bec9ad526619bf0cefdf3253d3466d1f9e3acbd52f675c0'
assert sha256(lg.read_bytes()).hexdigest()=='17b4248b9bb78cd2223a9f7398a509ac59469ecf60a04ab9022180f34858a9be'
a1lo,a1hi=map(F,('7.72149','19.58567'))
Flo,Fhi=map(F,('2.690','18.035'))
A0=F(2)*Flo-Ltty*eta
A1=F(2)*Fhi+Ltty*eta
assert tau<X[0][1]
assert Ltt*tau*tau/2<eta and Ltty*tau*tau/2<F(1)
assert zlo-2>eta and 5-zhi>eta
assert a1hi+Lty*eta+localLtt*tau<localLt and a1lo-Lty*eta-localLtt*tau>7
assert 0<A0-localLttt*tau<A1+localLttt*tau<localLtt
print('crossing maximum y deviation',float(Ltt*tau*tau/2))
print('bootstrapped h_tt lower upper',float(A0-localLttt*tau),float(A1+localLttt*tau))
print('minimum h_t in critical strip',float(a1lo-Lty*eta-localLtt*tau))
print('PASS explicit uniform lower count r:',tau.denominator)
