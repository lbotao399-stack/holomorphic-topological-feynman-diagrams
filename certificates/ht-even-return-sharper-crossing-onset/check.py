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
X=((F(0),F(1,1600)),(zlo-delta,zhi+delta),(F(2),F(5)))
from itertools import combinations_with_replacement
A={}
for d in (1,2,3,4):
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

def plus(*x):return (sum(p[0] for p in x),sum(p[1] for p in x))
def scale(q,c):return (q[0]*c,q[1]*c) if c>=0 else (q[1]*c,q[0]*c)
def join(x,y):
 t=[a*b for a in x for b in y];return min(t),max(t)
def iv(x):assert x[0]*x[1]>0;return 1/x[1],1/x[0]
def pw(x,k):
 if k==0:return (F(1),F(1))
 y=(F(1),F(1))
 for _ in range(k):y=join(y,x)
 return y
def base_scaled(M):
 T={}
 for (i,h,j),q in M.items():
  if i:continue
  n=h+j
  l=Lin({k:v for k,v in q.items() if k!='A7'})
  T[n+7]=T.get(n+7,Lin())+l
  c=q.get('A7',0)
  for k in range(7):
   if c:T[n+k]=T.get(n+k,Lin())+Lin({'A'+str(k):-c})
 return T
def bnd(S,I):
 n=max(S)
 R=[sum((q*powB(k,n,j,*I) for k,q in S.items()),Lin()).box(B) for j in range(n+1)]
 return min(x[0] for x in R),max(x[1] for x in R)
# Tight basepoint correlation: eliminate A7 at the limiting root before interval evaluation.
eta=F(1,100000);sc=zhi**7
part=[(0,1,0),(1,0,0),(1,1,0),(0,2,0),(3,0,0),(2,1,0),(1,2,0),(0,3,0)]
polys=[base_scaled(dd(e)) for e in part]
arr=[]
for i in range(64):
 I=(zlo+(zhi-zlo)*F(i,64),zlo+(zhi-zlo)*F(i+1,64))
 J=[bnd(P,I) for P in polys]
 D,E=J[:2];assert D[1]<0
 a=scale(join(E,iv(D)),-1)
 for j,e in enumerate(part):
  if j<2:continue
  am=sc*eta*A[e[0],e[1],e[2]+1]
  J[j]=plus(J[j],(-am,am))
 _,_,th,hh,ttt,tth,thh,hhh=J
 v=plus(a,(-Lty*eta,Lty*eta))
 d2=plus((F('5.38'),F('36.07')),(-Ltty*eta,Ltty*eta))
 d3=scale(join(plus(ttt,scale(join(tth,v),3),scale(join(thh,pw(v,2)),3),join(hhh,pw(v,3)),scale(join(plus(th,join(hh,v)),d2),3)),iv(D)),-1)
 arr.append((v,d2,d3))
for j in range(3):
 print('initial local bound',j+1,min(float(x[j][0]) for x in arr),max(float(x[j][1]) for x in arr))
U,V,W=F(13),F(42),F(12000)
K4=((A[4,0,0]+4*A[3,1,0]*U+6*A[2,2,0]*U**2+4*A[1,3,0]*U**3+A[0,4,0]*U**4)
  +6*(A[2,1,0]+2*A[1,2,0]*U+A[0,3,0]*U**2)*V+3*A[0,2,0]*V**2
  +4*(A[1,1,0]+A[0,2,0]*U)*W)/dh
print('K4',float(K4))
coef=4*(A[1,1,0]+A[0,2,0]*U)/dh
const=K4-coef*W
print('K4 linear constants',float(const),float(coef))
from hashlib import sha256
assert sha256((BASE/'root_second_certified.log').read_bytes()).hexdigest()=='17b4248b9bb78cd2223a9f7398a509ac59469ecf60a04ab9022180f34858a9be'
assert sha256((BASE/'CRITICAL_FIRST_GAUGE_SECOND_ORDER.md').read_bytes()).hexdigest()=='580003504b811bcb5bec9ad526619bf0cefdf3253d3466d1f9e3acbd52f675c0'
P0,Q0,R0=[(min(x[j][0] for x in arr),max(x[j][1] for x in arr)) for j in range(3)]
w=max(map(abs,R0)); tau=F(1,1700)
assert X[0][1]*Mt<delta*dh and tau<X[0][1] and Ly<1
assert Ltty*tau*tau/2<1
assert V*tau*tau/2<eta
assert zlo-eta>2 and 5-zhi>eta
assert w+K4*tau<W
assert 0<Q0[0]-w*tau-K4*tau*tau/2<Q0[1]+w*tau+K4*tau*tau/2<V
assert 0<P0[0]-V*tau<P0[1]+V*tau<U
print('crossing maximum y deviation',str(V*tau*tau/2),float(V*tau*tau/2))
print('bootstrap h_tt strict lower',float(Q0[0]-w*tau-K4*tau*tau/2))
print('bootstrap h_t strict lower',float(P0[0]-V*tau))
print('PASS full sharper onset',tau.denominator)
