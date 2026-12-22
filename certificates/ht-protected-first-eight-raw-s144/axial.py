#!/usr/bin/env python3
"""Portable scalar-only onset proof: no installed project, paths, old tensors or quadrature."""
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import factorial,comb
from pathlib import Path
assert __debug__
import sys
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
a=Path(sys.argv[2]).read_bytes()
assert sha256(a).hexdigest()=='02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'
j=json.loads(a)
assert (j['tag'],j['degree'],j['normalization'])==('physical-even-path-aligned-affine-primitive-box',7,'10^28 r^-7 Q(r,rz,0)')
B={k:tuple(map(F,lr)) for k,lr in j['variables'].items()}
import sys
assert len(sys.argv) in (3,4)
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
from itertools import combinations_with_replacement
A={}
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
from itertools import combinations_with_replacement
A={}
eta=F(1,1600)
Z=Lin()
def dpoly(e):
 S={}
 for (i,h,j),q in H.items():
  if i!=e[0] or h<e[1] or j<e[2]:continue
  f=prod(factorial(k)//factorial(k-d) for k,d in zip((i,h,j),e))
  p=h-e[1]; m=j-e[2]
  S[p+7,m]=S.get((p+7,m),Z)+Lin({k:v*f for k,v in q.items() if k!='A7'})
  v=-q.get('A7',0)*f
  if v:
   for k in range(7):S[p+k,m]=S.get((p+k,m),Z)+Lin({'A'+str(k):v,f'Err{k}_0':v})
   S[p+7,m]=S.get((p+7,m),Z)+Lin({'Err7_0':v})
 return S
coords=((0,1,0),(1,0,0),(2,0,0),(1,1,0),(0,2,0),(3,0,0),(2,1,0),(1,2,0),(0,3,0))
DPS=list(map(dpoly,coords))
def early(I,B,eta):
 z=Aff.var('z',I);y=z+Aff.var('delta',(-eta,eta));P=[Aff(1)];Q=[Aff(1)]
 for _ in range(15):P.append(P[-1]*z)
 for _ in range(7):Q.append(Q[-1]*y)
 V={k:Aff.var(k,x) for k,x in B.items()}
 D,E,tt,th,hh,ttt,tth,thh,hhh=[sum((P[k]*Q[j]*sum((V[n]*w for n,w in L.items()),Aff()) for (k,j),L in S.items() if L),Aff()) for S in DPS]
 den=D*(-1);W=den.inv()
 v=E*W
 j=(tt+th*v*2+hh*v*v)*W
 k=(ttt+tth*v*3+thh*v*v*3+hhh*v*v*v+(th+hh*v)*j*3)*W
 d=(den*P[7].inv()).box()
 return [a.box() for a in (v,j,k)]+[d]
vals=[]
n=64
for i in range(n):
 I=zlo+(zhi-zlo)*F(i,n),zlo+(zhi-zlo)*F(i+1,n)
 vals.append(early(I,B,eta))
v0,j0,k0,d0=[(min(x[j][0] for x in vals),max(x[j][1] for x in vals)) for j in range(4)]
for j,I in enumerate((v0,j0,k0,d0)):print('base',j,*map(float,I),flush=True)
# Local tilted tube covers h=z+integral v, for putative 10<v<13.
N=144; T=(F(0),F(1,N)); tau=T[1]; eta=F(1,1200)
Ulo,Uhi,V=F(41,4),F(62,5),F(30)
tilt=(Ulo+Uhi)/2
assert len(sys.argv)==4 or len(sys.argv)==3
panel=0 if len(sys.argv)==3 else int(sys.argv[3]);assert 0<=panel<4
pLo=zlo+(zhi-zlo)*F(panel,4);pHi=zlo+(zhi-zlo)*F(panel+1,4)
X2=(pLo-(tilt-Ulo)*tau,pHi+(Uhi-tilt)*tau);Y2=(pLo-eta,pHi+eta)
def twist(S,a):
 U={}
 for (i,j,k),q in S.items():
  for l in range(j+1):
   key=(i+j-l,l,k)
   U[key]=U.get(key,Lin())+q*(comb(j,l)*a**(j-l))
 return U
def bb(e):
 return bounds(twist(dd(e),tilt),T,X2,Y2)
def pol(V,VP=(Ulo,Uhi)):
 out=[];n=len(V)-1
 for i in range(n+1):
  out.append(pair_all(rang(v,(w,w)) for j,v in enumerate(V) if (w:=powB(j,n,i,*VP))))
 return min(v[0] for v in out),max(v[1] for v in out)
def pair_all(L):
 out=(F(0),F(0))
 for q in L:out=pair(out,q)
 return out
one=bb((0,1,0)); m=-one[1];assert m>0
G=pol([bb((4,0,0)),normal(bb((3,1,0)),4),normal(bb((2,2,0)),6),normal(bb((1,3,0)),4),bb((0,4,0))])
J=pol([normal(bb((2,1,0)),6),normal(bb((1,2,0)),12),normal(bb((0,3,0)),6)])
K=pol([normal(bb((1,1,0)),4),normal(bb((0,2,0)),4)])
L=pair_all([G,rang(J,(0,V)),rang(normal(bb((0,2,0)),3),(0,V*V))])
c=max(map(abs,K))/m;M=max(map(abs,L))/m
print('signed damping',*map(float,K),'M',float(M))
c_plus=max(F(0),K[1])/m
assert c_plus*tau<1
majorant=1/(1-c_plus*tau)
print('positive damping majorant',str(majorant),float(majorant),flush=True)
drLo=majorant*(max(F(0),-k0[0])*tau+max(F(0),-L[0])*tau*tau/(2*m))
drHi=majorant*(max(F(0),k0[1])*tau+max(F(0),L[1])*tau*tau/(2*m))
jlo,jhi=j0[0]-drLo,j0[1]+drHi
print('bootstrap j,v',float(jlo),float(jhi),float(v0[0]-V*tau),float(v0[1]+V*tau))
assert Ulo<v0[0]-V*tau<v0[1]+V*tau<Uhi
assert 0<jlo<jhi<V
assert V*tau*tau/2<eta and zlo-eta>2 and zhi+eta<F(21,5)
print('exact displacement',str(V*tau*tau/2))
print('exact signed jlo jhi',str(jlo),str(jhi));print('PASS damped convexity cutoff',N,'panel',panel)
