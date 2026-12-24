from pathlib import Path
import sys,json,hashlib
from fractions import Fraction as F
from math import comb,factorial
from functools import lru_cache
from collections import defaultdict
class I:
 def __init__(self,a,b=None):self.a,self.b=F(a),F(a if b is None else b)
 def __add__(u,v):
  if not isinstance(v,I):v=I(v)
  return I(u.a+v.a,u.b+v.b)
 __radd__=__add__
 def __neg__(u):return I(-u.b,-u.a)
 def __sub__(u,v):return u+-v
 def __mul__(u,v):
  if not isinstance(v,I):v=I(v)
  a=[u.a*v.a,u.a*v.b,u.b*v.a,u.b*v.b];return I(min(a),max(a))
 __rmul__=__mul__
 def __pow__(u,n):
  if n==0:return I(1)
  return u*u**(n-1)
 def __truediv__(u,v):return u*F(1,v)
 def abs(u):return max(abs(u.a),abs(u.b))
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
Z0=I('0.2167150','0.2167154'); Z=Z0; Zm=I((Z.a+Z.b)/2); ze=(Z.b-Z.a)/2
L=[]
for u in json.loads(raw):
 V=defaultdict(F)
 for ((i,z,k),n,d) in u:V[i,z,k]+=F(n,d)
 L.append(V)
LK=[]; LZ=[]
for U in L:
 D=defaultdict(F); E=defaultdict(F)
 for (i,p,j),c in U.items():
  if j:
   D[i,p,j-1]+=j*c
   D[i+1,p,j]-=j*c
   D[i+1,p+1,j]-=j*c
  D[i+1,p,j]+=F(3,2)*c
  D[i+1,p+1,j]+=F(3,2)*c
  if p:
   E[i,p-1,j]+=p*c
   E[i+1,p-1,j+1]-=p*c
   E[i+1,p,j+1]-=p*c
  E[i+1,p,j+1]+=F(3,2)*c
 LK.append(D); LZ.append(E)
M=60
mu=[F(comb(2*n,n),4**n) for n in range(210)]
@lru_cache(None)
def moment(i,q,dk):
 def C(n):
  A=(2*n+1)*mu[n]
  return A*F(2*n+3,3) if dk else A
 h=0
 for n in range(M,-1,-1):h=h*q+C(n)*mu[i+n]
 return h
def H(X,K,a,dk=0,J=38):
 Q=(1+Z)*K
 assert Q.b<F(2,5)
 tail=F((2*M+3)*(2*M+5),3)*Q.b**(M+1)/(1-F(1,2))
 assert Q.b*F((2*M+7)**2,(2*M+3)**2)<F(1,2)
 bound=0; O=I(0)
 for j,U in enumerate((L,LK,LZ)[dk]):
  for (i,p,g),c in U.items():
   B=c*K**g*Z**p
   for l in range(min(a,j)+1):
    AA=B*comb(a,l)*F(factorial(j),factorial(j-l))*X**(j-l)
    bound+=AA.abs()
    for n in range(J+1):
     ii=i+a-l+n
     W=I(moment(ii,Q.a,dk),moment(ii,Q.b,dk)+tail)
     O+=AA*W*X**n/F(factorial(n)*(j+a-l+n+1))
 assert X.b<=0
 err=4*bound*X.abs()**(J+1)/factorial(J+1)
 return O+I(-err,err)


T=I('.102230425','.102230468')
K=I(T.a/(1+T.a),T.b/(1+T.b)); Km=I((K.a+K.b)/2); ke=(K.b-K.a)/2
xl,xr,xc=map(F,['-3.071263','-3.071253','-3.071258133']); X=I(xl,xr)
hkt=H(X,K,0,1); hxx=H(X,K,2); hz=H(X,K,0,2); hxz=H(X,K,1,2); hxk=H(X,K,1,1)
def box(Y,fac=10**10):return [(Y.a*fac).__floor__(),(Y.b*fac).__ceil__()]
print('Hk,Hxx,Hz,Hxz,Hxk',*[box(a) for a in (hkt,hxx,hz,hxz,hxk)],flush=True)
assert hxx.a>0 and hz.a>0
Z=Zm; e=hxz.abs()*ze+hxk.abs()*ke
Lx=H(I(xl),Km,1)+I(-e,e); Rx=H(I(xr),Km,1)+I(-e,e)
print('side Hx',box(Lx),box(Rx),flush=True)
assert Lx.b<0<Rx.a
Z=I(Z0.a)
hL=H(I(xc),Km,0)+I(-hkt.abs()*ke,hkt.abs()*ke)
Z=I(Z0.b)
hR=H(I(xc),Km,0)+I(-hkt.abs()*ke,hkt.abs()*ke)
xcSlope=H(I(xc),Km,1)+I(-hxk.abs()*ke,hxk.abs()*ke)
Rmin=hR.a-xcSlope.abs()*max(xc-xl,xr-xc)
print('lower z center; upper z minimum',box(hL),(10**10*Rmin).__floor__(),flush=True)
assert hL.b<0<Rmin
print('PASS intervening minimum fold chart')
