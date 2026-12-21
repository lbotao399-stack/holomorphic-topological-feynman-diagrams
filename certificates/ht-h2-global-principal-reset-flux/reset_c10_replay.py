import sys,numpy as np
import hashlib
assert hashlib.sha256(open(sys.argv[1], 'rb').read()).hexdigest() == '1a8231b5af8473a04f43aa63892391b33f9e6472bfae4d60571de35c8ebf7833'
assert hashlib.sha256(open(sys.argv[2], 'rb').read()).hexdigest() == '006c5ba8df2073f308756b924861fbd1e5a0afbe1beb3cd1b814ae18c38fe7e3' 
from fractions import Fraction as F
from math import factorial,comb,isqrt
from functools import lru_cache
from collections import defaultdict
from sympy.polys.domains import ZZ_I as Z
from sympy.polys.rings import ring
R,n,L,g=ring('n L g',Z)
rows=open(sys.argv[1]).readlines();assert int(rows[0])==6
@lru_cache(None)
def pow_ell(i,j,k):
 return (1+L)**(6-i)*(L+g)**k*(1+g*L)**(12-k)
P=R.zero
for row in rows[1:]:
 i,j,k,a,b=map(int,row.split())
 P+=Z(a,b)*(-1)**(j+k)*n**i*L**(j+k)*pow_ell(i,j,k)
div=L**10*(1-L)**5
P,r=P.div(div);assert not r
P0=R.from_dict({k:v for k,v in P.items() if k[-1]==0})
from sympy.polys.domains import QQ_I
RR,nn,LL=ring('n L',QQ_I)
C=sum((RR(QQ_I(F(a),F(b)))*nn**int(i)*LL**int(j) for i,j,a,b in (l.split() for l in open(sys.argv[2]))),RR.zero)
check=64*LL**2*(1+LL)**7*(1-nn)*C
assert {(i,j):QQ_I(int(v.x),int(v.y)) for (i,j,k),v in P0.items()}==dict(check)
P1=defaultdict(lambda:Z.zero)
for (i,j,k),v in P.items():
 for h in range(i+1):P1[h,j,k]+=v*comb(i,h)*(-1)**h
P1={K:v for K,v in P1.items() if v}
assert min(i+j for (i,j,k) in P1)==8

from math import lcm
R,r,j=ring('r j',QQ_I); I=QQ_I(0,1)
def bern(A):
 dims=tuple(int(A.degree(x))+1 for x in (r,j))
 den=lcm(*(int(c.x.denominator) for c in A.values()),*(int(c.y.denominator) for c in A.values()))
 P=np.zeros(dims+(2,),dtype=object)
 for key,c in A.items():P[key]=[int(c.x*den),int(c.y*den)]
 for ax,d in enumerate(dims):
  n=d-1
  G=np.array([[comb(i,k)*factorial(k)*factorial(n-k) if i>=k else 0 for k in range(d)] for i in range(d)],object)
  P=np.moveaxis(np.tensordot(G,P,axes=(1,ax)),0,ax)
  den*=factorial(n)
 return P,den
def split(A,ax):
 X=np.moveaxis(A,ax,0);n=len(X)-1
 L=np.empty_like(X);H=np.empty_like(X);S=1<<n
 L[0]=X[0]*S;H[n]=X[-1]*S
 for k in range(1,n+1):
  X=X[:-1]+X[1:]
  L[k]=X[0]*(1<<(n-k));H[n-k]=X[-1]*(1<<(n-k))
 return np.moveaxis(L,0,ax),np.moveaxis(H,0,ax),S
def mul(U,V):
 a=[x*y for x in U for y in V];return min(a),max(a)
def sqr(x,sg=0):
 D=10**25; b=x*D*D
 return F(isqrt(b.numerator//b.denominator)+sg,D)
def weight_int(a,b,k):return (b**(k+1)-a**(k+1))/(k+1)
def bound(A,den,box,mode):
 r,j=box; R0,R1=r; J0,J1=j
 h=(R0*J0,R1*J1)
 if mode=='A':
  X=(1+(1-R1)*J0,1+(1-R0)*J1);Y=j
  N=(1-R1,1-R0);L=h;k=0
 else:
  X=(1+(1-R1)*J0,1+(1-R0)*J1);Y=(F(1),F(1))
  N=(1-h[1],1-h[0]);L=r;k=0
 low,high=sqr(X[0]**2+Y[0]**2),sqr(X[1]**2+Y[1]**2,1)
 trap=(Y[0]/(high+X[1]),Y[1]/(low+X[0]))
 u=(F(int(np.min(A[...,0])),den),F(int(np.max(A[...,0])),den))
 v=(F(int(np.min(A[...,1])),den),F(int(np.max(A[...,1])),den))
 z=mul(u,trap);B=(z[0]+v[0],z[1]+v[1])
 # sqrt(Re(conjugate W)+|W|)/sqrt(2) / |W|^11
 star=(sqr((low+X[0])/2)/high**13,sqr((high+X[1])/2,1)/low**13)
 Q=mul(B,star)
 wt=(N[0]**3*sqr(N[0])*sqr(1-L[1])/(1+L[1])**15,
     N[1]**3*sqr(N[1],1)*sqr(1-L[0],1)/(1+L[0])**15)
 Q=mul(Q,wt)
 # Exact outward separable r^3.5 and j**k measures.
 J=weight_int(J0,J1,k)
 rw=(F(2,9)*(R1**4*sqr(R1)-R0**4*sqr(R0,1)),
     F(2,9)*(R1**4*sqr(R1,1)-R0**4*sqr(R0)))
 u,v=mul(Q,(J*max(F(0),rw[0]),J*rw[1]))
 return (u*10**12).__floor__(),(v*10**12).__ceil__()
def go(A,den,box,mode,depth):
 if depth==0:return bound(A,den,box,mode)
 ax=depth%2;U,V,S=split(A,ax);a,b=box[ax];c=(a+b)/2
 x,y=go(U,den*S,box[:ax]+((a,c),)+box[ax+1:],mode,depth-1)
 z,w=go(V,den*S,box[:ax]+((c,b),)+box[ax+1:],mode,depth-1)
 return x+z,y+w

d=int(sys.argv[3]);l,h=0,0
for mode in ('A','B'):
 P0,Pder=[sum((QQ_I(int(v.x),int(v.y))*r**(i+k-8)*j**(k if mode=='A' else i) for (i,k,e),v in P1.items() if e==t),R.zero) for t in (0,1)]
 X=1+(1-r)*j
 Y=j if mode=='A' else R.one
 Wc=X+I*Y
 Lam=r*Y
 A,den=bern(((Pder-3*Lam*P0)*(X-I*Y)+11*I*X*P0)*Wc**6)
 x,y=go(A,den*64,((F(0),F(1)),(F(0),F(1))),mode,d)
 print(mode,x,y,'/1e12',A.shape,flush=True);l+=x;h+=y
print('TOTAL',l,h,'/1e12',flush=True)

assert d == 8 and (l,h) == (-484610306369,-26233163162)
print("PASS: real c10 strictly negative", l, h, "units 1/(2*10**12)")
