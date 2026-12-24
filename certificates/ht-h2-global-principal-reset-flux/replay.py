import sys,numpy as np
from fractions import Fraction as F
from math import comb,factorial,isqrt,lcm
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I as Z
Q=[(int(i),int(j),Z(F(a),F(b))) for i,j,a,b in (l.split() for l in open(sys.argv[1]))]
R,r,j=ring('r j',Z);I=Z(0,1)
# Q(1-t,lambda), with exact corner order five.
P={}
for n,L,z in Q:
 for k in range(n+1):P[k,L]=P.get((k,L),Z.zero)+z*comb(n,k)*(-1)**k
P={key:v for key,v in P.items() if v}
assert min(i+j for i,j in P)==5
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
  N=(1-R1,1-R0);L=h;k=2
 else:
  X=(1+(1-R1)*J0,1+(1-R0)*J1);Y=(F(1),F(1))
  N=(1-h[1],1-h[0]);L=r;k=1
 low,high=sqr(X[0]**2+Y[0]**2),sqr(X[1]**2+Y[1]**2,1)
 trap=(Y[0]/(high+X[1]),Y[1]/(low+X[0]))
 u=(F(int(np.min(A[...,0])),den),F(int(np.max(A[...,0])),den))
 v=(F(int(np.min(A[...,1])),den),F(int(np.max(A[...,1])),den))
 z=mul(u,trap);B=(z[0]+v[0],z[1]+v[1])
 # sqrt(Re(conjugate W)+|W|)/sqrt(2) / |W|^11
 star=(sqr((low+X[0])/2)/high**11,sqr((high+X[1])/2,1)/low**11)
 Q=mul(B,star)
 wt=(N[0]**3*sqr(N[0])*sqr(1-L[1])/(1+L[1])**8,
     N[1]**3*sqr(N[1],1)*sqr(1-L[0],1)/(1+L[0])**8)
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
d=int(sys.argv[2]);l,h=0,0
for mode in ('A','B'):
 P0=sum((z*r**(k+L-5)*j**(L if mode=='A' else k) for (k,L),z in P.items()),R.zero)
 Wc=1+(1-r)*j+I*(j if mode=='A' else 1)
 A,den=bern(P0*Wc**5)
 x,y=go(A,den,((F(0),F(1)),(F(0),F(1))),mode,d)
 print(mode,x,y,'/1e12',A.shape,flush=True);l+=x;h+=y
print('TOTAL',l,h,'/1e12',flush=True)
if d==10:assert (l,h)==(47997041003,102928082943)
