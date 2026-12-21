import sys,numpy as np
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
pg=max(k for i,j,k in P1)
print('cut polynomial sizes',len(P),len(P1),'parameter degree',pg,flush=True)
def bern(mode):
 dims=(max(i+j-8 for i,j,k in P1)+1, max((j if mode=='A' else i) for i,j,k in P1)+1)
 A=np.zeros(dims+(pg+1,2),object)
 for (i,j,k),c in P1.items():A[i+j-8,j if mode=='A' else i,k]=[int(c.x)*1000**(pg-k),int(c.y)*1000**(pg-k)]
 den=64*1000**pg
 for ax,d in enumerate(dims):
  n=d-1;B=np.array([[comb(i,j)*factorial(j)*factorial(n-j) if i>=j else 0 for j in range(d)] for i in range(d)],object)
  A=np.moveaxis(np.tensordot(B,A,axes=(1,ax)),0,ax)
  den*=factorial(n)
 return A,den
def split(A,axis):
 B=np.moveaxis(A,axis,0);d=len(B)-1;C=np.empty_like(B);E=np.empty_like(B);S=1<<d
 C[0]=B[0]*S;E[d]=B[-1]*S
 for i in range(1,d+1):
  B=B[:-1]+B[1:];C[i]=B[0]*(1<<(d-i));E[d-i]=B[-1]*(1<<(d-i))
 return np.moveaxis(C,0,axis),np.moveaxis(E,0,axis),S
def root(v,up=0,s=10**24):
 z=v*s*s
 return F(isqrt(z.numerator//z.denominator)+up,s)
ceil=10**12
def bound(A,den,r,j,mode):
 a,b=r;c,d=j
 if mode=='A':ll,lh=a*c,b*d;nl,nh=1-b,1-a;y=c
 else:ll,lh=a,b;nl,nh=1-b*d,1-a*c;y=F(1)
 x=1+(1-b)*c
 W0=root(x*x+y*y)
 star=W0**5*root(W0)
 wt=nh**3*root(nh,1)*root(1-ll,1)/(1+ll)**15
 area=F(2,9)*(b**4*root(b,1)-a**4*root(a))*(d-c)
 # |X+iY| <= (12 max(|X|,|Y|)+5 min(|X|,|Y|))/12.
 al=np.abs(A[...,0]);be=np.abs(A[...,1])
 v=12*np.maximum(al,be)+5*np.minimum(al,be)
 s0=int(np.max(v[:,:,0]));ds=int(np.max(np.sum(v[:,:,1:],axis=2)))
 K=area*wt/F(12*den)/star
 return (K*s0*ceil).__ceil__(),(K*ds*ceil).__ceil__()
def go(A,den,box,mode,k):
 if not k:return bound(A,den,*box,mode)
 ax=k%2;U,V,Q=split(A,ax);a,b=box[ax];c=(a+b)/2
 M=go(U,den*Q,box[:ax]+((a,c),)+box[ax+1:],mode,k-1)
 N=go(V,den*Q,box[:ax]+((c,b),)+box[ax+1:],mode,k-1)
 return (M[0]+N[0],M[1]+N[1])
s0,sd=0,0;depth=int(sys.argv[3])
for mode in ('A','B'):
 A,den=bern(mode)
 t,u=go(A,den,((F(0),F(1)),(F(0),F(1))),mode,depth)
 print(mode,t,u,'/1e12',A.shape,flush=True);s0+=t;sd+=u
d=2*F(1,1000)+F(1,1000)**2
assert 1/(1-d)**6<F(1013,1000) and 1/(1-d)**6-1+F(3,1000)<F(16,1000)
er=F(16,1000)*F(s0,ceil)+F(1013,1000)*F(sd,ceil)
print('norm sums',s0,sd,'variation', (er*10**12).__ceil__(),'/1e12',flush=True)
if depth==8:
 assert (len(P),len(P1),pg)==(1813,1364,12)
 assert (s0,sd)==(209373309784,1280758890)
 assert (er*10**12).__ceil__()==4647381713
 low=47997041003-4647381713;high=102928082943+4647381713
 assert (low,high)==(43349659290,107575464656)
 assert low>0
 print('PASS: strict whole-reset real component bracket',low,high,'units (16*pi/1287000)*1e-12')
if depth==8:
 Tv=(1-F(1,1000))**(-3);Dv=(1-d)**(-6)
 assert Tv*Dv<F(1016,1000) and Tv*(Dv-1)+(Tv-1)<F(16,1000)
 sym=(F(16,1000)*s0+F(1016,1000)*sd).__ceil__()
 assert sym==4651223989 and 47997041003-sym==43345817014
