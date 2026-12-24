import sys,numpy as np
from fractions import Fraction as F
from math import factorial,comb,isqrt,lcm
from functools import lru_cache
from collections import defaultdict
from sympy.polys.domains import ZZ_I as Z
from sympy.polys.rings import ring
R,n,L,g=ring('n L g',Z)
C0=open(sys.argv[1]).readlines();assert int(C0[0])==6
P0=[tuple(map(int,l.split())) for l in C0[1:]]
C1=open(sys.argv[2]).readlines();C1den=int(C1[0])
P1=[tuple(map(int,l.split())) for l in C1[1:]]
den=lcm(64,C1den)
md=max(i for i,j,k,a,b in P0+P1)
ed=max(k for i,j,k,a,b in P0+P1)
assert md<=10 and 9<=ed<=14
@lru_cache(None)
def sh(i,k):return (1+L)**(md-i)*(L+g)**k*(1+g*L)**(ed-k)
def source(rows,D,at0=False):
 P=R.zero
 for i,j,k,a,b in rows:
  c=Z(a,b)*(-1)**(j+k)*(den//D)
  P+=c*n**i* (L**(j+2*k)*(1+L)**(md-i) if at0 else L**(j+k)*sh(i,k))
 P,r=P.div(L**10*(1-L)**5);assert not r
 return P
A=source(P0,64,True);B=source(P1,C1den,False)-A
from sympy.polys.domains import QQ_I as G
RR,nn,LL=ring('n L',G)
C=sum((RR(G(F(a),F(b)))*nn**int(i)*LL**int(j) for i,j,a,b in (l.split() for l in open(sys.argv[3]))),RR.zero)
check=den*LL**2*(1+LL)**(md+1)*(1-nn)*C
assert {(i,j):G(int(v.x),int(v.y)) for (i,j,k),v in A.items()}==dict(check)
def reflect(P):
 Q=defaultdict(lambda:Z.zero)
 for (a,b,k),v in P.items():
  for j in range(a+1):Q[j,b,k]+=v*comb(a,j)*(-1)**j
 Q={key:v for key,v in Q.items() if v}
 assert min(i+j for i,j,k in Q)==8
 return Q
A=reflect(A);B=reflect(B);pg=max(k for i,j,k in B)
print('sources/degree',len(A),len(B),md,ed,pg,flush=True)
dd=den*1000**pg
def bern(mode):
 keys=set(A)|set(B)
 dims=(max(i+j-8 for i,j,k in keys)+1,max(j if mode=='A' else i for i,j,k in keys)+1)
 P=np.zeros(dims+(pg+2,2),object)
 for key,c in A.items():
  i,j,k=key;assert not k
  P[i+j-8,j if mode=='A' else i,0]=[int(c.x)*1000**pg,int(c.y)*1000**pg]
 for (i,j,k),c in B.items():P[i+j-8,j if mode=='A' else i,k+1]=[int(c.x)*1000**(pg-k),int(c.y)*1000**(pg-k)]
 den0=dd
 for ax,d in enumerate(dims):
  q=d-1;T=np.array([[comb(i,j)*factorial(j)*factorial(q-j) if i>=j else 0 for j in range(d)] for i in range(d)],object)
  P=np.moveaxis(np.tensordot(T,P,axes=(1,ax)),0,ax);den0*=factorial(q)
 return P,den0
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
 wt=nh**3*root(nh,1)*root(1-ll,1)/(1+ll)**(9+md)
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

s0,sd=0,0;depth=int(sys.argv[4])
for mode in ('A','B'):
 Arr,Den=bern(mode);t,u=go(Arr,Den,((F(0),F(1)),(F(0),F(1))),mode,depth)
 print(mode,t,u,'/1e12',Arr.shape,flush=True);s0+=t;sd+=u
h=F(1,1000);ab=F(1001,1000);f=F(1)+F(3,2)*h
X=F(3,2)*h+ab*h;Y=h*f+h
D=X*(2+X)+F(3,4)*((1+X)*Y+X)
Mp=F(1)/(1-h)**5;Np=F(1)/(1-D)**6
assert D<F(85,10000) and Mp*Np<F(106,100)
er=F(6,100)*F(s0,ceil)+F(106,100)*F(sd,ceil)
print('norm sums',s0,sd,'variation',(er*10**12).__ceil__(),'/1e12',flush=True)
if depth==8:
 assert (md,ed,pg)==(6,12,12)
 assert (s0,sd)==(209373309784,4741226843)
 z=(er*10**12).__ceil__()
 assert z==17588099041
 assert (47997041003-z,102928082943+z)==(30408941962,120516181984)
 assert F(6,100)*F(s0,ceil)+F(106,100)*F(3,100)<F(47997041003,ceil)
