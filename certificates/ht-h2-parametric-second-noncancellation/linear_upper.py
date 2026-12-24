import numpy as np,sys
from math import comb,factorial,isqrt,prod
from fractions import Fraction as F
from itertools import product
P=list(open(sys.argv[1])); M=int(P[0]); P=[tuple(map(int,l.split())) for l in P[1:]]
def bern():
 T={}
 for a,b,c,re,im in P:
  for k in range(c+1):
   K=(a,b,k); v=comb(c,k)*(-1)**(c-k)*2**(k+18-b)
   X,Y=T.get(K,(0,0));T[K]=(X+v*re,Y+v*im)
 dims=tuple(max(k[j] for k in T)+1 for j in range(3))
 A=np.zeros(dims+(2,),object)
 for k,v in T.items():A[k]=v
 den=2**(M+18)
 for ax,d in enumerate(dims):
  n=d-1; mat=np.array([[comb(i,k)*factorial(k)*factorial(n-k) if k<=i else 0 for k in range(d)] for i in range(d)],object)
  A=np.moveaxis(np.tensordot(mat,A,axes=(1,ax)),0,ax)
  den*=factorial(n)
 return A,den
def split(A,ax):
 B=np.moveaxis(A,ax,0); n=len(B)-1
 L=np.empty_like(B);R=np.empty_like(B)
 L[0]=B[0]*(1<<n); R[n]=B[-1]*(1<<n)
 for j in range(1,n+1):
  B=B[:-1]+B[1:]
  L[j]=B[0]*(1<<(n-j));R[n-j]=B[-1]*(1<<(n-j))
 return np.moveaxis(L,0,ax),np.moveaxis(R,0,ax),1<<n
def sqrt_floor(x,B=10**20):
 n=x*B*B;return F(isqrt(n.numerator//n.denominator),B)
E=F(1,10**20)
def weights(x,n):
 a,b=x
 return F(2,2*n+1)*(b**n*(sqrt_floor(b)+E)-a**n*sqrt_floor(a))
def sqlo(x):return 0 if x[0]<=0<=x[1] else min(x[0]**2,x[1]**2)
def upper5half(a):
 return a**5*(sqrt_floor(a)+E)
rims=[]
def rim(A,den,box,ul):
 w,L,D=box
 assert w[1]==1 and L[1]==F(1,2) and (D[0]==-1 or D[1]==1)
 if D[1]==1:A=A[::-1,::-1,::-1,:]
 else:A=A[::-1,::-1,:,:]
 amin=(L[0],F(2),w[0]*L[0]**2*(1+min(map(abs,D))))
 assert min(amin)>0
 dx=tuple(b-a for a,b in box)
 c=tuple(a*h for a,h in zip(amin,dx))
 dims=tuple(d-1 for d in A.shape[:3]); K=F(0)
 W=[(a,b,5-a-b) for a in range(6) for b in range(6-a)]
 # Exact Bernstein coefficient of S^5 in cell-relative oriented variables.
 prov=[F(factorial(5),prod(factorial(j) for j in k))*prod(c[q]**k[q]/comb(dims[q],k[q]) for q in range(3)) for k in W]
 for i in product(*(range(d+1) for d in dims)):
  nu=abs(int(A[i+(0,)]))+abs(int(A[i+(1,)]))
  p=sum(value*prod(comb(j,l) for j,l in zip(i,k)) for k,value in zip(W,prov) if all(j>=l for j,l in zip(i,k)))
  if p:K=max(K,F(nu,den)/p)
  else:assert nu==0
 knot=F(0)
 for bits in product((0,1),repeat=3):
  g=sum(x*b for x,b in zip(c,bits));sg=(-1)**(3-sum(bits))
  knot+=sg*g*g*(sqrt_floor(g)+(E if sg>0 else 0))
 integ=F(8,15)*knot/prod(amin)
 assert integ>0
 # For a rim denominator retain the exact S^-1/2 dependence.
 norm=ul**5*sqrt_floor(ul)
 result=4*w[1]**3*(sqrt_floor(w[1])+E)*L[1]*(sqrt_floor(L[1])+E)*K*integ/norm
 rims.append((K,result,dims))
 return result
def bound(A,den,box):
 w,L,D=box
 sD=sqlo(D); SD=max(d*d for d in D)
 ul=1-L[1]*(1-sD)
 u2=ul**2+sD
 vl=(1-2*L[1])+L[0]*(1-w[1])+w[0]*L[0]**2*(1-SD)
 v2=vl**2+L[0]**2*sD*(1-w[1])**2
 if not v2:return rim(A,den,box,ul)
 b=u2*v2
 root=sqrt_floor(sqrt_floor(b**11))
 if root==0: # sqrt_floor at the intermediate stage cannot encode arbitrarily tiny scales.
  root=sqrt_floor(sqrt_floor(b**11,10**70),10**35)
 assert root>0
 N=int(np.max(np.abs(A[...,0])+np.abs(A[...,1])))
 M=int(np.sum(np.abs(A[...,0])+np.abs(A[...,1])))
 U1=weights(w,4)*weights(L,2)*F(N,den)
 wt=w[1]**3*(sqrt_floor(w[1])+E)*L[1]*(sqrt_floor(L[1])+E)
 U2=(w[1]-w[0])*(L[1]-L[0])*wt*F(M,den*prod(A.shape[:3]))
 return 4*(D[1]-D[0])*min(U1,U2)/root
def build(A,den,box,depth):
 if not depth:return bound(A,den,box)
 ax=(depth-1)%3
 U,V,S=split(A,ax);a,b=box[ax];m=(a+b)/2
 return sum(build(W,den*S,box[:ax]+(p,)+box[ax+1:],depth-1) for W,p in [(U,(a,m)),(V,(m,b))])
box=((F(0),F(1)),(F(0),F(1,2)),(F(-1),F(1)))
A,den=bern();depth=int(sys.argv[2]); out=build(A,den,box,depth)
print('shape',A.shape,'cells',2**depth,'rim',len(rims),flush=True)
print('rim uppers scaled 1e8',[ (x*10**8).__ceil__() for k,x,d in rims],flush=True)
print('TOTAL upper scaled 1e8',(out*10**8).__ceil__(),flush=True)
if depth==12:
 assert len(rims)==2
 assert [(x*10**8).__ceil__() for k,x,d in rims]==[15783709,25567045]
 assert (out*10**8).__ceil__()==1822492966
