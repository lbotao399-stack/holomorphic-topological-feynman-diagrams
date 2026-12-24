import numpy as np,sys
from math import comb,factorial,isqrt,prod
from fractions import Fraction as F
from itertools import product
P=list(open(sys.argv[1])); M=int(P[0]); P=[tuple(map(int,l.split())) for l in P[1:]]
# lower core r<=1/2, m<=1/2 and j in [-1,1].
def bern(kind,sg):
 T={}
 for a,b,c,re,im in P:
  e=b+c-10; f=c if kind=='D' else b
  coeff=(re*sg**(b if kind=='D' else c), im*sg**(b if kind=='D' else c))
  for g in range(f+1):
   k=(a,e,g)
   n=comb(f,g)*(-1)**(f-g)*2**(g+20-a-e)
   X,Y=T.get(k,(0,0));T[k]=(X+n*coeff[0],Y+n*coeff[1])
 dims=tuple(max(k[j] for k in T)+1 for j in range(3))
 A=np.zeros(dims+(2,),object)
 for k,v in T.items():A[k]=v
 den=2**(M+20)
 for axis,d in enumerate(dims):
  n=d-1; mat=np.array([[comb(i,k)*factorial(k)*factorial(n-k) if k<=i else 0 for k in range(d)] for i in range(d)],object)
  A=np.moveaxis(np.tensordot(mat,A,axes=(1,axis)),0,axis)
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
def add(x,y):return x[0]+y[0],x[1]+y[1]
def ng(x):return -x[1],-x[0]
def mul(x,y):
 v=[a*b for a in x for b in y];return min(v),max(v)
def sqlo(x):return 0 if x[0]<=0<=x[1] else min(x[0]**2,x[1]**2)
def sqrt_floor(x,B=10**18):
 n=x*B*B;return F(isqrt(n.numerator//n.denominator),B)
def denom2(kind,sg,m,r,j):
 one=(F(1),F(1)); sign=(F(sg),F(sg))
 D,E=(sign,j) if kind=='D' else (j,sign)
 D2=(F(1),F(1)) if kind=='D' else (sqlo(D),max(x*x for x in D))
 er=mul(r,E)
 u_re=mul(D,add(one,er));u_im=ng(add(E,mul(r,D2)))
 v_re=ng(mul(D,add(one,ng(mul(m,add(one,er))))))
 v_im=add(mul(add(one,ng(m)),E),ng(mul(mul(m,r),D2)))
 a=sqlo(u_re)+sqlo(u_im);b=sqlo(v_re)+sqlo(v_im)
 return max(a,F(1,4))*max(b,F(1,16))
def weights(x,exp):
 # Exact integral of z^(7/2) over a positive interval, outward root bounds.
 a,b=x; assert exp==F(7,2)
 aa=sqrt_floor(a);bb=sqrt_floor(b)+F(1,10**18)
 return F(2,9)*(b**4*bb-a**4*aa)
def bound(A,den,box,kind,sg):
 m,r,j=box
 mult=4*weights(m,F(7,2))*(r[1]-r[0])*(j[1]-j[0])
 # |P| <= max Bernstein Manhattan norm (integer coefficients).
 am=np.abs(A[...,0])+np.abs(A[...,1])
 numerator=int(np.max(am)); average=F(int(np.sum(am)),prod(A.shape[:3]))
 upper_w=m[1]**3*(sqrt_floor(m[1])+F(1,10**18))
 elem=4*(m[1]-m[0])*(r[1]-r[0])*(j[1]-j[0])*upper_w
 b=denom2(kind,sg,m,r,j)
 # |u v|^(11/2)= (|u|^2 |v|^2)^(11/4).
 root=sqrt_floor(b**11)
 root=sqrt_floor(root)
 assert root>0
 return min(mult*numerator,elem*average)/den/root
def build(A,den,box,depth,kind,sg):
 if not depth:return bound(A,den,box,kind,sg)
 ax=(depth-1)%3
 U,V,S=split(A,ax)
 s,t=box[ax]; m=(s+t)/2
 return sum(build(W,den*S,box[:ax]+(p,)+box[ax+1:],depth-1,kind,sg) for W,p in [(U,(s,m)),(V,(m,t))])
box=((F(0),F(1,2)),(F(0),F(1,2)),(F(-1),F(1)))
depth=int(sys.argv[2]);out=F(0)
for kind,sg in product(('D','E'),(-1,1)):
 A,den=bern(kind,sg); g=build(A,den,box,depth,kind,sg); out+=g
 ceil=(g*10**8).__ceil__()
 print(kind,sg,A.shape,ceil,flush=True)
print("TOTAL upper scaled 1e8", (out*10**8).__ceil__(),flush=True)
if depth==11:assert (out*10**8).__ceil__()==6266045101
