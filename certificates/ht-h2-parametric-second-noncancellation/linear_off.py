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
   n=comb(f,g)*(-1)**(f-g)*2**(g+20-a-e)
   for h in range(e+1):
    k=(a,h,g); v=n*comb(e,h)
    X,Y=T.get(k,(0,0));T[k]=(X+v*coeff[0],Y+v*coeff[1])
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
 ad=0 if D[0]<=0<=D[1] else min(map(abs,D))
 Dl=ad*r[0]; Dh=max(map(abs,D))*r[1]; pl,ph=1-Dh,1-Dl
 erlo,erhi=er
 # Projection of the real/imaginary vector onto the rational unit vector.
 al,be=F(12,13),F(5,13)
 ub0=be*(2-ph);ub1=al*Dl-be
 if ub1>=0:a=max(a,((ub0*pl+ub1*(1+erlo))/r[1])**2)
 db0=al*Dl+be;db1=be*m[0]*(2-ph);db2=al*Dl*m[0]-be*(1-m[0])
 if db2>=0:b=max(b,((db0*(1-2*m[1])+db1*pl+db2*(1-erhi))/r[1])**2)
 return a,b,(ub0,ub1),(db0,db1,db2)
E=F(1,10**20)
def weights(x,exp):
 a,b=x;assert exp==F(7,2)
 return F(2,9)*(b**4*(sqrt_floor(b)+F(1,10**18))-a**4*sqrt_floor(a))
rims=[]
def rim(A,den,box,kind,sg,ub,db,aa,bb):
 m,r,j=box
 bright=aa==0
 assert (aa>0)!=(bb>0)
 assert r[1]==1 and (j[0]==-1 or j[1]==1)
 A=A[:,::-1,::-1,:] if j[1]==1 else A[:,::-1,:,:]
 if bright:
  C0,C1=ub;C=(0,C0+C1,r[0]*(C1 if kind=='D' else C0))
 else:
  assert m[1]==F(1,2)
  A=A[::-1]
  C0,C1,C2=db;C=(2*C0,C1+C2,r[0]*(C2 if kind=='D' else C1))
 assert all(v>0 for v in C[1:]) and ((C[0]==0)==bright)
 dx=tuple(y-x for x,y in box)
 c=tuple(a*h for a,h in zip(C,dx))
 dims=tuple(d-1 for d in A.shape[:3]);K=F(0)
 W=[(a,b,5-a-b) for a in range(6) for b in range(6-a)]
 W=[k for k in W if all(x or not y for x,y in zip(c,k))]
 prov=[F(factorial(5),prod(factorial(j) for j in k))*prod(c[q]**k[q]/comb(dims[q],k[q]) for q in range(3)) for k in W]
 for i in product(*(range(d+1) for d in dims)):
  N0=abs(int(A[i+(0,)]));N1=abs(int(A[i+(1,)]))
  nu=12*max(N0,N1)+5*min(N0,N1)
  p=sum(value*prod(comb(j,l) for j,l in zip(i,k)) for k,value in zip(W,prov) if all(j>=l for j,l in zip(i,k)))
  if p: K=max(K,F(nu,12*den)/p)
  else: assert nu==0
 cc=[x for x in c if x];n=len(cc)
 knot=F(0)
 for bits in product((0,1),repeat=n):
  g=sum(x*b for x,b in zip(cc,bits));sign=(-1)**(n-sum(bits))
  knot+=sign*g**(n-1)*(sqrt_floor(g)+(F(1,10**18) if sign>0 else 0))
 integ=F(2**n,prod(range(1,2*n,2)))*knot/prod(v for v in C if v)
 assert integ>0
 wt=weights(m,F(7,2)) if bright else m[1]**3*(sqrt_floor(m[1])+F(1,10**18))
 norm=sqrt_floor(sqrt_floor((bb if bright else aa)**11,10**70),10**35)
 assert norm>0
 value=4*K*integ*wt/norm
 rims.append((bright,value))
 return value
def bound(A,den,box,kind,sg):
 m,r,j=box
 aa,bb,ub,db=denom2(kind,sg,m,r,j)
 if not aa*bb:return rim(A,den,box,kind,sg,ub,db,aa,bb)
 b=aa*bb
 root=sqrt_floor(sqrt_floor(b**11,10**70),10**35)
 assert root>0
 al=np.abs(A[...,0]);be=np.abs(A[...,1])
 am=12*np.maximum(al,be)+5*np.minimum(al,be)
 max_=int(np.max(am)); avg=F(int(np.sum(am)),prod(A.shape[:3]))
 wt=sqrt_floor(m[1])+F(1,10**18)
 U1=weights(m,F(7,2))*max_
 U2=(m[1]-m[0])*m[1]**3*wt*avg
 return 4*(r[1]-r[0])*(j[1]-j[0])*min(U1,U2)/(12*den)/root
def build(A,den,box,depth,kind,sg):
 if not depth:return bound(A,den,box,kind,sg)
 ax=(depth-1)%3
 U,V,S=split(A,ax)
 s,t=box[ax]; m=(s+t)/2
 return sum(build(W,den*S,box[:ax]+(p,)+box[ax+1:],depth-1,kind,sg) for W,p in [(U,(s,m)),(V,(m,t))])

import heapq
from itertools import count
box=((F(0),F(1,2)),(F(1,2),F(1)),(F(-1),F(1)))
serial=count(); heap=[]; S=10**12
def eval_(A,den,box,kind,sg):
 return (S*bound(A,den,box,kind,sg)).__ceil__()
def split0(X,ax):
 A,den,box,kind,sg=X
 U,V,T=split(A,ax);a,b=box[ax];m=(a+b)/2
 return [(W,den*T,box[:ax]+(p,)+box[ax+1:],kind,sg) for W,p in [(U,(a,m)),(V,(m,b))]]
def leaf(X):
 b=eval_(*X);heapq.heappush(heap,(-b,next(serial),X))
def init(X,depth):
 if depth==0:leaf(X);return
 for Y in split0(X,(depth-1)%3):init(Y,depth-1)
depth=int(sys.argv[2])
for kind,sg in product(('D','E'),(-1,1)):
 A,den=bern(kind,sg);init((A,den,box,kind,sg),depth)
M=-sum(x[0] for x in heap)
def head():
 yy=heapq.nsmallest(100,heap)
 print("upper/S",M,"leaves",len(heap),"top1/10/100",[-sum(z[0] for z in yy[:i]) for i in (1,10,100)],"top box",str(yy[0][-1][2:]),flush=True)
head()
target=72726816130000
count_steps=0
for step in range(int(sys.argv[3])):
 if M<target:break
 count_steps+=1
 v,_,X=heapq.heappop(heap)
 sizes=[b-a for a,b in X[2]]
 # Pick the split by the provably smallest sum of the children's bounds.
 children=[]
 for ax in range(3):
  Y=split0(X,ax); W=[eval_(*Z) for Z in Y]
  children.append((sum(W),ax,Y,W))
 V,ax,Y,W=min(children,key=lambda a:(a[0],-sizes[a[1]]))
 M+=v+V
 for b,Z in zip(W,Y):heapq.heappush(heap,(-b,next(serial),Z))
 if (step+1) in (100,200,400,450,500,550,600,800,1200,1600,2000,3000):head()
head()
print("STOP",count_steps,M,flush=True)
if depth==9 and int(sys.argv[3])==700:
 assert count_steps==700 and M==73309565366449 and len(heap)==2748
