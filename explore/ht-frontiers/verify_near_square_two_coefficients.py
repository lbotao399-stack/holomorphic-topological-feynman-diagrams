from fractions import Fraction as F
from math import comb,isqrt,isqrt
def mul(a,b,n):
 out=[F(0)]*(n+1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):
   if i+j<=n:out[i+j]+=u*v
 return out
def ia(A,B):return A[0]+B[0],A[1]+B[1]
def sc(A,k):return tuple(sorted((k*A[0],k*A[1])))
def ii(A,B):return min(a*b for a in A for b in B),max(a*b for a in A for b in B)
def logI(q,n=32):
 x=(q-1)/(q+1); s=2*sum((x**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
 e=2*abs(x)**(2*n+1)/(F(2*n+1)*(1-x*x))
 return s-e,s+e
def atanI(x,n=32):
 s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
 t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return tuple(sorted((s,t)))
pi=ia(sc(atanI(F(1,5)),16),sc(atanI(F(1,239)),-4))
def integral(m,j,k):
 a=m*m; powers={a:3+j+k,(m+1)**2:1}
 if m>1:powers[(m-1)**2]=1
 n0=k+int(m>1)
 out=(F(0),F(0)); pole1=F(0)
 for b,o in powers.items():
  n=o-1
  z=[F(a*comb(n0,i)*(-b)**(n0-i)) if i<=n0 else F(0) for i in range(n+1)]
  for c,e in powers.items():
   if c==b:continue
   z=mul(z,[F((-1)**i*comb(e+i-1,i), (c-b)**(e+i)) for i in range(n+1)],n)
  pole1+=z[n]
  if b!=a:out=ia(out,sc(logI(F(isqrt(b),m)),-2*z[n]))
  for u in range(2,o+1):
   v=z[o-u]/F((u-1)*b**(u-1));out=ia(out,(v,v))
 assert pole1==0
 return out
N=20
I={}
for j in (1,2):
 for k in range(j+1):
  I[j,k]=(F(0),F(0))
  for m in range(1,N+1):I[j,k]=ia(I[j,k],integral(m,j,k))
def form(j,coeff,Dt,ct,Tail):
 z=(F(0),F(0))
 for k,v in enumerate(coeff):z=ia(z,sc(I[j,k],v))
 z=ia(z,(-Tail,Tail))
 return ia(ii(pi,z),sc(Dt,ct))

from math import factorial
A=(F(999,1000),F(1001,1000)); B=(F(999,1000),F(1001,1000)); R=(F(-5004,10000),F(-4996,10000)); Rp=(F(6,25),F(2,5));
def inv(I):
 assert I[0]*I[1]>0
 return (1/I[1],1/I[0])
def C(x):return (F(x),F(x))
def add(*xs):
 p=C(0)
 for t in xs:p=ia(p,t)
 return p
def mult(*xs):
 p=C(1)
 for t in xs:p=ii(p,t)
 return p
for j in (1,2):
 for k in range(j+1):
  e=F(4*factorial(k+1)*factorial(j+2),(3+2*j)*N**(3+2*j)*factorial(j+k+4))
  I[j,k]=ia(I[j,k],(F(0),e))
def cf(j,coeff):
 return mult(pi,add(*(mult(I[j,k],v) for k,v in enumerate(coeff))))
A2=mult(A,A)
c1=cf(1,[add(sc(A,-3),C(-1)),add(sc(A,6),C(1))])
c1d=cf(1,[C(-3),C(6)])
c2=cf(2,[add(sc(A2,6),sc(A,4),C(1)),sc(add(sc(A2,10),sc(A,5),C(1)),-3),sc(add(sc(A2,15),sc(A,5),C(1)),2)])
c2d=cf(2,[add(sc(A,12),C(4)),sc(add(sc(A,20),C(5)),-3),sc(add(sc(A,30),C(5)),2)])
L1=sc(add(sc(R,3),C(2)),F(-1,2))
L2=sc(add(mult(add(C(5),sc(A,9)),R),C(3),sc(A,6)),F(1,2))
C1=add(c1,mult(B,L1))
C2=add(c2,mult(B,L2))
d1=add(c1d,sc(mult(inv(B),L1),F(1,2)))
d2=add(c2d,sc(mult(inv(B),L2),F(1,2)),sc(mult(B,add(sc(R,9),C(6))),F(1,2)))
D=add(mult(d2,C1),sc(mult(C2,d1),-2))
E=mult(B,add(sc(mult(add(C(5),sc(A,9)),C1),F(1,2)),sc(C2,3)))
Z=add(D,mult(E,Rp))
J=mult(Z,inv(mult(C1,C1,C1)))
assert -F(826,1000)<C1[0]<C1[1]<-F(821,1000)
assert F(9,50)<J[0]<J[1]<F(23,50)
for r in [C1,C2,D,E,Z,J]:print(tuple(float(t) for t in r))

