from fractions import Fraction as F
from math import comb,isqrt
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
Dh=(F(8660254037844386,10**16),F(8660254037844387,10**16))
for q,c2 in [(1,[6,-25,21]),(2,[6,-20,14]),(3,[6,-15,9])]:
 Dt=(F(1),F(1)) if q==2 else Dh
 A=form(1,[-3,6-q],Dt,-F(1,4),F(8,25*N**5))
 B=form(2,c2,Dt,F(3,4),F(1,N**7))
 J=ii(B,tuple(sorted((1/A[0]**2,1/A[1]**2))))
 bounds={1:(255851,255852),2:(233839,233840),3:(223716,223717)}[q]
 assert A[1]<0 and B[0]>0
 assert F(bounds[0],100000)<J[0]<J[1]<F(bounds[1],100000)
 print(q,bounds,[float(a) for a in A],[float(a) for a in B],[float(a) for a in J])

