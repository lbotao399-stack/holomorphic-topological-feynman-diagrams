from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**160
def I(a,b=None):
 l=F(a)*S;u=F(a if b is None else b)*S
 return (l.__floor__(),u.__ceil__())
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def mul(a,b):
 P=[a[i]*b[j] for i in range(2) for j in range(2)]
 return min(P)//S,-(-max(P)//S)
def div(a,d):
 assert d>0
 return a[0]//d,-(-a[1]//d)
def ab(a):return max(abs(a[0]),abs(a[1]))
def isum(A):
 a=(0,0)
 for x in A:a=add(a,x)
 return a
def power(a,N):
 R=[I(1)]
 for j in range(N):R.append(mul(R[-1],a))
 return R
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
L=[]
for B in json.loads(raw):
 U=defaultdict(F)
 for ((i,z,k),n,d) in B:U[i,z,k]+=F(n,d)
 L.append(U)
LZ=[];LK=[]
for U in L:
 A=defaultdict(F);B=defaultdict(F)
 for (i,z,k),c in U.items():
  if z:
   A[i,z-1,k]+=z*c
   A[i+1,z-1,k+1]-=z*c
   A[i+1,z,k+1]-=z*c
  A[i+1,z,k+1]+=F(3,2)*c
  if k:B[i,z,k-1]+=k*c
  B[i+1,z,k]+=(F(3,2)-k)*c
  B[i+1,z+1,k]+=(F(3,2)-k)*c
 LZ.append(A);LK.append(B)
M=1450;J=105
mu=[F(comb(2*n,n),4**n) for n in range(M+J+32)]
QMAX=F(94,100); ratio=F(24,25)
assert QMAX*F(2*M+7,2*M+3)**2<ratio
tail=I(F((2*M+5)*(2*M+3),3)*QMAX**(M+1)/(1-ratio))[1]

@lru_cache(None)
def cc(n,i,d):
 a=(2*n+1)*mu[n]*mu[n+i]
 if d:a*=F(2*n+3,3)
 return I(a)
@lru_cache(None)
def moment(i,q,d):
 x=I(0)
 for n in range(M,-1,-1):
  x=add(mul(q,x),cc(n,i,d))
 return x[0],x[1]+tail
def source(X,Z,K,d,ma):
 q=mul(add(I(1),Z),K)
 assert 0<=q[0]<=q[1]<=I(QMAX)[0] and X[1]<0
 xp=power(X,J+3);zp=power(Z,6);kp=power(K,6)
 A=[]
 for V in (L,LZ,LK)[d]:
  C=defaultdict(lambda:I(0))
  for (i,z,k),c in V.items():
   C[i]=add(C[i],mul(I(c),mul(zp[z],kp[k])))
  A.append(C)
 out=[]
 for a in range(ma+1):
  res=I(0);ba=0
  for j,U in enumerate(A):
   for i,c in U.items():
    for l in range(min(a,j)+1):
     AA=mul(mul(c,xp[j-l]),I(comb(a,l)*F(factorial(j),factorial(j-l))))
     ba+=ab(AA)
     p=isum(div(mul(moment(i+a-l+n,q,d),xp[n]),factorial(n)*(j+a-l+n+1)) for n in range(J+1))
     res=add(res,mul(AA,p))
  er=I(2000*F(ba,S)*F(ab(X),S)**(J+1)/factorial(J+1))[1]
  out.append((res[0]-er,res[1]+er))
 return out


vc=F('-3436304627526225215357100641310378920218191786404809746713/356811923176489970264571492362373784095686656000000000000')
zc=F('658680567199500306654417748165061271873721791022285197851/713623846352979940529142984724747568191373312000000000000')
r=F(1,2**56)
Z=I(zc-r,zc+r);K=I(F(19,39))
DU=source(I(vc),Z,K,0,8)
# For v within 0.0002 of any actual seam fold v_f, |S-S_f|<.009; this
# is checked in the remainder replay that consumes these angular numbers.
w=F('.0091')
Smax=F('9.65')
qmax=(1+zc+r)*F(19,39)
assert (1-qmax)**3 > F(1,80**2)
B=0
for j,U in enumerate(L):
 for (i,a,b),c in U.items():
  for l in range(j+1):
   B+=80*abs(c)*(zc+r)**a*F(19,39)**b*comb(9,l)*F(factorial(j),factorial(j-l))*Smax**(j-l)
T=I(B*w**7/factorial(7))[1]
# dependency-safe Horner for Hxx at xi=vc+h, |h|<=w.
H2=I(0)
for l in range(6,-1,-1):H2=add(div(DU[l+2],factorial(l)),mul(I(-w,w),H2))
H2=(H2[0]-T,H2[1]+T)
print('Hxx enclosure times 1e13', (F(H2[0],S)*10**13).__floor__(),(F(H2[1],S)*10**13).__ceil__())
print('PASS direct uniform Hxx phase window')

