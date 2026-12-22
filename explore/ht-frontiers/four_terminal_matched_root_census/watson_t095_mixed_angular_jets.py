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
xc=F('-3436304627526225215357100641310378920218191786404809746713/356811923176489970264571492362373784095686656000000000000')
zc=F('658680567199500306654417748165061271873721791022285197851/713623846352979940529142984724747568191373312000000000000')
r=F(1,2**56); d0=1-zc-r;d1=1-zc+r
e0=1/(39*d1);e1=1/(39*d0);w=F(1,10**12);dl=d0*(1-w);dh=d1*(1+w)
Z=I(1-dh,1-dl);K=I((1-e1*dh)/2,(1-e0*dl)/2)

xp=power(I(xc),J+3);ZP=power(Z,6);KP=power(K,6)
q=mul(add(I(1),Z),K)
assert q[1]<I(QMAX)[0]
@lru_cache(None)
def kern(i,j,d,Q):
 # Entire signed exponent sum evaluated at a point q endpoint BEFORE interval hulling.
 r=isum(div(mul(moment(i+n,(Q,Q),d),xp[n]),factorial(n)*(j+n+1)) for n in range(J+1))
 err=I(2000*abs(xc)**(J+1)/factorial(J+1))[1]
 return r[0]-err,r[1]+err
def src(d,m):
 co=[]
 for j,U0 in enumerate((L,LZ,LK)[d]):
  A={}
  for (i,z,k),u in U0.items(): A[i]=add(A.get(i,I(0)),mul(I(u),mul(ZP[z],KP[k])))
  co.append(A)
 ans=[]
 for a in range(m+1):
  out=I(0)
  for j,A in enumerate(co):
   for i,c in A.items():
    for l in range(min(j,a)+1):
     w=a-l
     kl=kern(i+w,j+w,d,q[0]); ku=kern(i+w,j+w,d,q[1])
     K0=kl[0],ku[1]
     C=mul(mul(c,xp[j-l]),I(comb(a,l)*F(factorial(j),factorial(j-l))))
     out=add(out,mul(K0,C))
  ans.append(out)
 return ans
L0=8;scale=10**18
for name,U,n in [('H',L,8),('Hz',LZ,7),('Hk',LK,7)]:
 mode={'H':0,'Hz':1,'Hk':2}[name]
 co=src(mode,n)
 print(name,[( (F(a,S)*scale).__floor__(), (F(b,S)*scale).__ceil__() ) for a,b in co],flush=True)
print('PASS exact angular phase jets on mixed delta box')

