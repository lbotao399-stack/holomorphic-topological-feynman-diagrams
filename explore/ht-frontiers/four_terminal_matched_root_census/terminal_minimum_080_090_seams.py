from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**128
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
M=730;J=86
mu=[F(comb(2*n,n),4**n) for n in range(M+J+16)]
QMAX=F(9,10); ratio=F(23,25)
assert QMAX*F(2*M+7,2*M+3)**2<ratio
tail=I(F((2*M+5)*(2*M+3),3)*QMAX**(M+1)/(1-ratio))[1]
@lru_cache(None)
def moment(i,q,d):
 x=I(0)
 for n in range(M,-1,-1):
  a=(2*n+1)*mu[n]*mu[n+i]
  if d:a*=F(2*n+3,3)
  x=add(mul(q,x),I(a))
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
  er=I(500*F(ba,S)*F(ab(X),S)**(J+1)/factorial(J+1))[1]
  out.append((res[0]-er,res[1]+er))
 return out

r=F(1,2**47)
slabs=[
 ['.8 .8125 -7.0385448 -6.8182788 .8260407 .8328016 .1292238 .1330727',
  '.8125 .825 -7.157552 -6.921295 .8315016 .8385288 .1277237 .1317563'],
 ['.825 .8375 -7.2873842 -7.0323707 .8372288 .8445563 .1260942 .1303379',
  '.8375 .85 -7.4301478 -7.1528304 .8432563 .850925 .1243155 .1288043'],
 ['.85 .8625 -7.5886231 -7.28435 .849625 .857684 .1223616 .1271393',
  '.8625 .875 -7.7665808 -7.42909 .856384 .8648937 .1201986 .1253224'],
 ['.875 .8875 -7.969304 -7.5898978 .8635937 .8726288 .1177807 .1233275',
  '.8875 .9 -8.2044916 -7.7706213 .8713288 .8809834 .1150437 .1211204']]
boxes=[tuple(map(F,s.split()[:6])) for G in slabs for s in G]

def mid(a):return F(a[0]+a[1],2*S)
def Rmat(DF):
 a,b,c,d=mid(DF[0][0]),mid(DF[1][0]),mid(DF[0][1]),mid(DF[1][1]);D=a*d-b*c
 assert D!=0
 return [[I(d/D),I(-b/D)],[I(-c/D),I(a/D)]]
C='''.8 -6.875078654030 .826690738295
.8125 -6.981744945168 .832151641533
.825 -7.097102018515 .837878817973
.8375 -7.222652866522 .843906340590
.85 -7.360325354684 .850274970391
.8625 -7.512647681176 .857033990247
.875 -7.683023148311 .864243694411
.8875 -7.876178686917 .871978828721
.9 -8.098934265556 .880333440570'''
for row in C.splitlines():
 t,v,z=map(F,row.split());k=t/(1+t);K=I(k)
 # Recenter twice using certified interval midpoints; only final contraction is a proof.
 for j in range(3):
  X,Z=I(v),I(z);F0=source(X,Z,K,0,1)
  R=Rmat([source(X,Z,K,0,2)[1:],source(X,Z,K,1,1)])
  Move=[mid(isum(mul(R[i][j],F0[j]) for j in range(2))) for i in range(2)]
  v-=Move[0];z-=Move[1]
 X,Z=I(v-r,v+r),I(z-r,z+r)
 faces=[b for b in boxes if t==b[0] or t==b[1]]
 assert len(faces)==(1 if t in [F('.8'),F('.9')] else 2)
 for _,_,va,vb,za,zb in faces:assert va<v-r<v+r<vb and za<z-r<z+r<zb
 if t==F('.8'): assert F('-6.9307028')<v-r<v+r<F('-6.53') and F('.815307')<z-r<z+r<F('.8278407')
 F0=source(I(v),I(z),K,0,1);DF=[source(X,Z,K,0,2)[1:],source(X,Z,K,1,1)];R=Rmat(DF)
 IM=[[add(I(int(i==j)),neg(isum(mul(R[i][l],DF[j][l]) for l in range(2)))) for j in range(2)] for i in range(2)]
 nrm=max(sum(ab(a) for a in row) for row in IM)
 eps=max(ab(isum(mul(R[i][j],F0[j]) for j in range(2))) for i in range(2))
 assert eps+F(nrm)*r<r*S and nrm<S
 print(t,'norm x1e9',(F(nrm,S)*10**9).__ceil__(),'residual x1e18',(F(eps,S)*10**18).__ceil__(),'phase x1e10',((v-r)*10**10).__floor__(),((v+r)*10**10).__ceil__(),'z x1e10',((z-r)*10**10).__floor__(),((z+r)*10**10).__ceil__(),flush=True)
print('PASS terminal finite-arm overlap seams')
