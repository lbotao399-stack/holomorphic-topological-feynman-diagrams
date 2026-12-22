from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**96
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
M=84;J=24
mu=[F(comb(2*n,n),4**n) for n in range(M+J+16)]
QMAX=F(59,100); ratio=F(2,3)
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
  er=I(12*F(ba,S)*F(ab(X),S)**(J+1)/factorial(J+1))[1]
  out.append((res[0]-er,res[1]+er))
 return out

r=F(2,10**8)
slabs=[tuple(map(F,b)) for b in [('-1','-.9','.302','.326','.4274','.4330'),('-.9','-.8','.288','.316','.4225','.4297'),('-.8','-.7','.269','.303','.4152','.4250'),('-.7','-.65','.257','.285','.4106','.4178'),('-.65','-.6','.242','.274','.4043','.4129'),('-.6','-.55','.224','.261','.3961','.4068'),('-.55','-.5','.203','.245','.3852','.3990')]]
for v,z,k in [('-1','.319638181255','.432081578274'),('-.9','.30986968','.42867456'),('-.8','.29651749','.42380211'),('-.7','.27822526','.41664697'),('-.65','.26657387','.41175664'),('-.6','.25273136','.40556441'),('-.55','.23613462','.39752395'),('-.5','.21601154','.38673538')]:
 v,z,k=map(F,[v,z,k]); X=I(v); Z=I(z-r,z+r);K=I(k-r,k+r)
 faces=[b for b in slabs if v==b[0] or v==b[1]]
 assert len(faces)==(1 if v in [-1,F(-1,2)] else 2)
 for _,_,za,zb,ka,kb in faces:assert za<z-r<z+r<zb and ka<k-r<k+r<kb
 if v==-1: assert F('.309')<z-r<z+r<F('.348') and F('.430')<k-r<k+r<F('.439')
 C=source(X,I(z),I(k),0,1);DF=[source(X,Z,K,d,1) for d in [1,2]]
 mid=lambda a:F(a[0]+a[1],2*S)
 a,b,c,d=mid(DF[0][0]),mid(DF[1][0]),mid(DF[0][1]),mid(DF[1][1])
 D=a*d-b*c; assert D!=0
 R=[[I(d/D),I(-b/D)],[I(-c/D),I(a/D)]]
 IM=[[add(I(int(i==j)),neg(isum(mul(R[i][l],DF[j][l]) for l in range(2)))) for j in range(2)] for i in range(2)]
 nrm=max(sum(ab(a) for a in row) for row in IM)
 eps=max(ab(isum(mul(R[i][j],C[j]) for j in range(2))) for i in range(2))
 assert eps+F(nrm)*r<r*S and nrm<S
 h2=source(X,Z,K,0,2)[2]
 assert h2[1]<0
 print(v,'contraction x1e9',(F(nrm,S)*10**9).__ceil__(),'center x1e12',(F(eps,S)*10**12).__ceil__(),'Hxx x1e9',[(F(h2[0],S)*10**9).__floor__(),(F(h2[1],S)*10**9).__ceil__()],flush=True)
 print('t bounds x1e9',((k-r)/(1-k+r)*10**9).__floor__(),((k+r)/(1-k-r)*10**9).__ceil__(),flush=True)
print('PASS exact overlap seams of seven continuation slabs')
