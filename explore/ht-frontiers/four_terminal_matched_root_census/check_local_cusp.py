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
c=tuple(map(F,['-1.478890277','.336726185','.437828608']))
r=F(1,10**8);X0=tuple(I(a-r,a+r) for a in c)
BC=source(*(I(a) for a in c),0,2)
A0=source(*X0,0,3);AZ=source(*X0,1,2);AK=source(*X0,2,2)
DF=[A0[1:],AZ,AK] # columns; rows order H,H_xi,H_xixi
R0=[['-18.18536','155.35832','-159.58726'],['10.826374','-18.760275','0'],['2.387226','-6.41418','0']]
R=[[I(a) for a in row] for row in R0]
mat=[[add(I(int(i==j)),neg(isum(mul(R[i][l],DF[j][l]) for l in range(3)))) for j in range(3)] for i in range(3)]
nrm=max(sum(ab(x) for x in row) for row in mat)
res=[isum(mul(R[i][j],BC[j]) for j in range(3)) for i in range(3)]
eps=max(ab(x) for x in res)
def printI(u,p):
 return (F(u[0],S)*p).__floor__(),(F(u[1],S)*p).__ceil__()
print('DF columns scaled 1e9',[[printI(x,10**9) for x in u] for u in DF],flush=True)
print('center residual radius bound 1e12, contraction norm 1e9',(F(eps,S)*10**12).__ceil__(),(F(nrm,S)*10**9).__ceil__(),flush=True)
assert eps+F(nrm)*r < r*S and nrm<S
D=add(mul(AZ[0],AK[1]),neg(mul(AK[0],AZ[1])))
print('H_xixixi and unfolding determinant scaled 1e9',printI(A0[3],10**9),printI(D,10**9),flush=True)
assert AZ[0][0]>0 and A0[3][1]<0 and D[1]<0
print('PASS nondegenerate real cusp contraction')
