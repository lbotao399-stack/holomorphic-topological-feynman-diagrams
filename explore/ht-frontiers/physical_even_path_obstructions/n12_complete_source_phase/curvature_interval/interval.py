import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial
from itertools import product
raw=Path(sys.argv[1]).read_bytes();print('coefficient input SHA',hashlib.sha256(raw).hexdigest())
C=[tuple(map(F,v)) for v in json.loads(raw)['coefficients']]
def add(*X):return tuple(sum(x[j] for x in X) for j in (0,1))
def times(X,c):return tuple(sorted(v*c for v in X))
def mul(A,B):
 x=[a*b for a,b in product(A,B)];return min(x),max(x)
def div(A,B):assert B[0]*B[1]>0;return mul(A,(1/B[1],1/B[0]))
def sg(A):return 1 if A[0]>0 else -1 if A[1]<0 else 0
M=[F(1)]+[F(0)]*7
for _ in range(4):M=[sum(M[j]*F(comb(k,j),k-j+1) for j in range(k+1)) for k in range(8)]
M=[v/2**k for k,v in enumerate(M)]
M=[sum(comb(k,j)*(-1)**(k-j)*M[j] for j in range(k+1)) for k in range(8)]
assert M[:3]==[1,0,F(1,12)]
def bern_weight(n,i,k,a,b):
 return sum(F(comb(k,h)*comb(i,h),comb(n,h))*a**(k-h)*(b-a)**h for h in range(min(i,k)+1))

def D(a,b,l,u,Ylo,Yhi):
 nz=ny=7-a-b
 W=[[bern_weight(nz,i,j,l,u) for j in range(nz+1)] for i in range(nz+1)]
 T=[[bern_weight(ny,i,j,Ylo,Yhi) for j in range(ny+1)] for i in range(ny+1)]
 Z=[]
 for wi in W:
  for ti in T:
   Z.append(add(*(times(C[j],sum(comb(j,e)*F(factorial(e),factorial(e-a))*F(factorial(j-e),factorial(j-e-b))*M[j-e]*wi[e-a]*ti[j-e-b] for e in range(a,j-b+1))) for j in range(a+b,8))))
 return min(x[0] for x in Z),max(x[1] for x in Z)
def go(gl,gu,N):
 rec=[]
 for i in range(N):
  a=gl+(gu-gl)*i/N;b=gl+(gu-gl)*(i+1)/N
  Ylo,Yhi=1/b,1/a
  l,u=F(9),F(13)
  assert sg(D(0,0,l,l,Ylo,Yhi))==1 and sg(D(0,0,u,u,Ylo,Yhi))==-1
  a0,b0=l,u
  for _ in range(14):
   mid=(a0+b0)/2
   if sg(D(0,0,mid,mid,Ylo,Yhi))==1:a0=mid
   else:b0=mid
  l=a0;a0,b0=l,u
  for _ in range(14):
   mid=(a0+b0)/2
   if sg(D(0,0,mid,mid,Ylo,Yhi))==-1:b0=mid
   else:a0=mid
  u=b0
  Gz,Gy,Gzz,Gzy,Gyy=[D(d,e,l,u,Ylo,Yhi) for d,e in [(1,0),(0,1),(2,0),(1,1),(0,2)]]
  W=times(div(Gy,Gz),-1)
  K=times(div(add(Gyy,times(mul(Gzy,W),2),mul(Gzz,mul(W,W))),Gz),-1)
  C=mul((2*Ylo**3,2*Yhi**3),add(mul((Ylo,Yhi),K),times(W,2),(F(-2),F(-2))))
  rec.append({'g':(a,b),'z':(l,u),'G_z':Gz,'z_y':W,'z_yy':K,'curvature':C})
 return rec
a,b,N=F(sys.argv[2]),F(sys.argv[3]),int(sys.argv[4])
R=go(a,b,N)
lo=min(x['curvature'][0] for x in R);hi=max(x['curvature'][1] for x in R)
print('curvature certificate',float(lo),float(hi));assert hi<0
Path('interval_receipt.json').write_text(json.dumps([{k:list(map(str,v)) for k,v in x.items()} for x in R],indent=2)+'\n')
