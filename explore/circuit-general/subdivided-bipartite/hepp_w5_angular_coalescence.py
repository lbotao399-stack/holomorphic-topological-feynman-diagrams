from itertools import combinations
from math import prod
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
import sympy as S
import odd_three_point as otp
import gutil
E=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1)]
n=5;q=F(17,2);ax=2;cr=9;v=range(10);bits=5
W={0:0,9:0};W.update({j:1<<(bits*(j-1)) for j in range(1,9)})
PM=1<<(8*bits);RM=8*PM
C0=0;AA=S.Matrix([[int(i==a)-int(i==b) for a,b in E] for i in range(1,6)])
@lru_cache(None)
def det(m):
 a=[list(r) for r in m];d=1;s=1
 for j in range(len(a)-1):
  c=next((i for i in range(j,len(a)) if a[i][j]),None)
  if c is None:return 0
  if c!=j:a[j],a[c]=a[c],a[j];s=-s
  z=a[j][j]
  for i in range(j+1,len(a)):
   for k in range(j+1,len(a)):a[i][k]=(z*a[i][k]-a[i][j]*a[j][k])//d
   a[i][j]=0
  d=z
 return s*a[-1][-1]
def detm(M):return det(tuple(tuple(int(k) for k in r) for r in M.tolist()))
tr=tuple(AA.rref()[1]);ct=tuple(j for j in v if j not in tr)
CY=[]
for j in ct:
 row=[0]*10;row[j]=1
 for i,z in zip(tr,-AA[:,tr].inv()*AA[:,j]):row[i]=int(z)
 CY.append(row)
C=S.Matrix(CY)
def cd(js):return detm(C[:,js])
def mul(A,B):
 out={}
 for e,a in A.items():
  for f,b in B.items():
   k=e+f;out[k]=out.get(k,0)+a*b
 return {k:v for k,v in out.items() if v}
def acc(A,B,d=1):
 for k,w in B.items():A[k]=A.get(k,0)+d*w
U={}
Y={i:{} for i in v}
SA=S.Matrix([[2,0,1],[0,0,0],[1,1,0],[-2,0,0],[1,0,-1]])
for tr in combinations(v,5):
 if cr not in tr:continue
 BT=AA[:,tr]
 if not detm(BT):continue
 k=sum(W[i] for i in v if i not in tr)
 U[k]=1
 Bx=BT.inv()*SA
 for i,a in zip(tr,Bx.tolist()):
  for j,z in enumerate(a):
   if z:Y[i][k+(0,PM,RM)[j]]=int(z)
@lru_cache(None)
def num(a,b):
 P={}
 for p in combinations(range(9),4):
  c=cd((*p,a))*cd((*p,b))
  if c:
   k=sum(W[i] for i in p);P[k]=P.get(k,0)+c
 return P
def pairs(t):
 if not t:yield ()
 else:
  a=t[0]
  for j,b in enumerate(t[1:],1):
   for p in pairs(t[1:j]+t[j+1:]):yield ((min(a,b),max(a,b)),)+p
def wick(A):
 R={}
 for P in pairs((*A,ax)):
  B={0:1};diag=False
  for e,f in P:
   if e==f:
    assert e==ax and not diag
    diag=True
    BB=dict(U);acc(BB,{e+W[ax]:-c for e,c in num(e,f).items()})
   else:BB={z:-s for z,s in num(e,f).items()}
   B=mul(B,BB)
  if not diag:B={e+W[ax]:c for e,c in B.items()}
  acc(R,B)
 return {k:w for k,w in R.items() if w}
import numpy as np
RAD=[8]*8;RAD[ax-1]=9
CW=[prod(RAD[:j]) for j in range(8)]
def compress(e):return sum((e>>(bits*j)&31)*w for j,w in enumerate(CW))
D=np.zeros(prod(RAD),dtype=np.int64);bound=0
for A0 in combinations(range(1,9),4):
 A=(*A0,cr);B=tuple(i for i in range(1,9) if i not in A0)
 k=cd(A)*cd((cr,*B))*(-1)**sum(x>y for x in A for y in B)
 if not k:continue
 R=wick(A)
 if not R:continue
 Q={0:1}
 for i in sorted(B,key=lambda k:len(Y[k])):Q=mul(Q,Y[i])
 H={}
 for e,v0 in Q.items():
  ex=e//PM;pc=ex%8;rc=ex//8
  assert pc+rc<=4
  z=e%PM
  H[z]=H.get(z,0)+v0*(3600//((pc+1)*(rc+1)))
 H={e:v for e,v in H.items() if v}
 print('Wick nonzero basis',A,'wick',len(R),'hol',len(H),flush=True)
 for j,rad in enumerate(RAD):
  mr=max(z>>(bits*j)&31 for z in R)
  mh=max(z>>(bits*j)&31 for z in H)
  assert mr+mh<rad
 bound+=abs(k)*sum(map(abs,R.values()))*sum(map(abs,H.values()))
 assert bound<2**63
 hr=np.array([compress(z) for z in H],dtype=np.int64)
 hv=np.array(list(H.values()),dtype=np.int64)
 for z,w in R.items():
  np.add.at(D,hr+compress(z),hv*(int(k)*w))
nz=np.flatnonzero(D)
mon=list(zip(map(int,nz),map(int,D[nz])))
print('reduced leading effective numerator monomials',len(mon),'absolute exact int64 bound',bound,flush=True)
def unpack(e):
 u=[]
 for b in RAD:
  e,r=divmod(e,b);u.append(r)
 assert not e
 return u
X=tuple(map(int,(1,2,4,5,7,11,13,17,19,0)))
UV=sum(prod(X[j+1]**u for j,u in enumerate(unpack(e))) for e in map(compress,U))
V0=sum(c*prod(X[j+1]**u for j,u in enumerate(unpack(e))) for e,c in mon)
assert UV==1243709
expected=F(69361773084659270920231685,17854394882835437354214418425294)
value=F(-V0,3600*8*2*UV**7) # x_axis=4: square root is 2
print('leading Wick shape',value,'expected',expected,flush=True)
assert value==expected,(value,expected)
@lru_cache(None)
def gm(a):return otp.gamma(q-a)[0]
@lru_cache(None)
def st(a):
 a=tuple(q-v for v in a)
 p=otp.star(a,q)
 return sum(c*F(3)**ex[3] for ex,c in p.items())
out=[F(0),F(0)]
AAU=[F(1),F(2)]
BBU=[F(1),F(5,2)]
@lru_cache(None)
def st_shape(a,s,t):
 a=tuple(q-v for v in a)
 p=otp.star(a,q)
 return sum(c*t**ex[0]*s**ex[2]*(s+t+1)**ex[3] for ex,c in p.items())
mn=9;mx=0;total=0
for e,c in mon:
 p0=unpack(e);a=[None,*[F(k+1) for k in p0],F(2)]
 a[ax]-=F(1,2)
 a[0]=5*q-sum(a[1:])
 assert min(a)>0 and max(a)<q,(e,a)
 st1=tuple(sorted((a[1],a[5],a[6])));st2=tuple(sorted((a[3],a[7],a[8])))
 f=gm(a[0])*gm(a[ax])*gm(a[4])
 out[0]+=c*f*st(st1)*st(st2)
 out[1]+=c*f*AAU[1]**int(-2*(2*q-a[0]-a[4]))*st_shape((a[1],a[5],a[6]),AAU[1],BBU[1])*st_shape((a[3],a[8],a[7]),AAU[1],BBU[1])
 total+=1
# The minus is the oriented cross-split slot correction checked against
# the direct original 13-edge density above. The remaining omitted
# normalization includes positive factors, so both witnesses are signed.
out=[-v for v in out]
print('exact equilateral and scalene coalescence coefficients (common normalization removed)',out,'monomials',total,flush=True)
assert out==[-F(68028488951304985,653184),
             F(26734785045632114474426742387,46479864884992000000000000)]
