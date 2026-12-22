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
slabs=[
 ['-.5 -.475 .201498 .218822 .378615 .387979 .610960 .204565',
  '-.475 -.45 .188331 .207279 .370200 .381280 .616742 .216738',
  '-.45 -.425 .173636 .194458 .359950 .373274 .624037 .232947',
  '-.425 -.4 .157200 .180175 .347243 .363564 .633590 .255425'],
 ['-.4 -.375 .138806 .164226 .331175 .351588 .646626 .288016',
  '-.375 -.35 .118282 .146400 .310402 .336533 .665203 .337555',
  '-.35 -.325 .095601 .126513 .282899 .317192 .692828 .416483',
  '-.325 -.3 .071099 .104488 .245630 .291751 .735367 .547373'],
 ['-.3 -.2875 .060645 .078259 .224548 .253981 .780536 .697937',
  '-.2875 -.275 .048152 .065745 .197187 .231701 .820987 .838634',
  '-.275 -.2625 .036024 .053187 .164988 .205481 .870133 1.017347',
  '-.2625 -.25 .024692 .040890 .127241 .174608 .927656 1.236482',
  '-.25 -.245 .021654 .028217 .113430 .134899 .971084 1.410195',
  '-.245 -.24 .017660 .023909 .095815 .118545 .996924 1.515665']]

boxes=[tuple(map(F,s.split()[:6])) for G in slabs for s in G]

C='''-.5 .216011544588 .386735383307
-.475 .204309325292 .379859326675
-.45 .191299841171 .371621385310
-.425 .176793406709 .361602231760
-.4 .160581147705 .349204544137
-.375 .142451260956 .333559051865
-.35 .122231025590 .313375811780
-.325 .099882723841 .286715069504
-.3 .075704018005 .250666423119
-.2875 .063199904787 .227862138258
-.275 .050696756377 .201025736889
-.2625 .038514392649 .169443599246
-.25 .027067944974 .132406122783
-.245 .022803053450 .115922436920
-.24 .018765989858 .098437687067'''
for row in C.splitlines():
 v,z,k=map(F,row.split());X=I(v); Z=I(z-r,z+r);K=I(k-r,k+r)
 faces=[b for b in boxes if v==b[0] or v==b[1]]
 assert len(faces)==(1 if v in [F('-.5'),F('-.24')] else 2)
 for _,_,za,zb,ka,kb in faces:assert za<z-r<z+r<zb and ka<k-r<k+r<kb
 if v==F('-.5'):assert F('.203')<z-r<z+r<F('.245') and F('.3852')<k-r<k+r<F('.3990')
 if v==F('-.24'):
  assert 0<z-r<z+r<F('.102') and 0<k-r<k+r<F('.288') and F('-.7')<v<F('.2')
  assert F('.08')<(k-r)/(1-k+r)<(k+r)/(1-k-r)<F('.12')
 C0=source(X,I(z),I(k),0,1);DF=[source(X,Z,K,d,1) for d in [1,2]]
 mid=lambda a:F(a[0]+a[1],2*S)
 a,b,c,d=mid(DF[0][0]),mid(DF[1][0]),mid(DF[0][1]),mid(DF[1][1])
 D=a*d-b*c; assert D!=0
 R=[[I(d/D),I(-b/D)],[I(-c/D),I(a/D)]]
 IM=[[add(I(int(i==j)),neg(isum(mul(R[i][l],DF[j][l]) for l in range(2)))) for j in range(2)] for i in range(2)]
 nrm=max(sum(ab(a) for a in row) for row in IM)
 eps=max(ab(isum(mul(R[i][j],C0[j]) for j in range(2))) for i in range(2))
 assert eps+F(nrm)*r<r*S and nrm<S
 h2=source(X,Z,K,0,2)[2]
 assert h2[1]<0
 print(v,'norm x1e9',(F(nrm,S)*10**9).__ceil__(),'center x1e12',(F(eps,S)*10**12).__ceil__(),'Hxx x1e9',[(F(h2[0],S)*10**9).__floor__(),(F(h2[1],S)*10**9).__ceil__()],'t x1e9',((k-r)/(1-k+r)*10**9).__floor__(),((k+r)/(1-k-r)*10**9).__ceil__(),flush=True)
print('PASS exact overlap from prior cusp leg to low t maximum arc')
