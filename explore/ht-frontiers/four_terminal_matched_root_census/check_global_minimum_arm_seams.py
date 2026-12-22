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
 ['.11 .15 -3.082868 -3.056316 .210679 .219157 .238925',
  '.15 .2 -3.080316 -3.051468 .208524 .216679 .237319',
  '.2 .25 -3.075468 -3.044095 .207463 .214524 .236137',
  '.25 .3 -3.068095 -3.033321 .207463 .213573 .235606'],
 ['.3 .35 -3.057321 -3.018029 .207573 .214974 .235734',
  '.35 .4 -3.042029 -2.996729 .208974 .217829 .236557',
  '.4 .45 -3.020729 -2.967344 .211829 .222369 .238158',
  '.45 .5 -2.991344 -2.926831 .216369 .228911 .240683'],
 ['.5 .55 -2.951229 -2.870075 .222911 .237901 .244385',
  '.55 .6 -2.900082 -2.784825 .231901 .249974 .249711',
  '.6 .65 -2.828419 -2.658331 .243974 .266064 .257513',
  '.65 .69 -2.715454 -2.511646 .260064 .282771 .267824'],
 ['.69 .72 -2.577014 -2.352959 .276771 .298254 .279828',
  '.72 .74 -2.419405 -2.208539 .292254 .310373 .292357',
  '.74 .75 -2.261725 -2.124467 .304373 .317088 .302675',
  '.75 .76 -2.171924 -1.998552 .311088 .324317 .312213',
  '.76 .765 -2.041629 -1.933041 .318317 .328150 .321086']]

boxes=[tuple(map(F,s.split()[:6])) for G in slabs for s in G]

C='''.11 -3.0708677805 .2161573793
.15 -3.0683160454 .2136789945
.2 -3.0634675791 .2115240142
.25 -3.0560952022 .2104625159
.3 -3.0453214102 .2105734936
.35 -3.0300291671 .2119739339
.4 -3.0087293737 .2148291736
.45 -2.9793442868 .2193687855
.5 -2.9388306200 .2259110154
.55 -2.8824736442 .2349011924
.6 -2.8024333981 .2469744436
.65 -2.6843168885 .2630644837
.69 -2.5427832225 .2797709460
.72 -2.3871894581 .2952542462
.74 -2.2407549472 .3073733469
.75 -2.1454368025 .3140880850
.76 -2.0250393274 .3213165867
.765 -1.9496312462 .3251500728'''
for row in C.splitlines():
 t,v,z=map(F,row.split());k=t/(1+t);X=I(v-r,v+r); Z=I(z-r,z+r);K=I(k)
 faces=[b for b in boxes if t==b[0] or t==b[1]]
 assert len(faces)==(1 if t in [F('.11'),F('.765')] else 2)
 for _,_,va,vb,za,zb in faces:assert va<v-r<v+r<vb and za<z-r<z+r<zb
 if t==F('.11'): assert F('-3.078')<v-r<v+r<F('-3.065') and F('.21600')<z-r<z+r<F('.21671')
 C0=source(I(v),I(z),K,0,1);DF=[source(X,Z,K,0,2)[1:],source(X,Z,K,1,1)]
 mid=lambda a:F(a[0]+a[1],2*S)
 a,b,c,d=mid(DF[0][0]),mid(DF[1][0]),mid(DF[0][1]),mid(DF[1][1])
 D=a*d-b*c; assert D!=0
 R=[[I(d/D),I(-b/D)],[I(-c/D),I(a/D)]]
 IM=[[add(I(int(i==j)),neg(isum(mul(R[i][l],DF[j][l]) for l in range(2)))) for j in range(2)] for i in range(2)]
 nrm=max(sum(ab(a) for a in row) for row in IM)
 eps=max(ab(isum(mul(R[i][j],C0[j]) for j in range(2))) for i in range(2))
 assert eps+F(nrm)*r<r*S and nrm<S
 h2=DF[0][1];assert h2[0]>0
 print(t,'norm x1e9',(F(nrm,S)*10**9).__ceil__(),'residual x1e12',(F(eps,S)*10**12).__ceil__(),'Hxx x1e9',[(F(h2[0],S)*10**9).__floor__(),(F(h2[1],S)*10**9).__ceil__()],flush=True)
# Recheck the original cusp-strip left endpoint, so the match does not rest on a rounded t.
v,z,k=map(F,['-2','.322648303152','.432385889282']);r=F(1,10**8)
X=I(v);Z=I(z-r,z+r);K=I(k-r,k+r)
ta,tb,va,vb,za,zb=boxes[-1]
assert va<v<vb and za<z-r<z+r<zb and ta/(1+ta)<k-r<k+r<tb/(1+tb)
assert F('.309')<z-r<z+r<F('.348') and F('.430')<k-r<k+r<F('.439')
C0=source(X,I(z),I(k),0,1);DF=[source(X,Z,K,d,1) for d in [1,2]]
a,b,c,d=mid(DF[0][0]),mid(DF[1][0]),mid(DF[0][1]),mid(DF[1][1]);D=a*d-b*c
R=[[I(d/D),I(-b/D)],[I(-c/D),I(a/D)]]
IM=[[add(I(int(i==j)),neg(isum(mul(R[i][l],DF[j][l]) for l in range(2)))) for j in range(2)] for i in range(2)]
nrm=max(sum(ab(a) for a in row) for row in IM)
eps=max(ab(isum(mul(R[i][j],C0[j]) for j in range(2))) for i in range(2))
assert eps+F(nrm)*r<r*S and nrm<S
print('PASS exact low and high overlap and all minimum seams')
