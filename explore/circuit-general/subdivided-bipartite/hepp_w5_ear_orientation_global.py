from itertools import combinations
from math import prod
from functools import lru_cache
from fractions import Fraction as F
import sympy as S
import gutil
E=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1),(0,7),(7,3)]
base=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1)]
a=[3,3,7,3,4,7,7,7,7,5,6,5,5]
b=[3,3,F(11,2),3,4,7,7,7,7,11]
pole=F(23,2)
assert sum(a)==6*pole and sum(b)==5*pole
assert gutil.convergent(E,a,pole) and gutil.convergent(base,b,pole)
for m in range(2,9):
 for A in combinations(range(8),m):
  assert sum(set(e)<=set(A) for e in E)<=2*m-3
print('strict convergence and all vertex-subset Laman checks pass',flush=True)
B=S.Matrix([[int(v==j)-int(v==k) for j,k in E] for v in range(1,8)])
TT=tuple(B.rref()[1]);CT=tuple(i for i in range(13) if i not in TT)
C=[]
M=B[:,TT].inv()
for i in CT:
 c=[0]*13;c[i]=1
 for j,v in zip(TT,-M*B[:,i]):c[j]=v
 C.append(c)
C=S.Matrix(C)
assert B*C.T==S.zeros(7,6)
def pp(A):
 if not A:
  yield ()
 else:
  for j in range(1,len(A)):
   for t in pp(A[1:j]+A[j+1:]):yield ((A[0],A[j]),)+t
terms=[]
for A in combinations(range(1,13),6):
 R=tuple(i for i in range(1,13) if i not in A)
 k=C[:,A].det()*C[:,R].det()*(-1)**sum(i>j for i in A for j in R)
 if k:terms.append((k,R,tuple(pp(A))))
print('nonzero paired exterior minors:',len(terms),flush=True)
X=list(map(S.Rational,(1,2,4,5,7,11,13,17,19,23)))
src=S.Matrix((2,0,1,-2,0,1,1)) # full balanced source (-3,2,-1,1,-1,0,1,1)
def integrated_density(q,p,r):
 xa=X[2];xc=X[9]
 t=list(X[:9])+[xc*r,xc*(1-r),xa*p/(1-q),xa*(1-p)/(1-q)]
 t[2]=xa/q
 U=C*S.diag(*t)*C.T
 J=xc*xa**2/(q*q*(1-q)**3)
 D=S.diag(*[1/e for e in t])
 L=(B*D*B.T).inv()
 y=D*B.T*L*src
 cov=D*B.T*L*B*D/2
 real={tuple(ab):cov[ab[0],ab[1]] for ab in combinations(range(1,13),2)}
 wick=sum(k*prod(y[i] for i in R)*sum(prod(real[ab] for ab in Q) for Q in pairs) for k,R,pairs in terms)
 UF=xa/(q*(1-q))
 assert U.det()>0
 norm_q=S.sqrt(q/(1-q))
 return wick*J/UF**S.Rational(3,2)/norm_q, U.det()/UF

p=S.Rational(1,3);r=S.Rational(2,3);q0=S.Rational(1,2);xr=X[9]
old,U=integrated_density(q0,p,r) # includes extra xr from simultaneous bare cross series Jacobian
t=list(X[:9])+[xr*r,xr*(1-r)]
assert len(t)==11
B0=S.Matrix([[int(v==j)-int(v==k) for j,k in E[:11]] for v in range(1,7)])
B1=S.diag(*[1/z for z in t])
L0=(B0*B1*B0.T).inv()
newsrc=src[:-1,:];newsrc[2]+=p
w=B1*B0.T*L0*newsrc
K=B1*B0.T*L0*B0*B1/2
Z=tuple(B0.rref()[1]);M0=B0[:,Z].inv();C0=[]
for i in range(11):
 if i in Z:continue
 v=[0]*11;v[i]=1
 for j,z in zip(Z,-M0*B0[:,i]):v[j]=z
 C0.append(v)
C0=S.Matrix(C0)
ans=0
for A in combinations(range(1,11),5):
 R=tuple(i for i in range(1,11) if i not in A)
 k=C0[:,A].det()*C0[:,R].det()*(-1)**sum(a>r_ for a in A for r_ in R)
 if k:ans+=k*sum(prod(K[e,f] for e,f in tt) for tt in pp((*A,2)))*prod(w[i] for i in R)
ans*=S.sqrt(t[2])
print('ear-only raw orientation check full divided cross Jacobian, transferred:',old/xr,ans,flush=True)
assert old/xr==-ans

