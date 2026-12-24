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
src=S.Matrix((2,-1,1,-1,0,1,1)) # full balanced source (-3,2,-1,1,-1,0,1,1)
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
S1=S.Rational
for p,r in [(S1(1,3),S1(2,3)),(S1(4,7),S1(7,9))]:
 x,u=integrated_density(S1(1,2),p,r)
 assert x
 for qr in [S1(1,5),S1(4,5)]:
  assert (x,u)==integrated_density(qr,p,r)
print('two independent original q-invariance exact checks pass',flush=True)
nodes=[S1(i,6) for i in range(1,6)]
W=S.Matrix([[x**j for x in nodes] for j in range(5)]).inv()*S.Matrix([S1(1,j+1) for j in range(5)])
assert sum(W)==1
R=0
for i,p in enumerate(nodes):
 for j,r in enumerate(nodes):
  d,U=integrated_density(S1(1,2),p,r)
  R+=W[i]*W[j]*d
print('exact fraction-integrated shape density, with common (pi/2) U^(-3/2) removed:',R,'U=',U,flush=True)
assert R
