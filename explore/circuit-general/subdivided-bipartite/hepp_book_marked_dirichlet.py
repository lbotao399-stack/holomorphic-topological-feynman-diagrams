"""Exact normalized marked book moments and independent circuit checks."""
from fractions import Fraction as F
from math import factorial,prod
from random import Random
import sympy as S

def rising(a,n):
 return prod(F(a+j) for j in range(n))
def basis_moment(gpowers,rpowers,cpowers):
 total=sum(gpowers)
 return (rising(F(3,2),gpowers[0])*prod(rising(F(1,2),p) for p in gpowers[1:])
       / rising(F(len(gpowers)+2,2),total)
       *prod(F(factorial(i)*factorial(j),factorial(i+j+1)) for i,j in zip(rpowers,cpowers)))
def moment(P,gs,rs):
 p=S.Poly(P,(*gs,*rs))
 c=(0,)*len(rs)
 return S.expand(sum(S.Rational(basis_moment(k[:len(gs)],k[len(gs):],c))*v for k,v in p.terms()))

def original(n,s,r,lam):
 h=n+1
 E=[(0,h)]+[(0,i) for i in range(1,n+1)]+[(i,h) for i in range(1,n+1)]
 ts=[F(1)]+[a*b for a,b in zip(s,r)]+[a*(1-b) for a,b in zip(s,r)]
 B=S.Matrix([[int(v==a)-int(v==b) for v in range(n+1)] for a,b in E])
 W=S.diag(*[1/S.Rational(t) for t in ts]); L=B.T*W*B
 return tuple(F(y) for y in W*B*L.inv()*S.Matrix(lam))

def evaluation(s,r,lam):
 z=[1/t for t in s]; A=1+sum(z)
 D=lam[0]+sum(k*(1-a) for k,a in zip(lam[1:],r))
 return (D/A,*(g*D/A-k*(1-a) for g,k,a in zip(z,lam[1:],r)),
          *(g*D/A+k*a for g,k,a in zip(z,lam[1:],r)))
rng=Random(2489)
for n in (2,4,6,8):
 for _ in range(8):
  s=tuple(F(rng.randrange(1,8),rng.randrange(1,9)) for j in range(n))
  r=tuple(F(j,9) for j in (rng.randrange(1,9) for i in range(n)))
  lam=tuple(F(rng.randrange(-6,7),rng.randrange(1,5)) for j in range(n+1))
  assert original(n,s,r,lam)==evaluation(s,r,lam)
 gs=S.symbols("g:"+str(n+1));rs=S.symbols("r:"+str(n))
 lam=S.symbols("lambda:"+str(n+1))
 m=lam[0]+sum(lam[1:])/2
 Y=gs[0]*(lam[0]+sum(k*(1-a) for k,a in zip(lam[1:],rs)))
 assert S.cancel(moment(Y,gs,rs)-3*m/(n+3))==0
 expected=S.Rational(15,(n+3)*(n+5))*(m*m+sum(x*x/12 for x in lam[1:]))
 assert S.cancel(moment(Y*Y,gs,rs)-expected)==0
 # Compensated normalization: all gamma coordinates together have unit mass.
 assert moment(sum(gs)**3,gs,rs)==1
print("32 exact grounded-current checks, plus marked first/second moments and third-order Dirichlet normalization")
