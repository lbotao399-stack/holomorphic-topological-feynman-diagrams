import sympy as S
from itertools import product,permutations
G=S.gamma(S.Rational(5,2))
Omega=2*S.pi**S.Rational(5,2)/G
close=-2*G*Omega
beta=lambda p,q:S.gamma(p)*S.gamma(q)/S.gamma(p+q)
assert beta(2,S.Rational(3,2))==S.Rational(4,15)
assert beta(3,S.Rational(1,2))/2==S.Rational(8,15)
assert close==-4*S.pi**S.Rational(5,2)
# Independent algebraic sphere moments using normalized complex Gaussian Wick pairings.
Z1,Z2,B1,B2,u=S.symbols('Z1 Z2 B1 B2 u')
z=[Z1,Z2]; b=[B1,B2]
d=lambda i,j:int(i==j)
def mom(F):
 ans=0
 for (a,c,b,e,p),v in S.Poly(S.expand(F),Z1,Z2,B1,B2,u).terms():
  if a!=b or c!=e or p%2:continue
  m=p//2
  ans+=v*S.factorial(a)*S.factorial(c)*S.rf(S.Rational(1,2),m)/S.rf(S.Rational(5,2),a+c+m)
 return S.factor(ans)
def M(i,j):
 return d(i,j)*u**2+2*b[i]*z[j]
def K(i,j):
 return 2*b[i]*z[j]-d(i,j)*(B1*Z1+B2*Z2)
for i,j,k,l in product(range(2),repeat=4):
 assert mom(K(i,j))==0
 assert mom(K(i,j)*K(k,l))==S.Rational(16,35)*(d(i,l)*d(j,k)-S.Rational(1,2)*d(i,j)*d(k,l))
offdiag=close*(-(32*S.pi**11/15)**2)*mom(M(0,1)*M(1,0))
assert offdiag==65536*S.pi**S.Rational(49,2)/7875
def master(ij):
 q=len(ij); ans=0
 for mask in range(1<<q):
  take=[a for a in range(q) if mask>>a&1]
  outside=[a for a in range(q) if a not in take]
  inv=S.prod(d(*ij[a]) for a in outside)
  perm=sum(S.prod(d(ij[a][0],ij[c][1]) for a,c in zip(take,p)) for p in permutations(take))
  ans+=inv*perm*2**len(take)*S.rf(S.Rational(1,2),len(outside))
 return ans/S.rf(S.Rational(5,2),q)
for q in range(1,5):
 for ij in product([(0,0),(0,1),(1,0),(1,1)],repeat=q):
  assert mom(S.prod(M(i,j) for i,j in ij))==master(ij)
for n in range(1,13):
 L=2*n;N=1+4*n;E=1+6*n # N counts vertices relative to the origin
 assert 2*E+1==3*N and E-N==L
print('340 balanced matrix moments, traceless covariance, and nonzero product of two zero-mean off-diagonals checked exactly')
