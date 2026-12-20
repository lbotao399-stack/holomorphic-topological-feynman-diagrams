"""Exact original-incidence checks and elementary two-loop diamond period."""
from itertools import combinations
from random import Random
import sympy as S
E=((0,1),(0,4),(0,5),(1,4),(1,5))
C=S.Matrix([[-1,1,0,-1,0],[-1,0,1,0,-1]])
V=(0,4,5)
B=S.Matrix([[int(v==a)-int(v==b) for v in V] for a,b in E])
assert C*B==S.zeros(2,3)
rng=Random(442521)
for _ in range(24):
 times=(S.Integer(1),)+tuple(S.Rational(rng.randrange(1,10),rng.randrange(1,9)) for j in range(4))
 lam=S.Matrix([rng.randrange(-5,6),rng.choice((-2,-1,1,2)),rng.choice((-2,-1,1,2))])
 M=C*S.diag(*times)*C.T
 U=M.det()
 dM=[C[:,i]*C[:,i].T for i in range(1,5)]
 W=S.diag(*[1/t for t in times])
 L=(B.T*W*B).inv()
 avoid=S.eye(5)-W*B*L*B.T
 potential=B*L*lam
 J=S.Matrix(2,4,lambda k,j: -avoid[k+1,j+1]*potential[j+1]/times[j+1]**2)
 coeff=0
 for i,j in combinations(range(4),2):
  rem=tuple(k for k in range(4) if k not in (i,j))
  order=[i,j,*rem]
  sign=(-1)**sum(order[m]>order[n] for m in range(4) for n in range(m+1,4))
  pf=(dM[i]*M.inv()*dM[j]-dM[j]*M.inv()*dM[i])[0,1]*(-S.Rational(1,2))
  coeff+=sign*pf*J[:,list(rem)].det()
 assert coeff*U**2==lam[1]*lam[2]/2, (times,lam,coeff)
x,q,t=S.symbols("x q t",positive=True)
f=2*(-1/q+x/(3*q**3))/(1+x)**2
assert S.cancel(f.diff(q)-2*(1/q**2-x/q**4)/(1+x)**2)==0
inner=S.simplify(-f.subs(q,S.sqrt(x)))
assert S.simplify(inner-4/(3*S.sqrt(x)*(1+x)**2))==0
g=S.Rational(2,3)*(S.atan(t)-t/(1+t*t))
assert S.cancel(g.diff(t)-S.Rational(4,3)*t*t/(1+t*t)**2)==0
assert S.limit(g,t,S.oo)-g.subs(t,0)==S.pi/3
print("24 exact raw sign/incidence checks, density on (01,04,05,14,15), period pi/3 * lambda4 * lambda5")
