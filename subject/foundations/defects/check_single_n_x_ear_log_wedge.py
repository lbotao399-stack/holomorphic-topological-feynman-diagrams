import sympy as S
from fractions import Fraction as F
r=S.Rational; gam=S.gamma
beta=lambda a,b:gam(a)*gam(b)/gam(a+b)
assert S.simplify(gam(r(3,2))**2*gam(r(1,2))/gam(r(7,2))-2*S.pi/15)==0
assert S.simplify(beta(r(3,2),r(1,2))-S.pi/2)==0
co=S.sqrt(S.pi)*beta(r(7,2),1)*(r(2,3)*gam(r(5,2))+r(4,3)*gam(r(3,2)))
assert S.simplify(co-S.pi/3)==0
assert S.simplify(-2*16*S.pi/15*co+32*S.pi**2/45)==0
x,y,d,lam,sg=S.symbols('x y d lam sg')
bt=x*(1-x)
a=2*(1-x); b=-y+bt
m=x*sg+(1-x)*d*lam
target=(sg*d-1)*(y+bt)+2*sg*d*(1-x)**2*(1-lam)
assert S.factor(S.expand(b+sg*d*(a-b)-sg*a*m-target).subs(sg**2,1))==0
assert S.factor((b*x-a*x*x+x*(y+bt)))==0
for k in range(3):
 for n in range(3-k):
  exp=1+(2-k-n)-F(5-k,2)
  if exp<=-1: assert (k,n) in [(0,2),(1,1)]
print('closed Beta factors, signed tail, corner means and centered power table passed')
