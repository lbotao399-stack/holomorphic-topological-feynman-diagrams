import mpmath as m
import sympy as S
from fractions import Fraction as F
m.mp.dps=50
for A,x in [(1,m.mpf('0.25')),(3,m.mpf('-2.9')),(3,m.mpf('2.95'))]:
 def direct(q):
  return m.sqrt(q*(1-q))/((A-x)**2*(1-q)+(A+x)**2*q)
 out=2*A/m.pi*m.quad(direct,[0,m.mpf('0.01'),m.mpf('0.5'),m.mpf('0.99'),1])
 assert abs(out-1/(4*m.mpf(A)))<m.mpf('1e-48')
rho=S.symbols('rho',positive=True)
v=S.symbols('v',real=True)
for p in (1,2,5):
 exact=2*S.integrate((1-v)*v**p,(v,0,1))*rho**p
 assert exact==2*rho**p/((p+1)*(p+2))
z=S.symbols('z',real=True)
mt=1-2*S.exp(S.I*z*S.log(rho))/((1+S.I*z)*(2+S.I*z))
assert S.simplify(mt.diff(z).subs(z,0)-S.I*(S.Rational(3,2)-S.log(rho)))==0
assert F(252,5)/F(1,2)*F(25,3024)==F(5,6) # tent g at rho=1/2 behaves as 1−s/2 in low region
print('independent exterior-time integral, power probes, and log symbol pass')
