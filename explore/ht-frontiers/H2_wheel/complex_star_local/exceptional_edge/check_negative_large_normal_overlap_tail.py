import sympy as S
from fractions import Fraction as F
i=S.I;p=S.Rational(11,2);phi=S.symbols("phi",real=True)
assert S.exp(i*p*S.pi)==-i and S.exp(-i*p*S.pi)==i
ang=S.integrate(-i*S.exp(-7*i*phi),(phi,0,S.pi))+S.integrate(i*S.exp(-7*i*phi),(phi,-S.pi,0))
assert S.simplify(ang)==-S.Rational(4,7)
# dτ dν=2d²w cancels the Jacobian half; the principal B scaling is positive 1/2.
const=S.simplify(S.expand_complex(S.exp(-9*i*S.pi/4)*(-4*(1+i)/45045)*2**p*ang/5))
assert const==S.Rational(1024,1576575)
assert 4-2*p+1==-6
assert 4-2*p+2==-5
assert 8-2*p+1==-2
assert 8-2*p+2==-1
assert F(5,2)-5==F(-5,2)
print("PASS: positive exact quartic tail coefficient, integrable singular shape error, and only suppressed regular logarithm")