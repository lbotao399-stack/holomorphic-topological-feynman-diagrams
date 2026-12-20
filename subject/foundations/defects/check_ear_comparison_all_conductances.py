import sympy as S
from fractions import Fraction as Q
from math import factorial
x,c=S.symbols("x c",positive=True)
assert S.simplify(S.diff(S.exp(-c*x*x)/S.sqrt(S.pi*c)-x*S.erfc(S.sqrt(c)*x),x)+S.erfc(S.sqrt(c)*x))==0
assert S.expand_func(S.beta(S.Rational(1,2),4))/4==S.Rational(8,35)
assert S.simplify(S.expand_func(S.beta(S.Rational(3,2),S.Rational(1,2))*S.beta(S.Rational(3,2),S.Rational(7,2))))==5*S.pi**2/256
assert S.simplify(S.expand_func(S.beta(S.Rational(1,2),S.Rational(9,2))))==35*S.pi/128
assert S.simplify(S.expand_func(S.beta(S.Rational(1,2),S.Rational(7,2))))==5*S.pi/16
L=128
tail=Q(2,L)+Q(35*4,16*L*L)+Q(5*4,32*(1+L*L//4))
assert tail<Q(1,60)
margin=Q(8,35)-Q(25,128)-Q(1,60)
assert margin>0
print("Linear all-ear integration, explicit bounded cutoff tail and strict margin verified.")
