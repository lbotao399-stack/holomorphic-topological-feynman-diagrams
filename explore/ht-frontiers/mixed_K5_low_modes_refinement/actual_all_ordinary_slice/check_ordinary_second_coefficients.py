#!/usr/bin/env python3
from fractions import Fraction as F
from math import comb
import sympy as S
def star(a,b,c):
 T=S.Rational(a+b+c,2)
 return S.sqrt(S.pi)*S.Rational(1,2)**(a+b+1)*S.gamma(T-S.Rational(1,2))*S.gamma(T-a)*S.gamma(T-b)*S.gamma(T-c)/(S.gamma(a)*S.gamma(b)*S.gamma(c))
Z=S.simplify(star(3,3,3))
assert Z==3*S.pi**2/4096
assert S.simplify(star(4,4,3)/Z)==S.Rational(1,6)
assert S.simplify(star(4,3,4)/Z)==S.Rational(1,3)==S.simplify(star(3,4,4)/Z)
mu=(F(6,9)-F(30,9*11))/F(1,7)
J=16*sum(F((-1)**j*comb(2,j),5+2*j) for j in range(3))+3*sum(F((-1)**j*comb(4,j),3+2*j) for j in range(5))
cross=F(90*7,4*64)*J
assert mu==F(28,11) and cross==F(14,11)
center=-5*mu/12-cross/6
shifted=center+mu/6
assert (center,shifted)==(F(-14,11),F(-28,33))
assert tuple(-F(5,6)+F(2,3)*x for x in (center,shifted))==(F(-37,22),F(-277,198))
print("Exact root star, tangent curvature, and both discrete centered coefficients pass.")
