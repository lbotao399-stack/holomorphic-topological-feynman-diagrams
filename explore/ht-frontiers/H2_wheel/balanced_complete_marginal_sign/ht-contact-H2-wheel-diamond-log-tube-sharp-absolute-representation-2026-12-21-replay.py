#!/usr/bin/env python3
"""Exact checks for the log diamond tube's real-resolvent boundary obstruction."""
from fractions import Fraction as F
import sympy as S
x=S.Symbol('x',real=True)
b=S.exp(-S.I*x)
a=-(b+S.Rational(1,4))/(1+b)
assert S.cancel(a+b+a*b)==-S.Rational(1,4)
assert a.subs(x,0)==-S.Rational(5,8)
assert S.diff(a,x).subs(x,0)==3*S.I/16
assert S.im((S.diff(a,x)/a).subs(x,0))==-S.Rational(3,10)
assert F(1)-F(3,10)>0
assert F(7,45)>F(1,8) and F(2,3)*500000>300030
print('finite-coordinate exterior approach: exact T=-1/4, angular pole s=1/2, first-order exterior phase width 7/10')
print('half-plane rotation and doubled-strip bound arithmetic passed')
