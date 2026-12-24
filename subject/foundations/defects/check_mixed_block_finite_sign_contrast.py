import sympy as S
from fractions import Fraction as F
x,y,s=S.symbols('x y s',real=True)
for B in (-1,1):
 def full_even(f):
  # Simultaneous inversion preserves the integrand, so the half-square has half the full integral.
  return S.integrate(f,(x,-1,1),(y,-1,1))/2
 fold=(x+B*y)**2
 assert full_even(fold)==S.Rational(4,3)
 assert full_even(fold*(1-x*x+1-y*y))==S.Rational(64,45)
 assert sum(S.integrate((a*x+B*b*y)**2*(x+y),(x,0,1),(y,0,1)) for a in [-1,1] for b in [-1,1])/2==S.Rational(5,3)
assert S.simplify(S.integrate(S.cos(s)**2/4,(s,0,S.pi))-S.pi/8)==0
assert F(11,27)-F(5,24)-F(7,135)*F(22,7)/F(8,3)>F(1,8)
print('exact absolute moment constants, corrected split variance and finite signed margins passed')

