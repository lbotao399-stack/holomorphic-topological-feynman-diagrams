from fractions import Fraction as F
from math import comb
from itertools import product
import sympy as s
b,t,z=s.symbols("b t z"); u,v=s.symbols("u v")
AC=b*(b-1)*(b*t*t+10*b*t-7*b+5*t*t-2*t-7)
BC=-b**3*t*t-2*b**3*t-b**3-12*b*b*t*t+10*b*b*t+6*b*b+15*b*t*t-18*b*t+7*b+10*t*t-14*t
def bern(pol,r):
 P=s.Poly(s.expand(pol.subs({z:1-v/26,t:s.Rational(1,3)+s.Rational(r)*u})),u,v)
 d,e=P.degree_list()
 c=dict(P.terms())
 return min(sum(c.get((i,j),0)*F(comb(k,i),comb(d,i))*F(comb(l,j),comb(e,j)) for i,j in product(range(k+1),range(l+1))) for k,l in product(range(d+1),range(e+1)))
for g, expected in [(BC,F(3)),(AC+BC/2,F(21319,17576))]:
 den=s.cancel(z**3*g.subs(b,1/z))
 print('guard',den)
 assert bern(den,F(1,6)) == expected > 0
 for r in [F(1,24),F(1,12),F(1,6)]: print(r,bern(den,r))
