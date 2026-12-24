import sympy as s
from fractions import Fraction as Q
u,g=s.symbols('u g',positive=True)
near=s.exp(-u)/(1+s.exp(-u))
far=s.exp(-2*u)/(1+s.exp(-u))
assert s.simplify(near+far-s.exp(-u))==0
assert s.integrate(s.exp(-(1+g)*u),(u,0,s.oo))==1/(1+g)
assert Q(1,1)/(1+Q(1,32))==Q(32,33)
assert Q(1,1)/(1-Q(1,32))==Q(32,31)
assert Q(59*7+67,8)==60
assert Q(84*133,160)>69
assert Q(74*133,160)>Q(123,2) and Q(32,33)-Q(2,5)>Q(1,2)
print("Paired cumulative identity, sharp slope factors and finite-width error exponents verified.")
