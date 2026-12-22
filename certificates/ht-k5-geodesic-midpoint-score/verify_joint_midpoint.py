from fractions import Fraction as F
from math import factorial

def cosh_bounds(x):
    lo = sum(x**(2*k)/factorial(2*k) for k in range(9))
    hi = lo + x**18/factorial(18)/(1-x*x/(19*20))
    return lo, hi

assert cosh_bounds(F(".41"))[1] < cosh_bounds(F(".345"))[0]*cosh_bounds(F(".22"))[0]
assert cosh_bounds(F(".41"))[1]*cosh_bounds(F(".71"))[1]/2 < F(".69")
assert F(".71")/4 < F(".18")
assert cosh_bounds(F(".41"))[1] < F(9,4)
a,c,lam,R = F(".69"),F(5,8),F(".18"),F(".22")
assert c>a*lam*lam
new=a*c*R**2/(c-a*lam*lam)
assert new==F(41745,1205288) < F(".034635")
assert new/(F(".39")**2/2) < F(".456") < F(3,5)
print("Exact joint midpoint open region and score gain verified.")
