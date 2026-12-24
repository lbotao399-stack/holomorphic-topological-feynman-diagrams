"""Exact rational inequalities for the midpoint score-envelope examples."""
from fractions import Fraction as F
from math import factorial

def exp_interval(x):
    lo = sum(x**k/factorial(k) for k in range(17))
    hi = lo + x**17/factorial(17)/(1-x/18)
    return lo, hi

def cosh_interval(x):
    lo, hi = exp_interval(x)
    return (lo+1/hi)/2, (hi+1/lo)/2

# Opposite endpoint: 0 < 9/sqrt(5)-4 < 1/40.
assert F(4)**2*5 < F(9)**2 < (F(4)+F(1,40))**2*5
# Equilateral: the midpoint and log bounds are rational after squaring.
assert cosh_interval(F(119,200))[0]**2 > F(25,18)
assert exp_interval(F(3,25))[0] > F(9,8)
assert F(119,200)+F(3,100)==F(5,8)
assert cosh_interval(F(5,8))[1]-1 < F(81,400)
print("Exact opposite and equilateral score-envelope gains passed.")
