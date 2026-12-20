from fractions import Fraction as Q
from math import isqrt
eps=Q(12,10**9)
eta=Q(1,10**6)
b0=eta/(1+eta**2)
assert b0-eps>Q(98,10**8)
assert eps/b0<Q(121,10**4)
def near(r):
 b=min(r,Q(1))
 return b/(1+b)
def far(r):
 return max(Q(0),Q(1,2)-1/(r*(1+r)))
assert near(Q(9,10))==Q(9,19)
assert far(Q(1))==0 and far(Q(2))==Q(1,3)
assert near(Q(9,10))/12==Q(3,76)
print("Finite-width spectral band, inversion accuracy and sharp support cap arithmetic verified.")
