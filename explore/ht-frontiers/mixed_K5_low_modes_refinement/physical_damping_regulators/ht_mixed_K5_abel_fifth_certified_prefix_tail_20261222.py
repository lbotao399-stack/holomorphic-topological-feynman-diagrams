from fractions import Fraction as F
from math import factorial
sqrt_pi_hi=F('1.772453850905517')
assert sqrt_pi_hi**2>F('3.141592653589794')
assert F(9,4)*(F(20,2)+120)*F(8,15)==156
def bound(N):
 return F(13,20)*sqrt_pi_hi*(1+F(6,N-5))**5/(F(N)-F(11,2))**2
for N,s in [(32,'.004475'),(64,'.000547'),(100,'.000176')]:
 assert bound(N)<F(s)
print('analytic absolute signed tail caps verified; no finite prefix evaluated')
