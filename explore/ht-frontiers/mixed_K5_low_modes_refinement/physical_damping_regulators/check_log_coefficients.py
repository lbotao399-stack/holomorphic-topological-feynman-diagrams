from fractions import Fraction as F
from math import factorial
assert F(4,675)/F(7,1800)==F(32,21)
assert F(4,1)/factorial(4)==F(1,6)
assert F(4,1)*(F(-28,33)+F(14,11))/factorial(6)==F(7,2970)
assert F(5)/factorial(5)==F(1,24)
assert 7*(F(-1439,14700)-F(-2591,14700))/factorial(7)==F(2,18375)
print('Exact leading logs, normalization ratio, and mixed difference constants pass.')
