from fractions import Fraction as Q
from math import prod
D=Q(1,10**24)
assert prod(range(10,16))==3603600
assert (1-D)**16>Q(1,2)
assert 2*24**3*8**5<10**9
err=Q(10**9,4)*D*prod(range(10,16))/(1-D)**16
assert err<Q(1,4*10**7)<Q(191,2*555984000)
assert (1-D)**7>Q(1,2)
assert Q(5,2)*3+Q(3,2)*5==15
print('All exact Gamma and cube-sign inequalities passed')