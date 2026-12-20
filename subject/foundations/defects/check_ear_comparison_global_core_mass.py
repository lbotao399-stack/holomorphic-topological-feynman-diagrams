import sympy as S
from fractions import Fraction as Q
assert S.simplify(S.expand_func(S.beta(S.Rational(3,2),S.Rational(3,2))))==S.pi/8
assert Q(8,35)-Q(25,128)-Q(1,60)>Q(1,64)
assert Q(5,8)*32768>128**2
assert 2*100000*2-18>Q(2048*512,3)
assert Q(1,32)*Q(1,64)==Q(1,2048)
print("Deleted-network tail mass, positive logarithmic margin and explicit global marker scale verified.")
