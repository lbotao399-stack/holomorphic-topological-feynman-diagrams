from fractions import Fraction as Q
from math import comb
z=[Q(3,5),Q(7,10),Q(4,5)]
p=Q(5,2)
def normalized_integral(j,a):
    return sum(Q((-1)**k*comb(j,k),1)*(1-a)**k/(p+k) for k in range(j+1))
# integral_z^1 T^j(1-T)^(3/2) dT=(1-z)^p * normalized_integral(j,z)
m=[normalized_integral(3,a)/normalized_integral(2,a) for a in z]
d=[a**3/(1-a)/normalized_integral(2,a) for a in z]
assert d==[Q(1701,652),Q(2401,522),Q(252,29)]
assert m==[Q(6591,8965),Q(7621,9570),Q(1374,1595)]
det=(d[1]-d[0])*(m[2]-m[0])-(d[2]-d[0])*(m[1]-m[0])
assert det==-Q(1453781,12063304)
assert -Q('0.121')<det<-Q('0.120')
print("PASS exact nonzero universal three-cap comparison")
