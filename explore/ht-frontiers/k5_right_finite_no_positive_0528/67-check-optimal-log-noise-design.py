from fractions import Fraction as Q
from math import comb
def I(j,z):return sum(Q((-1)**k*comb(j,k),1)*(1-z)**k/(Q(5,2)+k) for k in range(j+1))
def d(z):return z**3/((1-z)*I(2,z))
def m(z):return I(3,z)/I(2,z)
def R(z):
 w=1-z;return 2*w*w*(35*w*w-110*w+99)/(33*(5*w*w-18*w+21))
a,b=Q(3,5),Q(4,5)
s=(m(b)-m(a))/(d(b)-d(a))
assert s==Q(2084,100375)
assert R(Q('.71894952244'))>s>R(Q('.71894952246'))
def area(z):return (d(b)-d(a))*(m(z)-m(a))-(d(z)-d(a))*(m(b)-m(a))
old=area(Q(7,10)); new=area(Q('.71895'))
assert old==Q(1453781,12063304)
assert Q('.12491689')<new<Q('.12491690')
assert Q('1.0365')<new/old<Q('1.0366')
print("PASS near-optimal rational log-noise cap design and exact optimum bracket")
