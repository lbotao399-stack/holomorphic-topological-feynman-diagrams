from fractions import Fraction as F
from math import factorial
q=F(159,250); d=F(39,100)
assert 35*q*q-60*q+24<0
assert (1+d*q)**2-4*d==-F(1497599,625000000)<0
assert (4-5*q)/(1-q)==F(205,91)>F(9,4)
h=F(5,8)+F(3,8)*q*d; u=q*h
L=(15*u*u-24*u+8)/4
assert L==F(84130336291387,2000000000000000)
assert L-F(1,24)==F(2391008874161,6000000000000000)>0
endpoints=list(map(F,['9/4','11/4','13/4','15/4','17/4','9/2']))
def exp_low(x): return sum(x**j/factorial(j) for j in range(11))
assert all(exp_low(lo)-1>6*hi/(5-hi) for lo,hi in zip(endpoints,endpoints[1:]))
assert exp_low(F(9,2))>81
assert 39**2-4*26*F(33,2)<0
print('PASS exact enlarged exterior Jensen and boundary gates')
