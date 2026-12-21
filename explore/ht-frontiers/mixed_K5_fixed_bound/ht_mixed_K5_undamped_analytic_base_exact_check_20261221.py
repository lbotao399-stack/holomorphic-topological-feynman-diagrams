#!/usr/bin/env python3
from fractions import Fraction as Q
from math import isqrt
def at(d, n):
    s = sum((Q((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(n)), Q(0))
    t = s + Q((-1)**n, (2*n+1)*d**(2*n+1))
    return min(s,t), max(s,t)
a,b=at(5,30)
c,d=at(239,12)
p,q=16*a-4*d,16*b-4*c
S=10**34
def sqlo(x):
    return Q(isqrt(x.numerator*S*S//x.denominator),S)
lo=4*sqlo(p)*(1+p*p/6)
hi=4*(sqlo(q)+Q(1,S))*(1+q*q/6)
assert Q('18.752094288705306006701217') < lo <= hi < Q('18.752094288705306006701218')
assert Q('3.141592653589793') < p <= q < Q('3.141592653589794')
print('exact directed analytic-base and pi brackets verified')
