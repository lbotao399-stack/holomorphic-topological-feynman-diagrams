#!/usr/bin/env python3
from fractions import Fraction as Q
from math import gcd,isqrt,lcm
S=10**38
def rootU(x,n):
    target=x.numerator*S**n//x.denominator
    lo,hi=0,1
    while hi**n<=target: hi*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if m**n<=target:lo=m
        else:hi=m
    return Q(hi,S)
def ceildec(x,d=15):
    s=10**d;k=-(-x.numerator*s//x.denominator);return f"{k//s}.{k%s:0{d}d}"
def bound(N,a,b):
    ux=Q(13,4);uu=Q(7,2);w=1-2*a
    c=Q(N+1)/(2*a)
    d=(N-a*b)/w
    v=lambda s:1/(s*s-1)
    assert min(c-ux,b-uu,d-ux)>1
    p=2*a;q=2*w
    e=lcm(p.denominator,q.denominator)
    moment=(v(c-ux)*v(b-uu))**int(p*e)*v(d-ux)**int(q*e)
    return Q(56,15)*rootU(Q('3.141592653589794'),2)/(2*N+1)*rootU(moment,e)
for N in (4,5,6,8,10,16):
    print(N,'equal',ceildec(bound(N,Q(1,3),Q(3*N,2))))
print('N=4 unequal',ceildec(bound(4,Q(7,18),Q(33,5))))
