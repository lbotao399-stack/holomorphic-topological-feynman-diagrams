#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
D=10**34
pl=F('3.141592653589793');pu=F('3.141592653589794')
def sqrlo(a):
    z=a*D*D
    return F(isqrt(z.numerator//z.denominator),D)
def sqrhi(a):return sqrlo(a)+F(1,D)
slo,shi=sqrlo(F(2)),sqrhi(F(2))
def logseries(r,u):
    N=32
    z=2*sum((r**(2*j+1)/F(2*j+1) for j in range(N)),F(0))
    if u:z+=2*r**(2*N+1)/((2*N+1)*(1-r*r))
    return z
L,U=logseries(slo-1,False),logseries(shi-1,True)
lo=-F(3,8)+slo*L/8+5*pl*pl/64+5*L*L/16
hi=-F(3,8)+shi*U/8+5*pu*pu/64+5*U*U/16
def display(a,b,d=16):
    n=10**d
    x=a*n;y=b*n
    l=x.numerator//x.denominator; h=-((-y.numerator)//y.denominator)
    return f'[{l//n}.{l%n:0{d}d},{h//n}.{h%n:0{d}d}]'
print('beta sum S',display(lo,hi))
print('C*',display(2*sqrlo(pl)*(1+lo)/3,2*sqrhi(pu)*(1+hi)/3))
