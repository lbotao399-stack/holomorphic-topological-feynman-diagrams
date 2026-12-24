#!/usr/bin/env python3
"""All-mode-tail bounds for the fixed real mixed K5, exact rational arithmetic."""
from fractions import Fraction as F
from math import isqrt,comb
S=10**32
lo=F('3.141592653589793');hi=F('3.141592653589794')
def sqrtU(x):
    a=x*S*S; r=isqrt(a.numerator//a.denominator)
    return F(r+1,S)
V=F(0);c=F(1)
for k in range(48):
    V+=c/F(4*k+1)
    c*=F(4*k+3,8*(k+1))
X2=21*sqrtU(sqrtU(F(2)))/(400*lo*V)
U=1/(3*lo)
def geometric(a):return 2*hi/(4*a*a-1)
def upper(n):
    return 128*sqrtU(hi)*X2*U*sqrtU(geometric(n+1)*geometric(n)**2)/(2*n+1)
def coeff(n):
    return hi*F(comb(2*n,n)//(n+1),4**(n+1))
# Exact separate full-mode ceilings to K-1, plus one genuine
# existing all-mode tail from K, no extrapolation of remainder.
K=48
for n in [1,2,3,4,5,6,8]:
    a=(sum((upper(j)*(2*j+1)*coeff(j) for j in range(n,K)),F(0))+upper(K))*10**15
    t=-((-a.numerator)//a.denominator)
    print(f'N={n}: {t//10**15}.{t%10**15:015d}')
