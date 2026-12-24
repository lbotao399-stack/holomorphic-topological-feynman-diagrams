#!/usr/bin/env python3
"""Directed scalar leading coefficient for full physical mode0 geometric cutoff."""
from fractions import Fraction as F
from math import isqrt
N=256
b=F(2)
v=F(0)
for n in range(N):
    v+=b/F((2*n+1)*(2*n+3))
    b*=F(4*(2*n+1)*(2*n+2),(4*n+3)*(4*n+5))
# B(2n+1,1/2) decreases, and rational summand weights telescope.
vU=v+b/F(2*(2*N+1))
p=F('3.141592653589793')
q=F('3.141592653589794')
D=10**30
al=F(isqrt((p*D*D).numerator//(p*D*D).denominator),D)
au=F(isqrt((q*D*D).numerator//(q*D*D).denominator)+1,D)
def show(x,y,d):
    z=10**d; a=x*z;b=y*z;p=a.numerator//a.denominator;q=-((-b.numerator)//b.denominator)
    return f'[{p//z}.{p%z:0{d}d},{q//z}.{q%z:0{d}d}]'
print('positive beta series',show(v,vU,16))
print('physical leading coefficient',show(2*al*(1+v)/3,2*au*(1+vU)/3,16))
