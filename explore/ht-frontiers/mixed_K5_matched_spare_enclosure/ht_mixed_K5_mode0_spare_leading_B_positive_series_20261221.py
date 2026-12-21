#!/usr/bin/env python3
"""Exact positive rational partial sums for 128*pi^2*B (canonical K5)."""
from fractions import Fraction as F
from math import comb,isqrt
import sys
def beta_half_integer(a2,b):
    """B(a2/2,b) with odd positive a2 and positive integer b."""
    n=F(2,a2)
    for j in range(1,b):n*=F(2*j,a2+2*j)
    return n
def weight(k): return F(comb(2*k,k)//(k+1),4**k)
def site_sum(s,j,L,M):
    H=[F(0)]*(L+1)
    for m in range(j%2,M+1,2):
        a=beta_half_integer(m+j+1,(s+3)//2)
        b=(m+s+j+1)//2
        u=a*beta_half_integer(1,b)
        for l in range(L+1):
            H[l]+=u
            u*=F(2*l+1,2*l+1+2*b)
    return H
def partial(K,J,L,M):
    z=F(0)
    for k in range(K+1):
        s=2*k+1
        for j in range(J+1):
            H=site_sum(s,j,L,M)
            z+=weight(k)*comb(s+j-1,j)*sum(
                 comb(s+j+2*l-1,2*l)*h*h for l,h in enumerate(H))
    return z
def bracket(a,b,d=16):
    k=10**d; aa=a*k;bb=b*k
    lo=aa.numerator//aa.denominator
    hi=-((-bb.numerator)//bb.denominator)
    return f'[{lo//k}.{lo%k:0{d}d},{hi//k}.{hi%k:0{d}d}]'
if __name__=='__main__':
    vals=list(map(int,sys.argv[1:] or ['5','20','32','48']))
    K,J,L,M=vals
    if not(0<=K<=12 and 0<=J<=48 and 0<=L<=64 and 1<=M<=96):
        raise ValueError('bounded exact replay')
    z=partial(*vals)
    plo=F('3.141592653589793');phi=F('3.141592653589794')
    b_lo=z/(128*phi**2)
    # q is 1-Lipschitz; exact q marginal is e^(-|q|)/8. Integrating
    # e^(-|q-q'|) with those independent marginals gives 3/128.
    b_hi=F(3,128)
    assert 0<b_lo<b_hi
    R=10**27
    sl=F(isqrt((plo*R*R).numerator//(plo*R*R).denominator),R)
    sh=F(isqrt((phi*R*R).numerator//(phi*R*R).denominator)+1,R)
    assert sl*sl<=plo<phi<=sh*sh
    print('partial-index cutoff',vals)
    print('B',bracket(b_lo,b_hi))
    print('physical 8*pi*sqrt(pi)*B',bracket(8*plo*sl*b_lo,8*phi*sh*b_hi))
