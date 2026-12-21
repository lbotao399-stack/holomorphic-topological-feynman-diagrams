#!/usr/bin/env python3
"""Rigorous lower test on midpoint axial curvature with character cutoff."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import Counter
from math import factorial,prod
from functools import lru_cache

m=4
D=1<<256
L0=2*sum(F(1,3**(2*n+1)*(2*n+1)) for n in range(40))
L1=L0+F(1,3**80)
assert L0<L1<1

@lru_cache(None)
def upper_tail(e,k,upper):
    L=L1 if upper else L0
    return sum(F(factorial(k),factorial(i)*e**(k-i+1)*(1<<e))*L**i for i in range(k+1))

@lru_cache(None)
def weight(S,j,k):
    R=(j+2)*(j+3)*(1<<(j+4))*upper_tail(S-m+j+4,k,False)
    e=S-m+2-j
    R+=j*(j-1)*F(4,1<<j)*(F(factorial(k),e**(k+1))-upper_tail(e,k,True)+F(factorial(k),(S+m+j-2)**(k+1)))
    return (R*D)//1

@lru_cache(None)
def spin(v):
    if not v:return {0:1}
    out=Counter()
    for i,c in spin(v[:-1]).items():
        for j in range(abs(i-v[-1]),i+v[-1]+1,2):out[j]+=c
    return out

def run(N):
    s=0
    for v in combinations_with_replacement(range(1,N+1),m):
        E=[1]
        for n in v:
            E=[c+d*n for c,d in zip(E+[0],[0]+E)]
        multi=factorial(m)//prod(factorial(c) for c in Counter(v).values())
        S=sum(v)
        a=sum(M*sum(c*weight(S,j,k) for k,c in enumerate(E)) for j,M in spin(tuple(x-1 for x in v)).items())
        s+=(a*multi*(1<<(m+1)))//prod(n*n for n in v)
    B=F(s,D)-4*(8*L1)**m
    print(N,float(B),float(B/(8*L1)**m),flush=True)
    return B

if __name__=='__main__':
    from sys import argv
    for n in map(int,argv[1:] or ['10']):
        lower=run(n)
        if n==10:
            assert lower>F(69,100)
            print('proved: G_4 axial midpoint Hessian exceeds 69/100')
