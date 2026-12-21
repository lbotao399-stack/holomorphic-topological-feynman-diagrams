#!/usr/bin/env python3
"""Rigorous upper test on midpoint axial curvature with character cutoff."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import Counter
from math import factorial,prod
from functools import lru_cache

m=3
D=1<<256
L0=2*sum(F(1,3**(2*n+1)*(2*n+1)) for n in range(40))
L1=L0+F(1,3**80)
assert L0<L1<1

@lru_cache(None)
def upper_tail(e,k,upper):
    L=L1 if upper else L0
    return F(1,e*(1<<e))*L**k + (F(k,e)*upper_tail(e,k-1,upper) if k else 0)

@lru_cache(None)
def weight(S,j,k):
    R=(j+2)*(j+3)*(1<<(j+4))*upper_tail(S-m+j+4,k,True)
    e=S-m+2-j
    R+=j*(j-1)*F(4,1<<j)*(F(factorial(k),e**(k+1))-upper_tail(e,k,False)+F(factorial(k),(S+m+j-2)**(k+1)))
    return -((-R*D)//1)

def spin(v):
    a,b,c=v
    for j in range((a+b+c)%2,a+b+c+1,2):
        lo=max(b-a,abs(c-j))
        hi=min(a+b,c+j)
        if hi>=lo:yield j,(hi-lo)//2+1

def run(N):
    s=0
    for v in combinations_with_replacement(range(1,N+1),m):
        E=[1]
        for n in v:
            E=[c+d*n for c,d in zip(E+[0],[0]+E)]
        multi=factorial(m)//prod(factorial(c) for c in Counter(v).values())
        S=sum(v)
        a=sum(M*sum(c*weight(S,j,k) for k,c in enumerate(E)) for j,M in spin(tuple(x-1 for x in v)))
        s+=-((-a*multi*(1<<(m+1)))//prod(n*n for n in v))
    J=N//3
    def tail(q):return 6*q*q/(1-q)**4-sum((j**3-j)*q**j for j in range(J+1))
    near=F(8*40*3*(64*(N+7)+704)*16,N+1)*F(3,4)**(N+1)
    low=F(13271040,N**3)
    high=F(64*324,N**2)*(tail(F(2,3))+tail(F(1,2)))
    B=F(s,D)-4*(8*L0)**m+near+low+high
    print(N,float(F(s,D)-4*(8*L0)**m), float(near+low+high),float(B),flush=True)
    return B

if __name__=='__main__':
    from sys import argv
    for n in map(int,argv[1:] or ['100']):
        upper=run(n)
        if n==100:
            assert upper < -4
            print('proved: G_3 axial midpoint Hessian below -4')