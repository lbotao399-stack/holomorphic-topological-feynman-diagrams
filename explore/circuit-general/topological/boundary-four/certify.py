"""Uniform error bounds for simplex.cpp with rational endpoints."""
from fractions import Fraction as F
from math import comb, factorial

N, PREC, LOGS, HALVES = 126, 84, 48, 9
epsilon = F(1, 2**PREC)


def error():
    harmonic = sum(F(1,j) for j in range(1,N+1))
    envelope=[0]+[F(m*m*6**(m-1)*comb(N+m-1,m-1),2**N) for m in range(1,6)]
    e=[F(0) for i in range(6)]
    for step in range(HALVES+1):
        u=F(0)
        for m in range(1,6):
            e[m]+=m*m*(harmonic*u+3*envelope[m-1]/(N+1))+N*epsilon
            u=2*e[m]+(N+1)*epsilon+envelope[m]
    norm=0
    u=F(0)
    for m in range(1,6):
        norm=12**(m-1)+(1+2*m)*m*m*norm
        e[m]+=(1+2*m)*(m*m*u+(LOGS+1)*factorial(m)*epsilon)+F(norm,4**(LOGS+1))
        u=e[m]+2*(LOGS+1)*factorial(m)*epsilon
    return e


def atan_bounds(x,m=28):
    s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(m))
    return s,s+x**(2*m+1)/(2*m+1)


def certify(receipt):
    e=error()
    assert max(e)<F(1,10**11)
    a,b=atan_bounds(F(1,5))
    c,d=atan_bounds(F(1,239))
    lo,hi=16*a-4*d,16*b-4*c
    out={}
    for line in receipt.splitlines():
        n,graph,L,q=line.split()
        n,L,q=int(n),int(L),int(q)
        m=sum(ch>='2' for ch in graph)
        lattice=[1,2,24,48,5760,11520][n]
        dim=n+1-n%2
        radius=L*e[dim]
        center=F(q,2**PREC)
        choices=[lattice*(center+r)*(F(-p,2) if n%2 else 1)/(2*p)**n
                 for r in (-radius,radius) for p in (lo,hi)]
        j=round(choices[0])
        assert max(abs(t-j) for t in choices)<F(1,10000)
        assert graph not in out
        out[graph]=F(j,lattice*2**m)
    return out
