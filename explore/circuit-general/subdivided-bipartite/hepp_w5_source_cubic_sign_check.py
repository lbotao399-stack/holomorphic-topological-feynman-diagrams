"""Exact-decimal enclosures for the signed cubic source-line classification."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
import sys

def atan_interval(q,n):
    x=F(1,q)
    a=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(a,b),max(a,b)

def pi_interval(n):
    a,b=atan_interval(5,n)
    c,d=atan_interval(239,n)
    return 16*a-4*d,16*b-4*c

def bound(c,p):
    lo,hi=p
    return (sum(min(x*lo**e,x*hi**e) for x,e in zip(c,(3,5,7))),
            sum(max(x*lo**e,x*hi**e) for x,e in zip(c,(3,5,7))))

def sign_bound(c):
    if not any(c): return 0,(F(0),F(0))
    # A nonzero rational polynomial at transcendental pi cannot vanish.
    n=8
    while True:
        a,b=bound(c,pi_interval(n))
        if a>0:return 1,(a,b)
        if b<0:return -1,(a,b)
        n*=2

def divpos(u,v):
    assert 0<v[0]<=v[1] and 0<=u[0]<=u[1]
    return u[0]/v[1],u[1]/v[0]

def decimal(I,k=15):
    scale=10**k
    a,b=I
    lo=a.numerator*scale//a.denominator
    hi=-((-b.numerator*scale)//b.denominator)
    def fmt(x):
        sign="-" if x<0 else ""
        i,j=divmod(abs(x),scale)
        return f"{sign}{i}.{j:0{k}d}"
    return [fmt(lo),fmt(hi)]

def root_decimal(I,k=15):
    a,b=I
    assert 0<a<=b
    scale=10**k
    lo=isqrt(a.numerator*scale**2//a.denominator)
    hi=isqrt(b.numerator*scale**2//b.denominator)+1
    return decimal((F(lo,scale),F(hi,scale)),k)

def packet(data):
    assert data["source_tag"]=="cubic-S-plus-tA-source-20261221"
    C=tuple(map(F,data["full_s3_pi3_pi5_pi7"]))
    assert len(C)==3
    S=(F(-2741663,1020600),F(-643541,11975040),F(117199,3548160))
    a=tuple(x-y for x,y in zip(S,C)); edge=tuple(x+2*y for x,y in zip(S,C))
    sc,_=sign_bound(C); sa,_=sign_bound(a); se,_=sign_bound(edge)
    assert sign_bound(S)[0]==1
    pi=pi_interval(64)
    ans={"cubic_sign":sc,"linear_sign":sa,"derivative_at_one_sign":se,
         "cubic_decimal_interval":decimal(bound(C,pi)),
         "linear_decimal_interval":decimal(bound(a,pi))}
    if sc*sa<0:
        # Nonzero root squared is |a|/|C|; extremum squared is one third of that.
        U=bound(tuple(sa*x for x in a),pi)
        V=bound(tuple(sc*x for x in C),pi)
        if U[0]>0 and V[0]>0:
            x,y=divpos(U,V)
            ans["positive_nonzero_root_interval"]=root_decimal((x,y))
            ans["positive_extremum_interval"]=root_decimal((x/3,y/3))
    return ans

if __name__=="__main__":
    print(json.dumps(packet(json.loads(Path(sys.argv[1]).read_text())),indent=2))
