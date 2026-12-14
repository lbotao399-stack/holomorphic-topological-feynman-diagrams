"""Arbitrary endpoint powers via a finite Jacobi sum and a Ward check."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
import runpy
import json

import sympy as sy


def rise(x,j):
    return prod(x+i for i in range(j))


@cache
def mpoly(a,r,u,v):
    """Moment of x^a against the degree-r monic Jacobi polynomial."""
    return (F(rise(a+1-r,r))*rise(u,a)*rise(v,r)
            / (rise(u+v+r-1,r)*rise(u+v,a+r)))


@cache
def shift(m,b):
    return prod(F(rise(1+2*j,3))/rise(m+2*j,3) for j in range(b))


@cache
def tilt(m,b,c):
    return (F(1)*rise(F(1,2),c)*rise(m/2,b)/rise((m+3)/2,b+c)
            * shift(m,b)*rise(2,2*c)/rise(m+1,2*c))


@cache
def slope(m,r,b,c):
    return ((-1)**r * F(rise(1+2*b,2*r))/rise(m+1+2*b,2*r)
            * shift(m,c+r)/shift(m,c))


@cache
def joint(m,a,b,c,d):
    """E[A^a D^b D'^c A'^d], m even, rational or symbolic."""
    if isinstance(m,int):
        m=F(m)
    u,v = F(3,2)+b,m/2+c
    U,V = F(3,2)+c,m/2+b
    return tilt(m,b,c)*sum(slope(m,r,b,c)*mpoly(a,r,u,v)*mpoly(d,r,U,V)
                           /mpoly(r,r,U,V) for r in range(min(a,d)+1))


def symbolic():
    n=sy.Symbol("n", positive=True)
    m=n-2
    def E(a,b=0,c=0,d=0):
        return joint(m,a,b,c,d)
    def diff(j):
        return 3*j/((j+1)*(2*j+1))
    P=(3*joint(F(2),0,2,0,0)*(E(1,2)-E(2,1))
       -E(0,2,1)-2*E(1,1,0,1)+E(2,0,0,1)+2*E(1,1,1))
    S=2*E(1,1)*diff(n/2)-E(2)*diff(n/2-1)
    target=72/(n*(n-1)*(n+1)**2*(n+2))
    assert sy.cancel(P+S-target)==0
    return [str(sy.factor(k)) for k in (P,S,P+S)]


def check():
    direct = runpy.run_path(str(Path(__file__).resolve().parents[2] /
                                "explore/physics/3d-induced-level/fan_sign.py"))["moments"]
    controls={}
    for m in (2,4,6,8,12,20,40):
        rec=direct(m)
        hits=0
        for a,b,c,d in product(range(7),repeat=4):
            if a+b+c+d>6:
                continue
            result=joint(F(m),a,b,c,d)
            assert result==rec(a,b,d,c)==joint(F(m),d,c,b,a),(m,a,b,c,d,result,rec(a,b,d,c))
            hits+=1
        controls[m]=hits
    test=[(6,2,2,1,3),(10,3,1,2,2),(1000,2,3,3,4)]
    for n in range(1,51):
        assert joint(F(2),n,0,0,0)-joint(F(2),0,n,0,0)==F(3*n,(n+1)*(2*n+1))
    return dict(recurrence=controls,examples=[[m,a,b,c,d,str(joint(F(m),a,b,c,d))]
                 for m,a,b,c,d in test],ordered=symbolic())


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
