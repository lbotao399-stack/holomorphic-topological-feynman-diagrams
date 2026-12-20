"""Exact finite parts and independent scalar moment controls."""
from sympy import (symbols, integrate, expand, apart, limit, simplify, atan, atanh,
                   Rational, log)

t=symbols("t",positive=True)
A=(t**-2+1-t**2-t**4)/2
B=(t**-2-1-t**2+t**4)/2

def fin(const,C,D):
    P=integrate(expand(C),t)
    Q=integrate(expand(D),t)
    Q-=Q.subs(t,1)
    R=apart(const-P/(1+t*t)-Q/(1-t*t),t)
    out=integrate(R,t)+P*atan(t)+Q*atanh(t)
    return (R,simplify(limit(out,t,1,dir='-')-limit(out,t,0,dir='+')))

rd,d=fin(4*t/3-2/t**5+Rational(34,15)/t,
         -2*(A+A.subs(t,1/t)/t**2),
         2*(B+B.subs(t,1/t)/t**2))
rn,n=fin(2*(t**5+t)-Rational(4,3)/t**5+Rational(128,105)/t,
         -2*(t*t*A+A.subs(t,1/t)/t**4),
         -2*(t*t*B+B.subs(t,1/t)/t**4))
assert d== -Rational(272,225)+Rational(32,15)*log(2)
assert n== Rational(2672,11025)+Rational(64,105)*log(2)
print("Dirichlet rational remainder:",rd)
print("Neumann rational remainder:",rn)
print("Exact finite parts:",d,";",n)

import numpy as np
from scipy.integrate import quad
def ker(x,dirichlet):
    if x==0: return 0.
    if x==1: return (1 if dirichlet else -1)/3
    r=abs(1-x); s=1+x; d=4*x; q=np.sqrt(d)
    an=np.sign(1-x)
    term=an*s*s*(1-r*np.arctan(q/r)/q)
    term2=r*r*(s*np.arctanh(q/s)/q-1)
    if dirichlet:
        return -(2/3)*(1+an)+2/d*(term+term2)
    return (2/3)*(1-an)+2/d*(term-term2)
for U in (20,80,160):
    a=sum(quad(lambda x:ker(x,True),l,r,epsabs=1e-10)[0]
          for l,r in ((0,1),(1,2),(2,U)))+32*np.log(U)/15
    b=sum(quad(lambda x:x*ker(x,False),l,r,epsabs=1e-10)[0]
          for l,r in ((0,1),(1,2),(2,U)))+64*np.log(U)/105
    print("upper=%d: Dirichlet finite part %.12g, Neumann %.12g"%(U,a,b))
    assert abs(a-float(d))<.001 and abs(b-float(n))<.001
