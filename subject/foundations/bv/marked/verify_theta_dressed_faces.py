#!/usr/bin/env python3
"""Replay shifted-simplex moments and elementary dressed central marks."""
from fractions import Fraction as F
from itertools import product
from math import asin, comb, factorial, pi, prod, sqrt
from random import Random
import sympy as sp

def shifted_moment(lows, exps):
    d = len(lows)
    mass = 1-sum(lows)
    if mass < 0:
        return F(0)
    total = F(0)
    for j in product(*(range(k+1) for k in exps)):
        total += (mass**(d-1+sum(j))
                  * prod(comb(k,i)*a**(k-i)*factorial(i)
                         for a,k,i in zip(lows,exps,j))
                  / factorial(d-1+sum(j)))
    return factorial(d-1)*total

def literal_moment(lows, exps):
    """Independent order-by-order integration in the original fractions."""
    d = len(lows)
    s = sp.symbols(f"s:{d-1}")
    rest = 1-sum(s)
    f = rest**exps[-1]*prod(x**m for x,m in zip(s,exps))
    for i in reversed(range(d-1)):
        f = sp.integrate(f,(s[i],sp.Rational(lows[i]),1-sum(s[:i])-sum(lows[i+1:])))
    return F(f*factorial(d-1))

rng = Random(67202)
checks = 0
for d in range(1,5):
    for _ in range(12):
        exps = [rng.randrange(4) for _ in range(d)]
        lows = [F(rng.randrange(1,5),11*d) for _ in range(d)]
        assert shifted_moment(lows,exps)==literal_moment(lows,exps)
        checks+=1
print("exact shifted-simplex vs literal moments:",checks)

def rectangle(m,n=256):
    x = 1/sqrt(2)
    h = x/n
    tot = 0.
    for i in range(n+1):
        u = h*i
        wi = 1 if i in (0,n) else (4 if i%2 else 2)
        for j in range(n+1):
            v = h*j
            wj = 1 if j in (0,n) else (4 if j%2 else 2)
            tot += wi*wj*(1-2*u*u)*(1-2*v*v)/(1+u*u+v*v)**(2.5+m)
    return tot*6/pi*(h/3)**2

phi = asin(1/sqrt(3))
targets = [4*(7*phi+sqrt(2))/pi-7,
          (9*pi-36*phi+4*sqrt(2))/(15*pi),
          (63*pi-252*phi+124*sqrt(2))/(315*pi),
          (1539*pi-6156*phi+2972*sqrt(2))/(8505*pi)]
for m,expected in enumerate(targets):
    err = abs(rectangle(m)-expected)
    assert err<2e-10
    print("central conductance moment",m,f"{expected:.15f}",f"quadrature error {err:.3g}")

def path_currents(lengths,src_w,internal,times):
    T = [sum(line) for line in times]
    gam = [1/x/sum(1/u for u in T) for x in T]
    sigma = [sum(v*sum(ts[j+1:])/x for j,v in enumerate(ss))
             for ss,ts,x in zip(internal,times,T)]
    currents = []
    for k,l in enumerate(lengths):
        first = gam[k]*(src_w+sum(sigma))-sigma[k]
        currents += [first+sum(internal[k][:j]) for j in range(l)]
    return currents

def grounded(lengths,src_w,internal,times):
    n = sum(lengths)-2
    w = n-1
    u = n
    edges = []
    j = 0
    for l in lengths:
        chain = [w,*range(j,j+l-1),u]
        j += l-1
        edges += list(zip(chain,chain[1:]))
    L = sp.zeros(n,n)
    cols = []
    for (a,b),t in zip(edges,sum(times,[])):
        x = sp.zeros(n,1)
        x[a] = 1
        if b != u:
            x[b] = -1
        L += x*x.T/sp.Rational(t)
        cols.append(x)
    src = sp.Matrix(sum(internal,[])+[src_w])
    v = L.inv()*src
    return [F((x.T*v)[0])/t for x,t in zip(cols,sum(times,[]))]

nc = 0
for lengths in ((1,2,2),(1,3,3),(2,2,3),(1,4,4)):
    for _ in range(12):
        ss = [[rng.randrange(-5,6) for _ in range(l-1)] for l in lengths]
        tt = [[F(rng.randrange(1,8),rng.randrange(1,9)) for _ in range(l)] for l in lengths]
        lam = rng.randrange(-5,6)
        assert path_currents(lengths,lam,ss,tt)==grounded(lengths,lam,ss,tt)
        nc+=sum(lengths)
print("exact original-current entries vs grounded Laplacian:",nc)

# First outer path of Theta122, equal cutoffs, weighted by its
# own split u (a simplex moment control rather than a color claim).
# Conditional integral int_0^L u(1-2Yu)du versus independent literal
# simplex samples; L=min(1/2,1/X,1/(2Y)).
N=70000
direct=conditional=0.
winners=[0,0,0]
for _ in range(N):
    g=[rng.gammavariate(a,1.) for a in (1.5,.5,.5)]
    X,Y=g[0]/g[1],g[2]/g[1]
    u,v=rng.random(),rng.random()
    if u<=.5 and X*u<=1. and Y*u<=min(v,1-v):
        direct+=u
    upper=(.5,1/X,1/(2*Y))
    k=min(range(3),key=upper.__getitem__)
    winners[k]+=1
    L=upper[k]
    conditional+=L*L/2-2*Y*L**3/3
assert all(winners) and abs(direct-conditional)/N<.003
print("weighted outer-face sector control",winners,
      "sampled",f"{direct/N:.8f}","conditioned",f"{conditional/N:.8f}")
s=sp.symbols("s",positive=True)
primitive=sp.log((s-1)/(s+1))/2+1/s+1/(3*s**3)
assert sp.cancel(sp.diff(primitive,s)-1/(s**4*(s**2-1)))==0
print("exact radial log primitive for a weighted wedge monomial: PASS")
