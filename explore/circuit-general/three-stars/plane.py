"""Stokes reduction for a product of three integer-index triangle integrals.

Use b=conj(z), F=P01-P10, X=log|z|^2, Y=log|z-1|^2.
A row i,j,k,l,r,n,p,q,c integrates
    c z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n X^p Y^q
against plane area divided by pi. Keep the constant term of the thin
horizontal strip cutoff first, then the three circular cutoffs.
"""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from math import comb

from boundary import boundary


def choose(a, t):
    return comb(a,t) if a >= 0 else (-1)**t * comb(t-a-1,t)


@lru_cache(None)
def split(i,j):
    """Polynomial and principal parts of z^i(z-1)^j."""
    if j == 0 or (i == 0 and j < 0):
        return ((i, j, 1),)
    out = []
    # Principal parts at zero and one.
    for t in range(-i):
        out.append((i+t, 0, (-1)**((j+t)%2)*choose(j,t)))
    for t in range(-j):
        out.append((0, j+t, choose(i,t)))
    for t in range(i+j+1):
        out.append((i+j-t, 0, (-1)**t*choose(j,t)))
    return tuple(v for v in out if v[2])


@lru_cache(None)
def divisions(i,j,k,l,r):
    """Separate pure diagonal poles and an ordinary tensor product."""
    out = defaultdict(int)
    def add(a,b,h,t,v):
        # (z-s)^a, (b-s)^h with s specified by b and all other b factors unchanged.
        for m,d,e in split(0 if b else a, a if b else 0):
            for u,w,f in split(k+(0 if b else h), l+(h if b else 0)):
                out[m,d,u,w,t] += v*e*f
    if r <= 0:
        for t in range(1-r):
            for a,b,c in split(i-r-t,j):
                for u,w,f in split(k+t,l):
                    out[a,b,u,w,0] += (-1)**t*comb(-r,t)*c*f
    else:
        for a,b,c in split(i,j):
            power, hub = a+b, int(b!=0)
            # Taylor jet at z=b.
            for t in range(r if power < 0 else min(r,power+1)):
                add(0, hub, power-t, r-t, c*choose(power,t))
            # At the finite pole, expand (z-b)^(-r) in z-s.
            if power < 0:
                for t in range(-power):
                    add(power+t, hub, -r-t, 0, c*(-1)**r*comb(r-1+t,t))
            # Polynomial division at infinity in powers of z-s.
            for t in range(power-r+1):
                add(power-r-t, hub, t, 0, c*comb(r-1+t,t))
    return tuple((key,v) for key,v in out.items() if v)


def derivative(n,p,q):
    """Factors in the z derivative of F^n X^p Y^q."""
    if n:
        yield 0,-1,n-1,p+1,q,n
        yield -1,0,n-1,p,q+1,-n
    if p:
        yield -1,0,n,p-1,q,p
    if q:
        yield 0,-1,n,p,q-1,q


def reduce_plane(rows):
    # Every differentiation of a transcendental factor reduces weight by one.
    levels = [defaultdict(int) for _ in range(7)]
    def put(i,j,k,l,r,n,p,q,v):
        if v:
            level = levels[2*n+p+q]
            for key,w in divisions(i,j,k,l,r):
                level[key+(n,p,q)] += v*w
    for i,j,k,l,r,n,p,q,c in rows:
        if min(n,p,q)<0 or n+p+q>3:
            raise ValueError('Expected a product of at most three triangle factors')
        put(i,j,k,l,r,n,p,q,Q(c))
    rational = Q()
    ordinary, diagonal = defaultdict(int), defaultdict(int)
    for level in reversed(levels):
        while level:
            (i,j,k,l,r,n,p,q),v = level.popitem()
            if not v:
                continue
            if r:
                assert not (i or j)
                if r > 1:
                    c = v/(r-1)
                    rational -= c*boundary(0,0,k,l,r-1,n,p,q)
                    for a,b,m,x,y,w in derivative(n,p,q):
                        put(a,b,k,l,r-1,m,x,y,c*w)
                elif not n%2:
                    # Reflect z and b. (R(b)-R(z))/(2(z-b)) has no diagonal pole.
                    if k or l:
                        for key,u in divisions(0,0,k,l,1):
                            if not key[-1]:
                                level[key+(n,p,q)] += v*u/2
                        for key,u in divisions(k,l,0,0,1):
                            if not key[-1]:
                                level[key+(n,p,q)] -= v*u/2
                elif n == 1 or k < 0 or l < 0:
                    diagonal[(k,l,n,p,q)] += v
                else:
                    # Only the cubic F term with polynomial coefficient remains.
                    # Tangential differentiation kills (z-b)^(-1).
                    h,d = (k+1,0) if l==0 else (0,l+1)
                    c = v/(h+d)
                    rational += c*(boundary(0,0,h,d,1,n,p,q)+boundary(h,d,0,0,1,n,p,q))
                    for a,b,m,x,y,w in derivative(n,p,q):
                        put(a,b,h,d,1,m,x,y,-c*w)
                        put(a+h,b+d,0,0,1,m,x,y,-c*w)
                continue
            if -1 in (i,j):
                if -1 in (k,l):
                    ordinary[(i,j,k,l,n,p,q)] += v
                    continue
                i,j,k,l = k,l,i,j
                v *= (-1)**n
            a,b = (i+1,0) if j==0 else (0,j+1)
            c = v/(a+b)
            rational += c*boundary(a,b,k,l,0,n,p,q)
            for u,t,m,x,y,w in derivative(n,p,q):
                put(a+u,b+t,k,l,0,m,x,y,-c*w)
    return rational, {k:v for k,v in ordinary.items() if v}, {k:v for k,v in diagonal.items() if v}


def evaluate(reduction):
    """Return coefficients, refusing any residual diagonal functional."""
    from ordinary import labels
    rational, ordinary, diagonal = reduction
    if diagonal:
        raise ArithmeticError(f"Residual diagonal integrals {diagonal}")
    result = defaultdict(int)
    result["1"] = rational
    for key, value in ordinary.items():
        if key[4] == 3:
            raise ArithmeticError("An unexpected cubic ordinary residue remains")
        for word, multiplier in labels(*key).items():
            result[word] += value*multiplier
    result = {word: str(v) for word,v in sorted(result.items()) if v}
    if not set(result) <= {"1","z3","z5","z3*z3"}:
        raise ArithmeticError("Unexpected period")
    return result
