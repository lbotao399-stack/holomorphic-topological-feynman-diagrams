"""Integrate paths of H+1 segments from polynomial parent moments at T=1."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial, prod

import sympy as sp


def integrate(parent_edges, edge, sources, word, shifts, parent_moment):
    """The direct edge stays in place; the paths are appended in path order.

    sources[i][j] is the H-vector at midpoint j of path i. parent_moment
    returns the parent polynomial for an original current word, at sources
    shifted by +shifts at the tail and -shifts at the head. Its base source
    places all midpoint sources at the head. The result includes the signed
    Jacobian, every original current, and the complete fraction integrals.
    """
    H, k = len(shifts), len(sources)
    if H < 1 or k < 2 or k%2 or not 0 <= edge < parent_edges:
        raise ValueError("expected a retained edge and a positive even number of paths")
    if any(len(rows) != H or any(len(v) != H for v in rows) for rows in sources):
        raise ValueError("each path needs H interior sources of dimension H")
    if any(not (0 <= i < parent_edges+k*(H+1) and 0 <= mu < H) for i,mu in word):
        raise ValueError("original current index out of range")
    m = k//2
    half = sp.Rational(1,2)
    determinant = prod(sp.Matrix(rows).det() for rows in sources)
    if not determinant:
        return sp.Integer(0)
    # Dummies keep the integration variables distinct from caller symbols.
    r = [sp.Dummy("r") for _ in range(k+1)]
    y = [sp.Dummy("y") for _ in range(H)]
    X = [[sp.Dummy("x") for _ in range(H)] for _ in range(k)]
    effective = {s: sum((1-X[i][j])*sources[i][j][mu] for i in range(k) for j in range(H))
                 for mu,s in enumerate(shifts)}
    exterior, factors = [], sp.Integer(1)
    for i,mu in word:
        if i == edge:
            factors *= r[0]*y[mu]
        elif i < parent_edges:
            exterior.append((i,mu))
        else:
            path, segment = divmod(i-parent_edges,H+1)
            offset = sum((X[path][j]-int(segment <= j))*sources[path][j][mu] for j in range(H))
            factors *= r[path+1]*y[mu]+offset

    moment = lru_cache(maxsize=None)(parent_moment)
    result = sp.Integer(0)
    for exponents, split_factor in sp.Poly(factors,*r,*y).terms():
        h, powers = exponents[:k+1], exponents[k+1:]
        ell = sum(powers)
        share = (sp.rf(H+half,h[0])*prod(sp.rf(half,v) for v in h[1:])
                 /sp.rf(H+m+half,ell))
        retained = tuple((edge,mu) for mu,v in enumerate(powers) for _ in range(v))
        response = 0
        for j in range(m+1):
            scalar = (-1)**j*comb(m,j)*sp.rf(H+ell+j+half,m-j)
            for components in combinations_with_replacement(range(H),j):
                inserted = tuple((edge,mu) for mu in components)
                derivative = sp.sympify(moment(tuple(sorted(tuple(exterior)+retained+inserted))))
                for mu in components:
                    derivative = derivative.diff(shifts[mu])
                multiplicity = factorial(j)//prod(factorial(v) for v in Counter(components).values())
                response += scalar*multiplicity*derivative
        result += share*split_factor*sp.sympify(response).xreplace(effective)

    fraction_vars = [v for row in X for v in row]
    integral = 0
    for powers, coefficient in sp.Poly(result,*fraction_vars).terms():
        denominator = 1
        for path in range(k):
            prefix = 0
            for j in powers[path*H:(path+1)*H]:
                prefix += 1+j
                denominator *= prefix
        integral += coefficient/denominator
    sign = (-1)**(m*(H*(H+1)//2))
    return (sign*sp.pi**m*determinant*integral/sp.rf(H+half,m)).expand()
