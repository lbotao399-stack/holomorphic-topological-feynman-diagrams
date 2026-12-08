"""shared helpers for the wheel-sharp checks"""
import itertools
from fractions import Fraction as F
import flint

def fq(x):
    x = F(x)
    return flint.fmpq(x.numerator, x.denominator)

def spanning_trees(n):
    """spanning trees of W_n as sets of edge indices; edges 0..n-1 spokes (hub,i), n..2n-1 rims (i,i+1)"""
    E = [(0, i) for i in range(1, n + 1)] + [(i, i % n + 1) for i in range(1, n + 1)]
    out = []
    for S in itertools.combinations(range(2 * n), n):
        par = list(range(n + 1))
        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        ok = True
        for e in S:
            u, v = E[e]; ru, rv = f(u), f(v)
            if ru == rv:
                ok = False; break
            par[ru] = rv
        if ok:
            out.append(set(S))
    return out
