"""Direct two-position Ward calculation over integer matrix units."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


def partitions(pattern):
    # Every possible equality pattern of eight row and column indices.
    if len(pattern) == 8:
        yield pattern
        return
    for x in range(2 + max(pattern, default=-1)):
        yield from partitions(pattern + (x,))


def channels(indices):
    a, b, x, y = [(indices[i], indices[i + 1]) for i in range(0, 8, 2)]

    def tr(l, r, s, t):
        return int(l[1] == r[0] and r[1] == s[0] and s[1] == t[0] and t[1] == l[0])

    def pair(l, r, s, t):
        return tr(l, r, s, t) - tr(l, r, t, s) - tr(r, l, s, t) + tr(r, l, t, s)

    # pair(l,r,s,t) = Tr([l,r][s,t]).
    # Tr(l[[r,x],y]) = Tr([y,l][r,x]).
    # Tr(l[x,[r,y]]) = Tr([l,x][r,y]).
    return (
        pair(a, b, x, y),
        pair(y, a, b, x),
        pair(y, b, a, x),
        pair(a, x, b, y),
        pair(b, x, a, y),
    )


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def wedge(a, b):
    # Integral of d f(v,0) wedge d g(w,0) on 0<v<w<1.
    # f=x^p y^r, g=x^q y^s. No derivative acts on v or w.
    p, r = a
    q, s = b
    if r == 0 and s == 1 and p:
        return F(p, p * (p + q + 1))
    if r == 1 and s == 0 and q:
        return -F(q, (p + 1) * (p + q + 1))
    return F()


def test(a, b, x):
    # Ghost c=xi f A+eta g B, scalar X=h X. The second scalar Y
    # is evaluated at the basepoint. Apply the classical derivation
    # before taking the triangular integral. Strip i g from Q0.
    y0 = (0, 0)
    variation = (
        wedge(add(a, b), x),
        -wedge(a, add(b, x)),
        wedge(b, add(a, x)),
        -int(b == y0) * wedge(a, x),
        int(a == y0) * wedge(b, x),
    )
    # Separately evaluate the fan, with X at (1,0).
    fan = (0, wedge(a, b) * int(not x[1]), -wedge(b, a) * int(not x[1]), 0, 0)
    return variation, fan


def main():
    c = Counter(channels(p) for p in partitions(()))
    assert sum(c.values()) == 4140
    coeffs = 0
    exact = 0
    nonzero = 0
    for p, q, r in product(range(11), repeat=3):
        for xa, xb, xx in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            var, fan = test((p, xa), (q, xb), (r, xx))
            coeffs += 1
            for color, multiplicity in c.items():
                s = sum(x * y for x, y in zip(var, color))
                t = sum(x * y for x, y in zip(fan, color))
                assert s == -t
                exact += multiplicity
                nonzero += multiplicity * int(bool(t))
    moments = 0
    for p, q in product(range(32), repeat=2):
        # Monomial moment fixed by the two Pauli probes.
        lhs = wedge((p + 1, 0), (q, 1)) / (p + 1)
        rhs = F(1, p + 1) * F(1, p + q + 2)
        assert lhs == rhs
        moments += 1
    print(
        json.dumps(
            {
                "row_and_column_equality_patterns": sum(c.values()),
                "distinct_color_tuples": len(c),
                "profile_tests": coeffs,
                "signed_ward_comparisons": exact,
                "nonzero_fans": nonzero,
                "ordered_kernel_moments": moments,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
