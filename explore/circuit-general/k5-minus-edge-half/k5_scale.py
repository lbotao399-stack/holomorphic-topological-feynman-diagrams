"""Exact checks of the elliptic scale reduction for integer-index K5."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
import sympy as S


def nullity(edges):
    parents = list(range(5))

    def root(i):
        while parents[i] != i:
            i = parents[i]
        return i

    result = 0
    for i, j in edges:
        i, j = root(i), root(j)
        if i == j:
            result += 1
        else:
            parents[i] = j
    return result


edges = tuple(combinations(range(5), 2))
coeff = [0, 0, 0, 0]
shape = (1, 2, 3, 4, 1, 1, 1, 1, 1, 1)
for tree in combinations(range(10), 4):
    if nullity(edges[i] for i in tree):
        continue
    complement = set(range(10)) - set(tree)
    coeff[sum(i < 4 for i in complement)] += prod(shape[i] for i in complement)
assert coeff == [1, 30, 280, 800]
s = S.Symbol("s")
P = sum(x*s**i for i, x in enumerate(coeff))
assert S.discriminant(P, s) == 32000
print("cotree polynomial coefficients", coeff, "discriminant 32000")

d0, d1 = S.symbols("d0 d1")
n = S.symbols("n0:6")
N = sum(x*s**i for i, x in enumerate(n))
numerator = (d0+d1*s)*P**2 + P*S.diff(N,s) - S.Rational(3,2)*S.diff(P,s)*N
witnesses = ((1,1,1,2,1,2,1,2,2,2), (1,1,2,2,1,1,1,2,2,2))
q = F(5,2)
expected = ((F(-11,1600), F(-1,5)), (F(-1,800), F(11,4800)))
exact = []
for i, alpha in enumerate(witnesses):
    assert sum(alpha) == 6*q
    for mask in range(1,(1<<10)-1):
        chosen = [j for j in range(10) if mask >> j & 1]
        margin = sum(alpha[j] for j in chosen) - q*nullity(edges[j] for j in chosen)
        assert margin > 0
    r = sum(alpha[:4])
    assert r == 5+i
    equations = S.Poly(numerator-s**(r-1), s).all_coeffs()
    sol = S.solve(equations, (d0,d1,*n))
    row = tuple(F(sol[x]) for x in (d0,d1))
    coefficients = tuple(F(sol[x]) for x in n)
    assert row == expected[i]
    assert S.expand((numerator-s**(r-1)).subs(sol)) == 0
    assert coefficients[-1] == -2*coeff[-1]*row[1]
    exact.append((r, row, coefficients))
    print("shape row", row, "exact primitive numerator", coefficients)
a, b = expected
det = a[0]*b[1]-a[1]*b[0]
assert det == F(-2041,7680000)
print("two-class determinant", det)
