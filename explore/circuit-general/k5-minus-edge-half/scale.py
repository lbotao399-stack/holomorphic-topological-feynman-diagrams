"""Exact check of the two elliptic scale masters on a positive shape."""
from fractions import Fraction as F
from math import prod
from itertools import combinations

import sympy as S

from check import DUAL, converges, nullities, rank_two

null = nullities(DUAL)
rest = (1, 2, 3, 1, 1, 1, 1, 1, 1)
coeff = [0, 0, 0]
for tree in combinations(range(9), 4):
    mask = sum(1 << j for j in tree)
    if null[mask]:
        continue
    complement = [i for i in range(9) if not (mask >> i & 1)]
    power = sum(i < 3 for i in complement)
    coeff[power] += prod(rest[i] for i in complement)
assert coeff == [3, 48, 176]
assert coeff[1]**2 - 4*coeff[0]*coeff[2] == 192
print("cotree polynomial coefficients", coeff, "discriminant 192")

s = S.Symbol("s")
p = sum(x*s**j for j, x in enumerate(coeff))
a, b = S.symbols("a b")
n = S.symbols("n0:4")
N = sum(x*s**j for j, x in enumerate(n))
numerator = (a+b*s)*p**2 + s*p*S.diff(N,s) + (p-3*s*S.diff(p,s))*N/2
alpha = ((F(1,2),1,2,1,1,1,2,2,2), (F(1,2),2,2,1,1,1,1,2,2))
expected = (((F(-1,96), F(-5,64)), (F(1,16),F(143,96),F(34,3),F(55,2))),
            ((F(43,33792), F(5,528)), (F(-43,5632),F(-2,11),F(-1459,1056),F(-10,3))))
rows = []
for i, powers in enumerate(alpha):
    q = F(5,2)
    r = sum(powers[:3])
    assert r == q+i+1 and converges(powers, q, null)
    power = int(r-F(1,2))
    eqs = S.Poly(numerator-s**power,s).all_coeffs()
    sol = S.solve(eqs, (a,b,*n))
    row = tuple(F(sol[x]) for x in (a,b))
    ns = tuple(F(sol[x]) for x in n)
    assert S.expand((numerator-s**power).subs(sol)) == 0
    assert (row,ns) == expected[i]
    assert ns[-1] == -2*coeff[-1]*row[1]
    rows.append(row)
    print("shape row", row, "exact primitive numerator", ns)
assert rank_two(rows) == F(5,6488064)
print("two-class determinant", rank_two(rows))
