"""Ordered Wilson fusion. Exact exterior products, Schwinger moments and jets."""

from fractions import Fraction
from itertools import product
from math import comb, factorial

import sympy as sp


def wedge(*args):
    out = {(): sp.S.One}
    for form in args:
        new = {}
        for left, c in out.items():
            for right, d in form.items():
                if set(left).intersection(right):
                    continue
                sign = (-1) ** sum(i > j for i in left for j in right)
                key = tuple(sorted(left + right))
                new[key] = new.get(key, 0) + sign * c * d
        out = {key: val for key, val in new.items() if val != 0}
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def edge(point1, point2):
    # Topological and antiholomorphic coordinates, each paired with its slot.
    diff = []
    for (x, i), (y, j) in zip(point1, point2, strict=True):
        diff.append((x - y, {(k,): c for k, c in [(i, 1), (j, -1)] if k is not None}))
    ans = {}
    for i in range(3):
        for k, coef in wedge(diff[(i + 1) % 3][1], diff[(i + 2) % 3][1]).items():
            ans[k] = ans.get(k, 0) + (1 if i else sp.S.Half) * diff[i][0] * coef
    return ans


# u, v, z, Z, W stand for barred positions. The unbarred external test is inserted below.
u, v, z, Z, W = sp.symbols("u v z Z W")
s0, s1, s2, t, T = sp.symbols("s0 s1 s2 t T")
# Iterated pushforward in (3.4) puts the child volume BEFORE the outer leaf.
X = ((t, 2), (u, 3), (z, 4))
Y = ((T, 6), (v, 7), (Z, 8))


def leaf(time, slot, loc):
    return ((time, slot), (loc, None), (0, None))


first = edge(leaf(s0, 0, 0), X)
second = edge(leaf(s1, 1, W), X)
internal = edge(X, Y)
one = wedge(first, {(2,): 1}, second)
assert one == {(0, 1, 2, 3, 4): -W * z}
same = edge(leaf(s1, 1, 0), X)
outer = edge(leaf(s2, 5, 0), Y)
assert not wedge(first, internal, same, outer, {(6,): 1})
assert not wedge(internal, internal)
R, r, p0 = sp.symbols("R r p0")
third = ((R, 9), (r, 10), (p0, 11))
assert not wedge(internal, edge(Y, third), edge(third, X))
print("exterior products: single, same-line, double edge, triangle PASS")


def tree(loc):
    out = wedge(first, internal, second, edge(leaf(s2, 5, loc), Y), {(6,): 1})
    assert len(out) == 1
    return out[tuple(range(9))]


left = tree(0)
right = tree(W)
assert sp.expand(left + W * z * (u * Z - v * z)) == 0
assert sp.expand(right + W * z * ((u - W) * Z - (v - W) * z)) == 0
print("two orientations:", sp.factor(left), sp.factor(right))

a, b, g, d = sp.symbols("a b g d", positive=True)
H = sp.Matrix([[a + b + g, -g], [-g, g + d]])
D = H.det()
C = H.inv()
mean = C * sp.Matrix([b * W, 0])
lam = sp.factor(b - b * b * C[0, 0])
theta = sp.factor(a * mean[0] / (lam * W))


def wick(poly):
    # Insert two unbarred Z's by Gaussian integration by parts.
    for _ in range(2):
        poly = C[1, 0] * sp.diff(poly, z) + C[1, 1] * sp.diff(poly, Z)
    return sp.factor(poly.subs({u: mean[0], v: mean[1]}))


assert sp.cancel(wick(left) + 2 * g * b * W**2 / D**2) == 0
assert sp.cancel(wick(right) - 2 * g * a * W**2 / D**2) == 0
for got, want in zip(
    (a * mean[0], d * mean[1], b * (mean[0] - W)),
    (theta * lam * W, (1 - theta) * lam * W, -lam * W),
    strict=True,
):
    assert sp.cancel(got - want) == 0
print("both Wick moments and all left jet factors PASS")

rho, p, th, scale = sp.symbols("rho p th scale", positive=True)
eta = scale * (1 - th) / p
sub = {a: scale * th / p, b: scale / (1 - p), g: eta / (1 - rho), d: eta / rho}
jac = sp.factor(
    sp.Matrix(list(sub.values())).jacobian([rho, p, th, scale]).det(method="domain-ge")
)
density = sp.factor((2 * a * b * b * g * g * d / D**4).subs(sub) * jac)
assert sp.cancel(density**2 - (2 * rho * th * scale) ** 2) == 0
assert sp.cancel(lam.subs(sub) - scale) == 0
assert sp.cancel(theta.subs(sub) - th) == 0
print("signed measure in rho,p,theta,lambda:", density)
count = 0
for i, j, k in product(range(10), repeat=3):
    n = i + j + k
    integrated = (
        (-1) ** k
        * sp.Rational(factorial(n + 1), factorial(i) * factorial(j) * factorial(k))
        * sum((-1) ** l * sp.Rational(comb(j, l), i + 2 + l) for l in range(j + 1))
    )
    expect = (-1) ** k * sp.Rational(i + 1, i + j + 2) * comb(n + 1, k)
    assert integrated == expect
    count += 1
print("independent beta expansion:", count, "jet triples PASS")
# t reflection exchanges each open order domain while preserving the four kernels.
time_weights = (a, b, g, d)
raw_times = (s0 - t, s1 - t, t - T, s2 - T)
time_quad = sum(f * x**2 for f, x in zip(time_weights, raw_times, strict=True))
reflection = {x: 2 * T - x for x in (s0, s1, s2, t)}
assert sp.expand(time_quad.xreplace(reflection) - time_quad) == 0
for q in (s0, s1):
    assert sp.expand((s2 - q).xreplace(reflection) + s2 - q) == 0
print("two time reflections PASS")

# Differentiate the formal single-vertex amplitude directly for powers l <= 36.


def falling(n, k):
    return factorial(n) // factorial(n - k)


checked = 0
for ell in range(1, 37):
    for depth in range(ell + 1):
        answer = {}
        for power in range(ell):
            other = ell - 1 - power
            for j in range(depth + 1):
                if power < j or other < depth - j:
                    continue
                # j derivatives on z(first), w(second). The other depth-j
                # terms have the Poisson minus and a derivative on w(first).
                sign = (-1) ** (depth - j) * (-1) ** j
                value = (
                    sign
                    * comb(depth, j)
                    * factorial(depth)
                    * falling(power, j)
                    * falling(other, depth - j)
                )
                exponent = (power - j, other - depth + j)
                answer[exponent] = answer.get(exponent, 0) + value
        assert answer == {
            (i, ell - 1 - depth - i): (-1) ** depth
            * factorial(depth)
            * falling(ell, depth)
            for i in range(ell - depth)
        }
        checked += 1
print("single-vertex determinant polynomials:", checked, "PASS")

# The same derivative beta factors in a three-leaf integral evaluated in
# the two successive spatial integrations, including the ordering half.
for i, j, k in product(range(10), repeat=3):
    split = Fraction(1, 2) * Fraction(i + 1, i + j + 2) * comb(i + j + k + 1, k)
    first = Fraction(factorial(i + 1) * factorial(j), factorial(i + j + 2))
    assert split == first * comb(i + j, i) * Fraction(i + j + 1, 2) * comb(
        i + j + k + 1, k
    )
