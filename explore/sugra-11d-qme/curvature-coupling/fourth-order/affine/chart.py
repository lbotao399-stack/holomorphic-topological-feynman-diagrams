"""Exact checks for the rank-two companion, resonances, and tensor divisibilities."""

from collections import defaultdict
from itertools import product
from math import comb

import sympy as s


def wedge(left, right):
    out = defaultdict(int)
    for p, v in left.items():
        for q, w in right.items():
            if set(p).isdisjoint(q):
                sign = (-1) ** sum(i > j for i in p for j in q)
                out[tuple(sorted(p + q))] += sign * v * w
    return {k: s.cancel(v) for k, v in out.items() if s.cancel(v)}


def add(*args):
    out = defaultdict(int)
    for expr in args:
        for k, v in expr.items():
            out[k] += v
    return {k: s.cancel(v) for k, v in out.items() if s.cancel(v)}


def differential(f):
    return {(i,): s.diff(f, z) for i, z in enumerate(coords) if s.diff(f, z) != 0}


def build(zz):
    return add(
        wedge(differential(p), differential(zz + c * q)),
        wedge(differential(zz * y + b * y**2 / 2 - z**2 / 2), differential(q)),
        wedge(differential(-(y**2) / 2), differential(z)),
    )


def field(form):
    top = wedge(form, form)
    return s.Matrix(
        [
            s.cancel((-1) ** i * top.get(tuple(j for j in range(5) if j != i), 0) / 2)
            for i in range(5)
        ]
    )


p, q, x, y, z, b, c, h = s.symbols("p q x y z b c h")
coords = (p, q, x, y, z)
D = field(build(x))
J = D.jacobian((x, y, z)).subs({x: 0, y: 0, z: 0})
assert J == s.Matrix([[0, 0, 0], [0, 1, 0], [0, -c, 0], [0, 0, 1], [1, b, 0]])
shear = build(x + h * q)
assert shear[(0, 1)].subs({x: -h * q, y: 0, z: 0}).expand() == h + c
Js = field(shear).jacobian((x, y, z)).subs({x: -h * q, y: 0, z: 0})
assert s.simplify(Js[2:, :].det() + c + h) == 0
P = c * p + x * y + b * y**2 / 2 - z**2 / 2
Q = q + x / c
xx = x / c
assert s.Matrix([P, Q, xx, y, z]).jacobian(coords).det() == 1
B = s.Matrix([[0, -1, 0], [0, 0, 1], [c, b, 0]])
assert s.simplify((B**2).trace() - 2 * b) == s.simplify((B**3).trace() + 3 * c) == 0
normal = add(
    wedge(differential(P), differential(Q)),
    wedge(differential(-(y**2) / 2), differential(z)),
    wedge(differential(xx), differential(x * y + b * y**2 / 2 - z**2 / 2)),
)
assert normal == build(x)
print("companion area, normal determinant, constant background and traces: verified")
for r in range(7):
    assert comb(2 * r + 1, r) == comb(2 * r + 1, r + 1)
    assert (r + 1) * comb(2 * r + 1, r) == (2 * r + 1) * comb(2 * r, r)
    if r >= 1:
        alpha = s.Matrix([-1, 2, 0])
        ones = s.ones(3, 1)
        beta = r * ones - alpha
        e = s.eye(3)
        A = (r + 1) * e - e[:, 0] * alpha.T
        if r == 1:
            assert A[:, 1] == 2 * (e[:, 1] - e[:, 0])
        else:
            T = s.Matrix.hstack(*(beta + ones).T.nullspace())
            assert (A * T).rank() == 2 and ones.T * A * T == s.zeros(1, 2)
print(
    "shear projection coefficients at r=0..6 and extra resonance directions: verified"
)
for n in [5, 6]:
    # A multilinear tensor zero on tests involving all three differences has dimension three.
    combos = list(product(range(3), repeat=n))
    u, v = s.eye(2).tolist()
    d = [u, v, [-1, -1]]
    rows = []
    for word in combos:
        if len(set(word)) < 3:
            continue
        row = [1]
        for i in word:
            row = [a * x for a in row for x in d[i]]
        rows.append(row)
    # rank lower bound by small modular elimination
    pivots = {}
    for row in rows:
        while any(row):
            j = next(i for i, x in enumerate(row) if x)
            if j not in pivots:
                pivots[j] = [x * pow(row[j], -1, 1009) % 1009 for x in row]
                break
            row = [(x - row[j] * y) % 1009 for x, y in zip(row, pivots[j])]
    assert len(pivots) == 2**n - 3
    assert 4 * (n - 1) > 10 - n + 2 * n
    print("mode-one slots", n, "mixed rank", len(pivots), "remaining dimension", 3)
for R in range(7):
    assert 7 - R + 3 * (R + 1) - 3 * R == 10 - R
    if R <= 4:
        for ell in range(12):
            assert (3 * R - 4 * ell - (6 - R) >= 10) == (ell <= R - 4)
    else:
        assert 6 > 10 - R
print("degrees and final scaling inequalities: verified")
