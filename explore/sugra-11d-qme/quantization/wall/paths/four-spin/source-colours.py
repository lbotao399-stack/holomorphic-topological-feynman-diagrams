"""Cartan tests for the zero-order part of the sourced comparison."""

from itertools import combinations, product
import sympy as sp

assert __debug__
# The 112 integer roots and 128 half-sign roots.
roots = []
for i, j in combinations(range(8), 2):
    for x, y in product((-1, 1), repeat=2):
        a = [0] * 8
        a[i], a[j] = x, y
        roots.append(a)
for v in product((-1, 1), repeat=8):
    if v.count(-1) % 2 == 0:
        roots.append([sp.Rational(z, 2) for z in v])
R = sp.Matrix(roots)
assert len(roots) == 240 and R.T * R == 60 * sp.eye(8)
w = sp.ones(8, 1) / 2
u = sp.Matrix([1] * 4 + [-1] * 4) / 2
for x in (w, u, -w, -u):
    assert list(x) in roots
for v in (w + u, w - u):
    assert list(v) not in roots
print("roots", len(roots), "B on Cartan", tuple((R.T * R / 30).diagonal()))


def moment(X, p, *charges):
    X = sp.Matrix(X)
    assert w.dot(X) == 0 or sp.simplify(w.dot(X)) == 0
    assert u.dot(X) == 0 or sp.simplify(u.dot(X)) == 0
    # Each specified opposite spinor pair still carries its invariant
    # metric entry outside this colour coefficient.
    return sp.simplify(
        2 * sum(X[i] ** p * sp.prod(v[i] / 2 for v in charges) for i in range(8))
    )


D = [1, -1, 0, 0] + [0] * 4
U = [1, -1, sp.I, -sp.I] + [0] * 4
a = moment(D, 2, w, u)
b = moment(U, 4, w, u)
assert moment(U, 2) == 0
assert (a, b) == (sp.Rational(1, 4), sp.Rational(1, 2))
print("two opposite-pair orders", 2 * a, 2 * b)
omega = (sp.I * sp.sqrt(3) - 1) / 2
v = [1, omega, omega**2, 0]
X = v + [0] * 4
Y = [0] * 4 + v
for z in [X, Y]:
    assert moment(z, 2) == moment(z, 4) == 0
assert all(x * y == 0 for x, y in zip(X, Y))
T = sp.Matrix([[moment(z, 3, i) for i in (w, u)] for z in (X, Y)])
assert T.det() == -sp.Rational(9, 2)
print("triple entries", T, "alternating coefficient", T.det())
