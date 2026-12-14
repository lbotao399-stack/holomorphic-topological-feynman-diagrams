"""Scalar fan pairing and an all-weight syzygy at charge ratio -2."""

import json
from fractions import Fraction as F
from math import factorial

import sympy as s
from pure_bound import D

x, p, y, q, z, A, B = s.symbols("x p y q z A B")
w = y - z
X = [2, x]
Y = [2, y]
for i in range(2, 5):
    X.append(s.expand(x * X[-1] - p * X[-2]))
    Y.append(s.expand(y * Y[-1] - q * Y[-2]))
h = [X[j] - 2 * Y[j] + z**j for j in range(1, 5)]
M = (z * z - z * x + p) * (z * z - z * y + q)
Q3 = -(8 * w * w - 2 * w * z - 4 * z * z - 2 * q) / 3
Q4 = w - z
R = Q3 * h[2] + Q4 * h[3] + 2 * z * M
r = s.expand(
    R.subs(p, (x * x - 2 * y * y + 4 * q + z * z - B) / 2).subs(x, 2 * y - z + A)
)
assert r.subs({A: 0, B: 0}) == 0
Q1 = -s.cancel((r - r.subs(A, 0)) / A).subs({A: h[0], B: h[1]})
Q2 = -s.cancel(r.subs(A, 0) / B).subs(B, h[1])
Q = [Q1, Q2, Q3, Q4]
assert s.expand(sum(a * c for a, c in zip(Q, h)) + 2 * z * M) == 0
L = {x: 2, p: 1, y: 1, q: 0, z: 0}
assert [a.subs(L) for a in Q] == [0, 2, -s.Rational(8, 3), 1]
cross = s.expand(Q1.subs({x: 2, p: 1, y: 1 + z, q: z}))
assert cross.diff(z).subs(z, 0) == -2


def moments():
    fan = dict(((a, c), v) for a, c, v in D["fan"](0, 0, 1))
    assert fan == {(2, 1): F(1, 30), (1, 2): F(1, 5)}
    assert D["tad"](0, 0) == F(1, 3)
    for r0 in range(21):
        for j, k, v in D["fan"](r0, 0, 0):
            d = k - 1
            assert j + d - 1 == r0
            assert v * factorial(j) * factorial(k) / factorial(r0) == F(
                j, (2 * d + 1) * (2 * d + 2 * j + 1)
            )
    C = F(2, 3) + fan[2, 1]
    E = F(2, 3) + fan[1, 2] + 7 * D["tad"](0, 0)
    assert 4 * (E - C) == 10
    return [str(C), str(E)]


def pair(m):
    # One distinguished X or Y slot varies. The other three scalar
    # slots specialize to 1,1,0. Evaluate the path moments individually.
    a = s.Symbol("a")
    sums = []
    for point in ({x: 1 + a, p: a, y: 1, q: 0, z: 0}, {x: 2, p: 1, y: a, q: 0, z: 0}):
        vals = []
        for j, g in enumerate(Q, 1):
            f = s.Poly((w ** (m - 3) * g).subs(point), a)
            v = sum(
                c * s.Rational(j, (2 * d + 1) * (2 * d + 2 * j + 1))
                for (d,), c in f.terms()
            )
            vals.append(v)
        assert sum(vals) == 0
        sums.append(list(map(str, vals)))
    return dict(m=m, X_slot=sums[0], Y_slot=sums[1])


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                syzygy=list(map(lambda a: str(s.factor(a)), Q)),
                values=[str(a.subs(L)) for a in Q],
                tangent=str(cross.diff(z).subs(z, 0)),
                contacts=moments(),
                pairing=10,
                trials=[pair(m) for m in (4, 5, 6, 10, 17, 25)],
            ),
            indent=2,
        )
    )
