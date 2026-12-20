"""The marked square, the ghost primitive and the M2-brane pair test."""

import functools
import operator
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random

import sympy as sp

from fortuity import lift
from product import Engine, Theory, kernels, marked, mono, psum


def unit(i):
    e = sp.zeros(2)
    e[i] = 1
    return e


def action(i):
    e = unit(i % 4)
    if i < 4:
        op = sp.kronecker_product(e, sp.eye(2))
    else:
        op = -sp.kronecker_product(sp.eye(2), e.T)
    return sp.diag(op, op)


def vector(a):
    return sp.Matrix(list(a[0]) + list(a[1]))


def rank_two():
    y = sp.symbols("y:16")
    a = [sp.Matrix(2, 2, y[:4]), sp.Matrix(2, 2, y[4:8])]
    b = [sp.Matrix(2, 2, y[8:12]), sp.Matrix(2, 2, y[12:])]
    values = [unit(1), unit(2), sp.eye(2), sp.eye(2)]
    point = dict(
        zip(
            y,
            functools.reduce(operator.iadd, (list(x) for x in values), []),
            strict=True,
        )
    )
    fields = []
    for i in (0, 1):
        L, R = a[i] * b[i], b[i] * a[i]
        fields.append(vector([L.trace() * x / 2 - (L * x + x * R) / 3 for x in a]))
    jf, jg = [f.jacobian(y[:8]) for f in fields]
    f, g = jf.subs(point), jg.subs(point)
    x, z = action(0), action(3)
    first = (x * f * z * g).trace()
    second = (z * f * x * g).trace()
    assert (first, second) == (sp.Rational(5, 9), -sp.Rational(1, 9))

    # Both contact vertices differentiate exactly once in A and once in the
    # dual. The constant Jacobians at this point suffice for the Wick sum.
    th = Theory(
        2,
        {},
        [(8, [{(i, i): int(u[i, i]) for i in range(8) if u[i, i]} for u in (x, z)], 0)],
    )
    table = kernels(0)
    square = ((0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    moment = table[square][0][(0,) * 5]
    assert moment == {(1, 1, 0): Fraction(-1, 3)}
    eng = Engine(th, table, M=2)

    def tangent(j):
        return psum(
            *(
                mono(eng.A, ("s0", i, 0), ("p0", k, 0), coeff=Fraction(c))
                for (i, k), c in j.todok().items()
            )
        )

    v, w = tangent(f), tangent(g)
    out = marked(eng, v, w)
    key = (("c", 0, 1), ("c", 1, 1))
    assert out == {key: Fraction(2, 9)}
    assert marked(eng, w, v) == {key: Fraction(-2, 9)}
    assert not marked(eng, v, v)
    print("Square moment", moment[(1, 1, 0)], "traces", first, second, "Wick", out[key])

    # Noncommuting ghosts. Vary the actual A and B matrix entries.
    def vary(i):
        def h(u, left):
            if i < 4:
                return unit(i) * u if left else -u * unit(i)
            return -u * unit(i - 4) if left else unit(i - 4) * u

        return vector([h(u, True) for u in values[:2]]).col_join(
            vector([h(u, False) for u in values[2:]])
        )

    derivatives = []
    for i in range(8):
        op = action(i)
        delta = sum(
            (v * jf.diff(q) for v, q in zip(vary(i), y, strict=True)), sp.zeros(8)
        )
        assert delta.subs(point) == op * f - f * op
        derivatives.append(delta.subs(point))
    nonzero = 0
    for i, j in combinations(range(8), 2):
        r, s = action(i), action(j)
        primitive = (
            (s * derivatives[i] - r * derivatives[j] + (r * s - s * r) * f) * g
        ).trace()
        graph = ((r * f * s - s * f * r) * g).trace()
        assert primitive == graph
        nonzero += int(bool(graph))
    assert nonzero
    print("Primitive checks 28, nonzero", nonzero)


def diagonal():
    rng = Random(171)
    for n in range(1, 7):
        a, b = [
            [sp.diag(*[rng.randrange(-3, 4) for _ in range(n)]) for _ in range(2)]
            for _ in range(2)
        ]
        t = sp.Matrix([[2, 1], [-1, 2]])
        q = [
            (
                sum(
                    (t[i, j] * a[i] * b[j] for i, j in product(range(2), repeat=2)),
                    sp.zeros(n),
                )
            )[l, l]
            for l in range(n)
        ]
        u = sp.Symbol("u")
        for l in range(n):
            z = sp.zeros(n)
            z[l, l] = -1
            val = lift(a, b, t, [sp.zeros(n), z], n + 1)[0][-1]
            e = sp.Poly(sp.prod(1 + u * q[i] for i in range(n) if i != l), u)
            expected = sum(
                sp.Rational((-1) ** j, (j + 1) * (j + 2)) * q[l] ** j * e.nth(n - 1 - j)
                for j in range(n)
            )
            assert val == a[0][l, l] * expected
    print("Newton lift vs omitted brane, 21 entries")


def polynomial(z, m, s, p):
    # alpha_s(t), using all elementary symmetric polynomials first.
    def add(f, g):
        out = f.copy()
        for k, v in g.items():
            out[k] = (out.get(k, 0) + v) % p
        return out

    def mul(f, r):
        out = {}
        for k, v in f.items():
            for i, y in enumerate(r):
                t = list(k)
                t[i] += 1
                h = tuple(t)
                out[h] = (out.get(h, 0) + v * y) % p
        return out

    unit = {(0, 0, 0, 0): 1}
    e = [unit] + [{} for _ in range(m)]
    for r in z:
        for i in range(m, 0, -1):
            e[i] = add(e[i], mul(e[i - 1], r))
    ans = {}
    for i in range(m, -1, -1):
        c = (-1) ** i * (i + 1) * pow(i + 2, -1, p)
        ans = add(mul(ans, z[s]), {k: v * c % p for k, v in e[m - i].items()})
    return [ans[k] for k in sorted(ans)]


def independent(n):
    p = 1009
    rng = Random(n * 71)
    size = comb(n + 2, 3)
    want = comb(size, 2)
    pivots = {}
    for _ in range(want + 12):
        z = []
        for _ in range(n):
            a, b, c, d = [rng.randrange(1, p) for _ in range(4)]
            z.append((a * c, a * d, b * c, b * d))
        f, g = (polynomial(z, n - 1, i, p) for i in (0, 1))
        assert len(f) == len(g) == size
        col = [(f[i] * g[j] - f[j] * g[i]) % p for i, j in combinations(range(size), 2)]
        for k in range(want):
            if not col[k]:
                continue
            if k not in pivots:
                inv = pow(col[k], -1, p)
                pivots[k] = [u * inv % p for u in col[k:]]
                break
            c = col[k]
            for j, u in enumerate(pivots[k], k):
                col[j] = (col[j] - c * u) % p
        if len(pivots) == want:
            break
    assert len(pivots) == want
    print("Rank", n, "components", size, "independent pairs", len(pivots))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python assertions")
    rank_two()
    diagonal()
    for rank in range(2, 5):
        independent(rank)
