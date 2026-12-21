"""Ordered waves. Derive both interval coefficients by solving the two Ward equations."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from random import Random

import sympy as sp


def parity(p):
    return (-1) ** sum(i > j for i, j in combinations(p, 2))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def plus(a, b):
    return tuple(i + j for i, j in zip(a, b))


def act(q, v, x):
    return tuple(a * dot(v, x) - b * dot(q, x) for a, b in zip(q, v))


# Formula from the coefficient of the ordered fourfold exterior product.
P4 = [(p, parity(p)) for p in permutations(range(4))]


def dual(a, b, c, d):
    out = []
    for i in range(5):
        j = [s for s in range(5) if s != i]
        out.append(
            (-1) ** i
            * sum(s * a[j[p[0]]] * b[j[p[1]]] * c[j[p[2]]] * d[j[p[3]]] for p, s in P4)
        )
    return tuple(out)


def probe(m, seed, known):
    rng = Random(seed)

    def draw():
        return tuple(rng.randint(-3, 3) for _ in range(5))

    b = [(draw(), draw()) for _ in range(2 * m)]
    currents = [(draw(), draw()), (draw(), draw())]
    currents.append(
        (tuple(-sum(q[i] for q, v in b + currents) for i in range(5)), draw())
    )
    inputs = currents + b

    @cache
    def word(index, p):
        if not p:
            return inputs[index]
        r, y = word(index, p[1:])
        q, v = inputs[p[0]]
        return plus(r, q), dual(q, v, r, y) if len(p) % 2 else act(q, v, y)

    # Each coefficient solves a 2x2 system from a same-wall and mixed-wall test.
    rows = []
    for sides in [(1, 1, 1), (1, 1, -1)]:
        closed = [F(0), F(0)]
        op = F(0)
        for i, j, k in permutations(range(3)):
            _p, u = inputs[i]
            q, v = inputs[k]
            symbol = 0
            # i,j are ordered source and response, k supplies the distinguished d j.
            for order in permutations([k, *range(3, len(inputs))]):
                _, X = word(j, order)
                symbol += parity(order) * dot(u, X)
            closed[0] += F(symbol, 8)
            closed[1] += F(symbol * sides[i] * sides[j], 8)
            # k supplies d j, X contains source i, Y contains source j.
            for split in range(1, 2 * m, 2):
                a, b1 = known[split // 2]
                c, d = known[(2 * m - split) // 2]
                coef = F(
                    (a + sides[k] * sides[i] * b1) * (c + sides[k] * sides[j] * d), 32
                )
                symbol = 0
                for order in permutations(range(3, len(inputs))):
                    _, X = word(i, order[:split])
                    _, Y = word(j, order[split:])
                    symbol += parity(order) * (
                        dot(q, X) * dot(v, Y) - dot(v, X) * dot(q, Y)
                    )
                op -= coef * symbol
        rhs = 0
        if sides == (1, 1, 1) and m == 0:
            (_p, u), (q, v), (r, w) = currents
            rhs = dot(u, dual(q, v, r, w))
        rows.append((*closed, op, rhs))
    (a, b, c, s), (d, e, f, t) = rows
    det = a * e - b * d
    assert det
    ans = (((s - c) * e - b * (t - f)) / det, (a * (t - f) - d * (s - c)) / det)
    assert all(x * ans[0] + y * ans[1] + z == w for x, y, z, w in rows)
    print(
        "external b",
        2 * m,
        "equations",
        [[str(x) for x in r] for r in rows],
        "det",
        det,
        "solution",
        tuple(map(str, ans)),
        flush=True,
    )
    return ans


def profiles():
    t = sp.symbols("t")
    for shape in [sp.Rational(1, 2) - t, sp.Rational(1, 2)]:
        primitive = sp.integrate(shape, t)
        x = sp.expand(primitive - sp.integrate(primitive, (t, 0, 1)))
        y = sp.integrate(x, t)
        assert y.subs(t, 0) == y.subs(t, 1) == 0
        basis = [sp.integrate(v**2, (t, 0, 1)) for v in (shape, x, y)]
        print("unscaled profiles", shape, x, sp.factor(y), "squared norms", basis)
        yield tuple(4 * (-1) ** i * F(z) for i, z in enumerate(basis))


if __name__ == "__main__":
    target = list(zip(*profiles()))
    for run in range(2):
        result = []
        for m in range(3):
            result.append(probe(m, 23 + run * 100 + m, result))
        assert result == target
    print("recovered both channels through quintic degree in b")
