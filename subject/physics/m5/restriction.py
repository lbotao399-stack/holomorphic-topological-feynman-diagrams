"""Plane evaluations, the two spin moments of the KK modules, and their local index."""

from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

import sympy as sy

from heat import MOMENTA, SPIN, E, cross, differential, dot, paths, wheel


def det(p, q, r):
    return dot(cross(p, q), r)


def skew(l, r):
    return l[0] * r[1] - l[1] * r[0]


def act(a, u):
    h, e, f = a
    return h * u[0] + e * u[1], f * u[0] - h * u[1]


def spin(matrices, u):
    if len(u) == 4:
        return skew(u[0], u[1]) * skew(u[2], u[3])
    if u:
        r = u[1]
        for a in reversed(matrices):
            r = act(a, r)
        return skew(u[0], r)
    return prod(
        2 * l[0] * r[0] + l[1] * r[2] + l[2] * r[1]
        for l, r in zip(matrices[::2], matrices[1::2])
    )


def columns(waves):
    types = "".join(w[0] for w in waves)
    ans = [0, 0]
    x = types.count("X")
    a = types.count("A")
    o = types.count("O")
    assert types == "X" * x + "A" * a + "O" * o
    for line in Path("currents.txt").read_text().splitlines():
        t, c, d, h, k = line.split()
        if t != types:
            continue
        pair = tuple(map(int, c.replace("-", "")))
        ds = [tuple(map(int, e)) for e in d.split(",")]
        assert len(pair) == x and len(ds) == 1 + o // 2
        for X, A, O in product(
            permutations(waves[:x]),
            permutations(waves[x : x + a]),
            permutations(waves[x + a :]),
        ):
            # Each wave in these tests has its own momentum.
            pi = [waves.index(w) for w in X + A + O]
            assert len(set(pi)) == 4
            sign = (-1) ** sum(i > j for i, j in combinations(pi[: x + a], 2))
            low = [w[1] for w in X + A + O] + [w[2] for w in O]
            res = sign * spin([w[2] for w in A], [w[3] for w in O])
            res *= prod(dot(w[2], low[i]) for w, i in zip(X, pair))
            res *= prod(det(low[i], low[j], low[l]) for i, j, l in ds)
            ans[0] += res * int(h)
            ans[1] += res * int(k)
    return ans


def boundaries(t):
    """Doubled differential of the XOO and AOO entries used by ward/jacobi.py."""
    out = [0, 0]
    for _, s, w in differential(t):
        loc = sorted(range(3), key=lambda i: "XAO".index(w[i][0]))
        if sum(w[i][0] == "O" for i in loc) != 2:
            continue
        sign = s * (-1) ** sum(i > j for i, j in combinations(loc, 2))
        (tag, _, v, _), (_, q, alpha, u), (_, r, beta, b) = [w[i] for i in loc]
        k = sign * det(alpha, q, r) * det(beta, q, r)
        if tag == "X":
            out[0] += k * (dot(v, q) - dot(v, r)) * skew(u, b)
        else:
            out[1] += k * skew(u, act(v, b))
    return out


def plane():
    p = (E[0], E[1], (-1, 0, 0), (0, -1, 0))
    rows = []
    for h, k, u in [("A", E[0], SPIN[0]), ("A", E[1], SPIN[1]), ("X", E[0], SPIN[0])]:
        waves = (
            (h, p[0], E[0], ()),
            ("A", p[1], k, ()),
            ("O", p[2], E[2], u),
            ("O", p[3], E[2], SPIN[1]),
        )
        assert wheel(waves) == wheel(waves, True) == 0
        rows.append(boundaries(waves) + columns(waves))
    M = sy.Matrix(rows)
    print("plane [d XOO, d AOO, P, Q] with doubled brackets", M.tolist())
    assert M == sy.Matrix([[0, 4, -384, -96], [0, 0, -96, -24], [2, 1, 48, 12]])
    assert M.rank() == 3 and M * sy.Matrix([0, 0, 1, -4]) == sy.zeros(3, 1)
    N = sy.symbols("Q_5")
    stack = sy.factor((M[1, 2] * N**3 - 4 * M[1, 3] * N) / 1152)
    assert sy.expand(stack + (N**3 - N) / 12) == 0
    print("rank", M.rank(), "stack", stack, "two-brane", stack.subs(N, 2))


def transport():
    # The two polarized divergences vanish. In the chosen frame the two
    # transport symbols are components 1 and 0 of the incoming momenta.
    values = []
    for order, nodes in paths(MOMENTA):
        i, j = order.index(0), order.index(1)
        v = sum(w * k[i][1] * k[j][0] for k, w in nodes) / 16
        assert (80 * v).q == 1
        values.append(int(80 * v))
    assert values == [-8, -8, -4, -8, -4, -8]
    mean = sy.Rational(sum(values), 80 * len(values))
    assert 12 * mean == -1
    print("80 times ordered mixed transport", values, "average transport", mean)
    return mean


def tower():
    p, m, r, N = sy.symbols("p m r N", integer=True, positive=True)
    j = p - 2
    mult = 6 * p * (p - 1) + 1
    moments = {
        s: sy.factor(sy.summation((m - 2 * r) ** s, (r, 0, m))) for s in (0, 2, 4)
    }
    print("spin moments", moments)

    def moment(b, s):
        return moments[s].subs(m, b)

    def super(s):
        return sy.factor(
            3 * moment(j, s)
            + moment(j + 2, s)
            - moment(j - 1, s)
            - 3 * moment(j + 1, s)
        )

    assert all(moment(-1, s) == 0 for s in (0, 2, 4))
    assert super(0) == 0 and super(2) == 2 and sy.expand(super(4) - 2 * mult) == 0
    mixed = transport() * super(2) + moment(j, 2) - moment(j + 1, 2)
    assert sy.expand(6 * mixed + mult) == 0
    print("unshifted X X A A", sy.factor(mixed), "A A A A", super(4))
    finite = sy.factor(sy.summation(-2 * mult, (p, 2, N)))
    assert sy.expand(finite + 4 * N**3 - 2 * N - 2) == 0
    print("ghost p=2,...,N", finite)

    x, y, t, u = sy.symbols("x y t u")
    T = x, y, t
    s = x + y + t
    c2 = x * y + x * t + y * t
    n = s**2 / 4 - u**2
    free = (n**2 - c2 * n + s * x * y * t) / 24

    def block(b, offset, k):
        return sum(
            sy.binomial(k, l) * offset ** (k - l) * moment(b, l) * u**l
            for l in range(0, k + 1, 2)
        )

    def char(k):
        # Todd = exp(s/2) A-hat. Include the half-density shift on each weight.
        h = (j + 1) * s / 2
        z = (j + 2) * s / 2
        c = sum(block(j, v + h, k) for v in T) + block(j + 2, h, k)
        c -= block(j - 1, z, k) + sum(block(j + 1, z - v, k) for v in T)
        return sy.expand(c) / sy.factorial(k)

    assert char(0) == 0
    check = sy.Poly(
        char(4) - (x**2 + y**2 + t**2) * char(2) / 24 - 2 * mult * free, p, x, y, t, u
    )
    assert check.is_zero
    print("symbolic degree-eight Todd residual", check.as_expr())

    def left(a, b):
        return N - 1 + (N**3 - N) * (a + b) ** 2 / (a * b)

    assert sy.cancel(left(x, y) + left(x, -y) + finite) == 0
    print("opposite equivariant chambers, central charge residual 0")


if __name__ == "__main__":
    plane()
    tower()
