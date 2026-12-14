"""Ordinary exterior convention for the mixed local primitive."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb
import json


class Form(dict):
    def __add__(x, y):
        z = x.copy()
        for k, v in y.items():
            z[k] = z.get(k, 0) + v
            if not z[k]:
                del z[k]
        return Form(z)

    def __neg__(x):
        return x * (-1)

    def __sub__(x, y):
        return x + (-y)

    def __mul__(x, y):
        if isinstance(y, (Q, int)):
            return Form({k: v * y for k, v in x.items() if v * y})
        z = Form()
        for a, r in x.items():
            for b, s in y.items():
                if a & b:
                    continue
                k = a | b
                sign = (-1) ** sum(
                    (a >> (j + 1)).bit_count()
                    for j in range(b.bit_length())
                    if (b >> j) & 1
                )
                z[k] = z.get(k, 0) + r * s * sign
                if not z[k]:
                    del z[k]
        return z

    def __rmul__(x, a):
        return x * a

    def contract(x, j):
        z = Form()
        for k, v in x.items():
            if k >> j & 1:
                z[k ^ (1 << j)] = v * (-1) ** ((k % (1 << j)).bit_count())
        return z


I = range(3)
unit = Form({0: 1})
e = [Form({1 << j: 1}) for j in range(9)]
dz, db = e[3:6], e[6:9]


def S(x):
    return sum(x, Form())


def frame(z, b, f, df):
    # Independent holomorphic and antiholomorphic jets permit rational arithmetic.
    s = 1 + sum(x * y for x, y in zip(z, b))
    g = [[Q(int(i == j), s) - Q(b[i] * z[j], s * s) for j in I] for i in I]
    K = S(Q(x, s) * a for x, a in zip(b, dz))
    dlog = S(Q(x, f) * a for x, a in zip(df, dz))
    a = dlog - 2 * K
    W = S(g[i][j] * dz[i] * db[j] for i, j in product(I, repeat=2))
    a_bar = S((-2 * g[i][j]) * db[j] * dz[i] for i, j in product(I, repeat=2))
    assert a_bar == 2 * W
    det = sum(
        (-1) ** sum(x > y for x, y in combinations(p, 2))
        * g[0][p[0]]
        * g[1][p[1]]
        * g[2][p[2]]
        for p in permutations(I)
    )
    assert det == Q(1, s**4)
    return a, W, K, dlog, g


def germ(a, W, K, dlog, g):
    # W = -2i omega. Differentiate the metric and the logarithm separately.
    T = Q(-1, 8) * a * W
    assert T * 2 * W == Q(-1, 4) * a * W * W
    for i, r in product(I, (-3, 0, 2)):
        D = r * unit - 4 * K.contract(i + 3)
        delta = r * unit - 2 * dlog.contract(i + 3)
        assert D == delta + 2 * a.contract(i + 3)
        Dbar = S(-4 * g[i][j] * db[j] for j in I)
        abar = S(-2 * g[i][j] * db[j] for j in I)
        c_bar = Q(1, 16) * (abar * a + (delta + a.contract(i + 3)) * 2 * W)
        assert c_bar == Q(1, 8) * D * W + T.contract(i + 3)
        assert Q(-1, 8) * Dbar * W == Q(1, 4) * (W * W).contract(i + 3)


def slot(p, r):
    # Total odd regardless of antiholomorphic degree. Coefficients come first.
    a = unit if len(p) % 2 else e[r]
    for j in p:
        a = a * db[j]
    return a


def contractions(a, W):
    T = Q(-1, 8) * a * W
    subsets = [x for j in range(3) for x in combinations(I, j)]
    out = nonzero = 0
    for p, q, r in product(subsets, repeat=3):
        if len(p) + len(q) + len(r) != 2:
            continue
        U, A, B = [slot(x, j) for j, x in enumerate((p, q, r))]
        for i, j, k in product(I, repeat=3):
            X = dz[j] * A
            Y = dz[k] * B
            val = T * ((U * X.contract(i + 3)) * Y + (U * Y.contract(i + 3)) * X)
            assert val == -(U * T.contract(i + 3)) * X * Y
            out += 1
            nonzero += bool(val)
    return [out, nonzero]


def scalars():
    # Check coefficients of delta V and V(phi) in the two ways of acting on A.
    N = 32
    f = [Q(comb(2 * j, j), 4**j) for j in range(N + 2)]
    for j in range(N + 1):
        assert sum(f[i] * f[j - i] for i in range(j + 1)) == 1
        assert 2 * (j + 1) * f[j + 1] == sum(f[: j + 1])
        assert sum(f[i] * (j - i + 1) for i in range(j + 1)) == 2 * sum(
            (i + 1) * f[i + 1] for i in range(j + 1)
        )
    return N + 1


def symbols():
    # Two-multiplier symbols evaluated at k,l independent. For the box
    # take the three gauge momenta as basis covectors.
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    t = tuple(-i - j for i, j in zip(x, y))
    tested = 0
    for a, b, c in product(range(3), repeat=3):

        def term(k, l):
            u, v, w = [(k, l, t)[i] for i in (a, b, c)]
            return [(u[0] * v[1] - u[1] * v[0]) * j for j in w]

        v = [j - i for i, j in zip(term(x, y), term(y, x))]
        assert v[0] == v[1] and v[2] == 0
        tested += 1
    for j, k in product(range(3), repeat=2):
        assert (
            sum(
                (-1) ** sum(a > b for a, b in combinations(p, 2)) * p[j][k]
                for p in permutations((x, y, z))
            )
            == 0
        )
    return tested, 9


def run():
    frames = [
        ((0, 0, 0), (0, 0, 0), 1, (1, 2, -1)),
        ((1, 2, 3), (1, 2, 3), 2, (2, 1, 0)),
        ((-2, 1, 4), (5, 6, 7), -2, (1, -2, 0)),
        ((1, 1, -1), (2, -3, 4), 1, (1, 1, 0)),
    ]
    for point in frames:
        germ(*frame(*point))
    signed = contractions(*frame(*frames[1])[:2])
    # Ordinary conversion from the independent ordered real heat trace,
    # the disk sign, and the m=3 marked contraction divisor.
    heat = Q(1, 24) * Q(-1, 4) * (-1) * Q(-1, 2)
    assert heat == -Q(1, 48) / 4
    return dict(
        frames=len(frames),
        jets=9 * len(frames),
        contractions=signed,
        scalar_orders=scalars(),
        symbols=symbols(),
        triangle_times_pi_cubed_over_lambda=str(heat),
        primitive_times_pi_cubed_over_i_lambda=str(Q(1, 48 * 16)),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
