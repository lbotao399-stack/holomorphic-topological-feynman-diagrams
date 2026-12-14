"""Simultaneous dipole products in the 410-graph bulk3 census."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod
import json
from flint import fmpq as Q, fmpq_mat as Mat
from direct import ROWS
from htk.spred import plan_generic, sp_reduce
from htk.graph import Graph


@cache
def rise(a, n):
    return factorial(a + n - 1) // factorial(a - 1)


@cache
def x(j, m, h, r):
    return F(comb(m, h) * rise(j, h + r) * rise(2, m - h), rise(j + 2, m + r))


@cache
def step(k, m, b, l, r):
    if k == 4:
        return sum(
            x(2, m, h, r)
            * x(5, b, g, l)
            * F(rise(4, h + l) * rise(1, g + r), rise(8, h + l + g + r))
            for h in range(m + 1)
            for g in range(b + 1)
        )
    return sum(
        x(6 - k, m, h, r)
        * F(rise(k, h + l), rise(k + 3, h + l))
        * step(k + 1, h, b, l, r)
        for h in range(m + 1)
    )


def moment(a, b, l=0, r=0):
    """Integral divided by the bare value on graph zero."""
    return step(1, a, b, l, r)


def ladder():
    g = Graph(12, ROWS[0]["edges"])
    red = sp_reduce(g, D=3, plan=plan_generic(g))
    src = [[0] * 3 for i in range(8)] + [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]]
    dens = red.density(src, T=0, method="generic")
    y = red.currents(src)
    a = y[14][0] - y[14][1]
    b = y[15][2]
    l = y[14][2]
    r = y[15][0] - y[15][1]
    v = {str(k): k for k in dens.ring.gens}
    W1, W2, W3, W4, W5 = [v[f"w{i}_2"] for i in range(1, 5)] + [v["w4_3"]]
    X1, X2, X3, X4, X5 = [v[f"x{i}_{1+(i==1)}_2"] for i in range(1, 5)] + [v["x4_3_2"]]
    W6 = 1 - W4 - W5
    t3 = 1 - X3 + (1 - W3) * X3 * (1 - X4 + W6 * X4)
    t2 = 1 - X2 + (1 - W2) * X2 * t3
    assert a == 1 - X1 + X1 * W1 * t2
    assert b == 1 - (1 - W5) * X5
    assert l == X5 * W1 * (1 - W2) * (1 - W3) * W6
    assert r == W5 * X1 * X2 * X3 * X4
    assert not any(dens.exps)
    assert (
        prod(dens.factors)
        == -((1 - W1) ** 2)
        * W2**2
        * (1 - W2)
        * W3**2
        * (1 - W3) ** 2
        * W4**2
        * W6**3
        * X1**4
        * X2**3
        * X3**2
        * X4
        * X5**4
    )
    K = dens.integrate()
    assert K == F(-1, 587865600000)
    for e in product(range(2), repeat=4):
        if sum(e) <= 2:
            val = dens.integrate(prod(q**j for q, j in zip((a, b, l, r), e)))
            assert val == K * moment(*e)
    checks = []
    for i, j, d in (
        (0, 0, 0),
        (1, 0, 0),
        (0, 1, 0),
        (1, 1, 0),
        (2, 0, 0),
        (1, 2, 1),
        (0, 0, 3),
    ):
        q = 8 + i + j + d

        def value(m, k, h):
            return sum(
                (-1) ** p
                * comb(d, p)
                * moment(m + d - p, k + d - p, i + h + p, j + h + p)
                for p in range(d + 1)
            )

        constant = value(0, 0, 0)
        for m, k in product(range(7), repeat=2):
            lhs = sum(
                F(comb(m, h) * comb(k, h) * factorial(h), rise(q, h))
                * value(m - h, k - h, h)
                for h in range(min(m, k) + 1)
            )
            rhs = (
                F(rise(3 + i + d, m) * rise(3 + j + d, k), rise(q, m) * rise(q, k))
                * constant
            )
            assert lhs == rhs
        checks.append(dict(extra=[i, j, d], constant=str(constant), count=49))
    inputs = [(1, 1, 0, 0), (0, 0, 1, 1), (7, 6, 5, 4), (13, 11, 17, 19)]
    return dict(
        bare=str(K), checks=checks, samples=[(u, str(moment(*u))) for u in inputs]
    )


def frame(row, pair, t):
    edges = row["edges"]
    n = row["nv"]
    inc = Mat([[int(i == s) - int(i == h) for i in range(n - 1)] for s, h in edges])
    weighted = Mat(
        [[v / r for v in line] for r, line in zip(t, inc.tolist(), strict=True)]
    )
    lap = inc.transpose() * weighted
    loading = Mat(
        [[int(i == j) - int(i == 11) for j in range(8, 11)] for i in range(n - 1)]
    )
    first, second = pair
    assert edges[first] == [8, 9] and edges[second] == [10, 11]
    loading = loading * Mat([[1, 0, 0], [-1, 0, 1], [0, 1, 0]])
    transfer = weighted * lap.inv()
    Y = transfer * loading
    h = transfer * inc.transpose()
    tree = []
    chords = []
    for j in range(len(edges)):
        test = Mat([inc.tolist()[k] for k in tree + [j]])
        if test.rank() > len(tree):
            tree.append(j)
        else:
            chords.append(j)
    jac = Mat(
        [
            [(h[j, k] - int(j == k)) * Y[k, a] for k in range(15)]
            for j in chords
            for a in range(3)
        ]
    )
    return Y, lap.det(), jac.det()


def checks():
    out = []
    for row in ROWS:
        pair = [j for j, (u, v) in enumerate(row["edges"]) if u >= 8]
        if len(pair) != 2:
            continue
        e, f = pair
        report = []
        for bump in (3, 7):
            t = [Q(i + bump, i * i + 13) for i in range(16)]
            Y, L, d = frame(row, pair, t)
            c = [Q(3, 2), Q(4, 7)]
            t[e] /= c[0]
            t[f] /= c[1]
            Z, M, g = frame(row, pair, t)
            T = Mat([[Y[j, k] for k in range(2)] for j in pair])
            S = Mat([[c[0] - 1, 0], [0, c[1] - 1]])
            R = Mat([[1, 0], [0, 1]]) + S * T
            assert R.det() == M / L
            assert g == d * (c[0] * c[1]) ** 3 / R.det() ** 8
            for j in range(16):
                factor = c[pair.index(j)] if j in pair else 1
                assert Mat([[Z[j, 0], Z[j, 1]]]) * R == factor * Mat(
                    [[Y[j, 0], Y[j, 1]]]
                )
            report.append([str(d), str(g), str(R.det())])
        out.append(dict(index=row["index"], edges=pair, values=report))
    assert len(out) == 22
    return out


if __name__ == "__main__":
    print(json.dumps(dict(series=ladder(), charts=checks()), indent=1))
