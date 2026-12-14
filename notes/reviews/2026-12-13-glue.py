"""Check the shared-edge product and recover full tetrahedron first moments."""

import json
from flint import fmpz_mpoly_ctx, fmpz_mat
from fractions import Fraction as F
from math import factorial as fac
from itertools import combinations
from types import SimpleNamespace
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / "code"),
    str(ROOT / "explore/nonSP/verify/k4_periods"),
    str(ROOT / "explore/nonSP/verify/full_ward"),
]
from htk.graph import Graph
from htk.treeflow import tree_flow
from htk.brute import density, currents
from current_minor import numerator
from wheel_angular import integrate
from collections import Counter
from functools import cache

E = [(0, 3), (0, 1), (0, 2), (1, 4), (4, 2), (1, 3), (2, 3)]


@cache
def terminal(k, q):
    return integrate(k[:3], k[3:], q)


def channels(N, q):
    S = Counter()
    for m, v in N.terms():
        a, b, c, d, e, f, g = [int(x) + 1 for x in m]
        S[b, c, a, d + e, g, f] += int(v) * F(fac(d - 1) * fac(e - 1), fac(d + e - 1))
    out = Counter()
    for k, v in S.items():
        if v:
            for w, f in terminal(k, q).items():
                out[w] += v * f
    return [str(out[w]) for w in (0, 3)]


def one(u, v, t):
    A = [[1, 0], [0, u], [0, v], [-1, -t - u - v], [0, t]]
    G = Graph(5, E)
    T = G.spanning_tree()
    C = G.cycle_matrix(T)
    flow = [[int(x) for x in row] for row in tree_flow(G, A, T)]
    g = SimpleNamespace(n=3, N=7, C=C)
    N = numerator(g, A, flow)
    x = fmpz_mpoly_ctx.get(tuple(f"t{i}" for i in range(7))).gens()
    U = 0
    Y = [[0, 0] for _ in E]
    for cut in combinations(range(7), 3):
        R = fmpz_mat([[row[k] for row in C] for k in cut])
        if not R.det():
            continue
        z = R.solve(fmpz_mat([flow[k] for k in cut]), integer=True)
        assert R * z == fmpz_mat([flow[k] for k in cut])
        weight = x[cut[0]] * x[cut[1]] * x[cut[2]]
        U += weight

        for k in range(7):
            for j in range(2):
                Y[k][j] += weight * (
                    flow[k][j] - sum(C[l][k] * int(z[l, j]) for l in range(3))
                )
    for times in ([2, 3, 5, 7, 11, 13, 17], [13, 6, 3, 5, 2, 12, 1]):
        y = currents(G, times, A)
        assert F(int(N(*times)), int(U(*times)) ** 5) == density(G, times, A).rational()
        for k in range(7):
            for j in range(2):
                assert F(int(Y[k][j](*times)), int(U(*times))) == y[k][j]
    return [channels(N, 5)] + [
        channels(N * Y[k][j], 6) for k in range(7) for j in range(2)
    ]


import sympy as sp


def polynomials():
    u, v, t = sp.symbols("u v t")
    grid = [(a, b, 1) for a in range(5) for b in range(5 - a)]
    values = {p: one(*p) for p in grid + [(1, -3, 2), (-2, 4, 0), (8, 2, -1)]}
    result = []
    for j in range(15):
        degree = 4 if j and j % 2 == 0 else 3
        basis = [
            u**a * v**b * t ** (degree - a - b)
            for a in range(degree + 1)
            for b in range(degree + 1 - a)
        ]
        pts = [p for p in grid if sum(p) <= degree + 1]
        A = sp.Matrix(
            [[f.subs(dict(zip((u, v, t), row))) for f in basis] for row in pts]
        )
        coeffs = A.inv() * sp.Matrix(
            [[sp.Rational(w) for w in values[row][j]] for row in pts]
        )
        pair = [
            sp.factor(sum(basis[i] * coeffs[i, h] for i in range(len(basis))))
            for h in range(2)
        ]
        for p, obs in values.items():
            assert all(
                f.subs(dict(zip((u, v, t), p))) == sp.Rational(x)
                for f, x in zip(pair, obs[j])
            )
        result.append(pair)
    src = ((1, 0), (0, u), (0, v), (-1, -u - v - t), (0, t))
    for k in range(5):
        for j in range(2):
            for h in range(2):
                assert (
                    sp.expand(
                        sum(
                            (int(k == a) - int(k == b)) * result[1 + 2 * i + j][h]
                            for i, (a, b) in enumerate(E)
                        )
                        - src[k][j] * result[0][h]
                    )
                    == 0
                )
    return dict(
        bare=list(map(str, result[0])),
        rank=channel_checks(result),
        orientation=charts(),
        threshold=beta_grid(),
        first=[
            [list(map(str, result[1 + 2 * i + j])) for j in range(2)] for i in range(7)
        ],
    )


def channel_checks(result):
    u, v, t = sp.symbols("u v t")
    x, z = sp.symbols("x z")
    M = sp.Matrix([result[i] for i in (7, 2, 4)]).subs(
        {u: (x - t + z) / 2, v: (x - t - z) / 2}
    )
    M[2, :] = M[1, :] + 2 * M[2, :]
    P = t * t + 3 * z * z
    assert M.applyfunc(sp.expand) == sp.Matrix(
        [
            [t * (171 * x * x - 136 * P) / 151200, -t * (x * x - P) / 1400],
            [
                t * z * (38 * x * x + 79 * (t * t + z * z)) / 50400,
                -t * z * (x * x + 3 * (t * t + z * z)) / 2100,
            ],
            [-t * x * (24 * x * x + 11 * P) / 75600, -t * x * (x * x - P) / 4200],
        ]
    ).applyfunc(sp.expand)
    assert (
        sp.expand(
            M[[0, 2], :].det()
            + t * t * x * (9 * x * x - 2 * P) * (x * x - P) / 18144000
        )
        == 0
    )
    assert (
        sp.expand(
            M[[0, 1], :].det()
            + t
            * t
            * z
            * ((11 * t * t + 15 * z * z) * x * x - 3 * P * (t * t + z * z))
            / 18144000
        )
        == 0
    )
    settings = ((0, 0, 1), (1, 1, 1), (1, 0, 1), (2, 0, 1))
    table = [
        [tuple(c.subs({u: a, v: b, t: h}) for c in result[j]) for j in (7, 2)]
        for a, b, h in settings
    ]
    determinants = []
    for c, j in ((0, 0), (2, 0), (2, 1)):
        B = sp.Matrix([table[c][j], table[c + 1][j]])
        assert B.det()
        for r, w in B.tolist():
            assert min(r + w, r + sp.Rational(5, 4) * w) > 0
        determinants.append(str(B.det()))
    return dict(
        sources=settings,
        channels=[[[str(z) for z in pair] for pair in row] for row in table],
        determinants=determinants,
    )


def charts():
    # Only original grounded Laplacians, including odd dimensions.
    from math import comb, prod

    data = []
    for H in (2, 3, 4, 5):
        for blocks in ((1, 2), (2, 1, 3), (1, 1, 1)):
            N = (H - 1) * sum(blocks) + 1
            E = [(0, N)]
            src = [[int(j == 0) for j in range(H)]] + [[0] * H for _ in range(N)]
            lengths = [1]
            parts = []
            used = 0
            for idx, n in enumerate(blocks):
                end = (H - 1) * n + 1
                F = [(0, end)]
                A = [[int(j == 0) for j in range(H)]] + [[0] * H for _ in range(end)]
                for k in range(n):
                    V = [0, *range(1 + k * (H - 1), 1 + (k + 1) * (H - 1)), end]
                    F += list(zip(V, V[1:]))
                    for d, y in enumerate(V[1:-1], 1):
                        A[y][d] = idx + k + d + 2
                        src[used + y][d] = A[y][d]
                A[-1] = [-sum(v[j] for v in A[:-1]) for j in range(H)]
                g = Graph(end + 1, F)
                T = [1] + [1 + (i + idx + 3) ** 2 for i in range(n * H)]
                rho = currents(g, T, A)[0][0]
                K = density(g, T, A).rational()
                assert K and rho
                parts.append(K / rho ** (H + n))
                vertices = [0, *range(1 + used, end + used), N]
                E.extend((vertices[u], vertices[v]) for u, v in F[1:])
                lengths.extend(T[1:])
                used += end - 1
            G = Graph(N + 1, E)
            src[-1] = [-sum(v[j] for v in src[:-1]) for j in range(H)]
            rho = currents(G, lengths, src)[0][0]
            expected = (
                (-1) ** (comb(H, 2) * sum(a * b for a, b in combinations(blocks, 2)))
                * rho ** (H + sum(blocks))
                * prod(parts)
            )
            actual = density(G, lengths, src).rational()
            assert actual == expected
            data.append([H, blocks, str(actual)])
    return data


def beta_grid():
    out = []
    for m in range(1, 13):
        for s in range(m + 1):
            d = max(s, (m + 1) // 2)
            k = m - d
            sign = (-1) ** (m * (m - 1) // 2)
            a = F(sign * fac(k) * 120**d * 60**k, fac(1 + 4 * d + 3 * k))
            b = F(fac(3) ** d * fac(2) ** k, fac(1 + 4 * d + 3 * k))
            assert a == sign * fac(k) * b / (F(1, 20) ** d * F(1, 30) ** k)
            out.append([m, s, d, k, str(a)])
    return out


if __name__ == "__main__":
    print(json.dumps(polynomials(), indent=1))
