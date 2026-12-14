"""Full mixed theta displacements. Only rational arithmetic is used."""

from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import comb, factorial, prod
from random import Random
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code"))
from htk.graph import theta
from htk.brute import theta_D, currents, density

axes = range(3)


def grid(n):
    return list(product(*(range(i) for i in n)))


def around(n, v):
    return [v[:k] + (i,) + v[k + 1 :] for k in axes for i in range(n[k]) if i != v[k]]


def elliptic(n, h):
    """Split the rational triangulation row and recover it by paired residues."""
    V = grid(n)
    rand = Random(8047)
    # Positive a at s=1, B strictly positive. Increments depend on one index.
    weights = [
        [tuple(rand.randrange(100, 10000) for j in axes) for i in range(m)] for m in n
    ]

    def data(v):
        a, b, c = (sum(weights[k][v[k]][j] for k in axes) for j in axes)
        return c, a - c, b

    D = {v: data(v) for v in V}

    def A(v, t):
        return D[v][0] + D[v][1] * t

    def B(v):
        return D[v][2]

    def F(v, t):
        return t * A(v, t) * (A(v, t) + (1 - t) * B(v))

    def y(v, t):
        return -A(v, t) / B(v)

    def numerator(t, z):
        return t ** (h + 1 - n[0]) * z ** (h + 1 - n[1]) * (1 - t - z) ** (h + 1 - n[2])

    adj = {v: around(n, v) for v in V}

    def row(v, t, skip=None):
        z = y(v, t)
        return numerator(t, z) / prod(A(j, t) + z * B(j) for j in adj[v] if j != skip)

    residues = {v: [] for v in V}
    for v in V:
        for u in adj[v]:
            if v >= u:
                continue
            slope = B(v) * D[u][1] - B(u) * D[v][1]
            r = Q(B(u) * D[v][0] - B(v) * D[u][0], slope)
            assert r not in (0, 1) and F(v, r) / B(v) ** 2 == F(u, r) / B(u) ** 2 != 0
            residue = row(v, r, u) / slope
            assert row(u, r, v) / slope == residue
            residues[v].append((r, residue))
            residues[u].append((r, -residue))
    for t, z in [(Q(2, 11), Q(5, 11)), (Q(7, 12), Q(1, 6))]:
        sums = {}
        split = 0
        for v in V:
            lam = A(v, t) + B(v) * z
            prior = sum(sums[v[:k] + (v[k] - 1,) + v[k + 1 :]] for k in axes if v[k])
            sums[v] = (prior if any(v) else Q(1)) / lam
            rr = B(v) * sum(c / (t - r) for r, c in residues[v])
            assert rr == row(v, t)
            split += rr / lam
        assert split == numerator(t, z) * sums[V[-1]]
    pairs = sum(map(len, residues.values())) // 2
    assert pairs == len(V) * h
    return pairs


def homog(x, m):
    h = [1] + [0] * m
    for a in x:
        for k in range(1, m + 1):
            h[k] += a * h[k - 1]
    return h


def rising(x, m):
    return prod(x + i for i in range(m))


def barycentric(n, h, d, w, m):
    # Integrate first over the separate x simplices, then via all merged paths.
    def value(v):
        return sum(a * b for a, b in zip(w, d[v]))

    zero = (0, 0, 0)
    base = value(zero)
    a = [Q(base**j, factorial(j)) for j in range(m + 1)]
    for k in axes:
        e = [value(zero[:k] + (i,) + zero[k + 1 :]) - base for i in range(n[k])]
        b = [Q(t, rising(n[k], j)) for j, t in enumerate(homog(e, m))]
        a = [sum(a[j - i] * b[i] for i in range(j + 1)) for j in range(m + 1)]
    mass = Q(1, prod(factorial(i - 1) for i in n))
    sums = {}
    for v in grid(n):
        earlier = [sums[v[:k] + (v[k] - 1,) + v[k + 1 :]] for k in axes if v[k]]
        row = list(map(sum, zip(*earlier))) if earlier else [1] + [0] * m
        x = value(v)
        for j in range(1, m + 1):
            row[j] += x * row[j - 1]
        sums[v] = row
    assert all(Q(row[j], factorial(2 * h + j)) == a[j] * mass for j in range(m + 1))
    return [(-1) ** j * mass * t for j, t in enumerate(a)]


def beta_nodes(a, b, m):
    # Lagrange quadrature on 0,1/m,...,1 for the normalized beta measure.
    out = []
    for i in range(m + 1):
        p = [Q(1)]
        for j in range(m + 1):
            if j == i:
                continue
            p = [(m * x - j * y) / (i - j) for x, y in zip([Q(0)] + p, p + [Q(0)])]
        out.append(
            (Q(i, m), sum(z * rising(a, l) / rising(a + b, l) for l, z in enumerate(p)))
        )
    assert sum(t for _, t in out) == 1
    return out


def calculation(n, h, m):
    G, interior = theta(*n)
    rand = Random(9981 + prod(n))

    def vec():
        return [rand.randrange(-3, 4) for _ in range(h)]

    D = 0
    while not D:
        lam = [vec() for _ in range(2 * h + 1)]
        D = theta_D(lam, interior)
    Z = [[vec() for _ in range(l)] for l in n]
    S = [
        [[sum(lam[i][a] for i in path[:j]) for a in range(h)] for j in range(l)]
        for l, path in zip(n, interior)
    ]

    def solve(w, X):
        bar = [
            [sum(q * l[a] for q, l in zip(x, U)) for a in range(h)]
            for x, U in zip(X, S)
        ]
        L = [lam[0][a] + sum(v[a] for v in bar) for a in range(h)]
        return [
            [U[a] - bar[k][a] + w[k] * L[a] for a in range(h)]
            for k in axes
            for U in S[k]
        ]

    c = (-1) ** ((h + 1) // 2 + (h + 1) * (n[1] + 1)) * D / 2
    for test in range(2):
        R = [[Q(rand.randrange(1, 15), test + 1) for _ in range(l)] for l in n]
        T = [sum(p) for p in R]
        U = T[0] * T[1] + T[1] * T[2] + T[2] * T[0]
        w = [prod(T) / t / U for t in T]
        X = [[x / t for x in r] for t, r in zip(T, R)]
        assert solve(w, X) == currents(G, sum(R, []), lam)
        raw = density(G, sum(R, []), lam, T=1, check_basic=True)
        assert raw.radicand == U and raw.coeff * U ** (h + 1) == c
    d = {}
    for v in grid(n):
        X = [[int(j == vk) for j in range(l)] for vk, l in zip(v, n)]
        d[v] = []
        for k in axes:
            flow = solve([int(i == k) for i in axes], X)
            d[v].append(
                sum(
                    sum(a * b for a, b in zip(row, z))
                    for row, z in zip(flow, sum(Z, []))
                )
            )
    alpha = [h + 1 - l + Q(1, 2) for l in n]
    result = [Q(0)] * (m + 1)
    for t, x in beta_nodes(alpha[0], alpha[1] + alpha[2], m):
        for u, y in beta_nodes(alpha[1], alpha[2], m):
            a = barycentric(n, h, d, [t, (1 - t) * u, (1 - t) * (1 - u)], m)
            for j, z in enumerate(a):
                result[j] += x * y * z
    mass = prod(rising(Q(1, 2), h + 1 - l) for l in n) / rising(Q(1, 2), h + 1)
    return dict(
        lengths=n,
        order_bound=1 + (h + 2) * prod(n),
        pairs=elliptic(n, h),
        over_pi=[str(c * mass * x) for x in result],
    )


if __name__ == "__main__":
    data = [
        calculation(n, h, 8)
        for h in range(1, 6)
        for n in combinations_with_replacement(range(1, h + 2), 3)
        if sum(n) == 2 * h + 3
    ]
    print(json.dumps(data, indent=2))
