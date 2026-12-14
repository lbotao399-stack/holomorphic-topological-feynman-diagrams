"""Gaussian certificate for both positive factors in the separated three-loop cut."""

import math
import numpy as np
import three_cut as tc
from fractions import Fraction as Q
import json, sys

B = 2**18
S = 2**160
T = 2**112


def trial(raw, U, extra, twice):
    """Only propose a tilt, mean and triangular matrix, all in units 1/B."""
    q = twice * 0.5
    a = np.array(raw[:8], float) + 1
    w = np.array([row[:8] for row in U], float)
    h = np.array([row[:8] for W in extra for row in W], float)

    def moment(L, x, factor):
        y = L @ x + factor
        p = np.exp(y - y.max())
        p /= p.sum()
        mean = p @ L
        diff = L - mean
        return mean, (diff.T * p) @ diff

    x = np.zeros(8)
    for k in range(32):
        u, A = moment(w, x, 0)
        r, H = moment(h, x, 0)
        M = q * A + 0.5 * H
        d = np.linalg.solve(M, a - q * u - 0.5 * r)
        x += d / max(1, abs(d).max())
        if abs(d).max() < 1e-8:
            break
    assert abs(d).max() < 1e-5
    X = w - u
    Y = h - r
    for k in range(24):
        V = np.linalg.inv(M)
        v, A = moment(X, x, ((X @ V) * X).sum(1) / 2)
        z, H = moment(Y, x, ((Y @ V) * Y).sum(1) / 2)
        d = np.linalg.solve(q * A + 0.5 * H, -q * v - 0.5 * z)
        x += d * min(0.8, 1 / max(1.0, abs(d).max()))
        M = 0.45 * M + 0.55 * (q * (A + np.outer(v, v)) + 0.5 * (H + np.outer(z, z)))
    L = np.linalg.cholesky(np.linalg.inv(M))

    def rnd(y):
        return np.rint(y * B).astype(int).tolist()

    return rnd(u), rnd(x), rnd(L.T)


def ceiling(x):
    """Round exp(x/(2*B**4)) upward in units 1/S."""
    k = 22
    y = 2 * B**4
    assert x < y << k
    p = ((S * y << k) - 1) // ((y << k) - x) + 1
    for _ in range(k):
        p = (p * p + S - 1) // S
    return p


def certify(raw, c, U, extra, twice):
    """All arithmetic after the trial is integral. The section fixes edge eight."""
    mu, m, L = trial(raw, U, extra, twice)
    nu = [2 * B * (x + 1) - twice * a for x, a in zip(raw, mu)]
    assert all(L[i][i] > 0 and not any(L[i][:i]) for i in range(8))
    det = math.prod(L[i][i] for i in range(8))

    def row(A, r):
        v = [B * a - b for a, b in zip(A, r)]
        x = 2 * B**2 * sum(a * b for a, b in zip(v, m)) + sum(
            sum(a * b for a, b in zip(v, l)) ** 2 for l in L
        )
        return ceiling(x)

    f = sum(row(a, mu) for a in U)
    h = [sum(row(a, nu) for a in W) for W in extra]
    w = math.isqrt((int(c) * T * det) ** 2 * S**twice // (B**16 * f**twice))
    return w, h


def plain(P):
    assert all(c == 1 for c in P.to_dict().values())
    return [tuple(map(int, r)) for r in sorted(P.to_dict())]


def run(path):
    order, U, V, arms, D, det, sides = tc.forms(path)
    assert all(int(c) > 0 for y in [D, det, *sides] for c in y.to_dict().values())
    W = det**3 * sum(sides)
    left = [
        certify(list(map(int, r)), c, plain(U), list(map(plain, arms)), 10)
        for r, c in sorted(D.to_dict().items())
    ]
    right = [
        certify(
            list(map(int, r)),
            c,
            plain(V),
            [[[-int(j == i) for j in range(9)]] for i in range(3)],
            15,
        )
        for r, c in sorted(W.to_dict().items())
    ]
    value = sum(
        math.isqrt((p * q * S) ** 2 // sum(x * y for x, y in zip(u, v)))
        for p, u in left
        for q, v in right
    )
    floor = 32 * Q(333, 106) ** 5 * Q(2718, 1000) ** 8 * value * Q(10**20, T**2)
    assert all(a > 0 and min(h) > 0 for a, h in left + right)
    assert int(floor) > 116825000000
    return dict(
        monomials=[len(left), len(right)],
        pairs=len(left) * len(right),
        floor20=int(floor),
    )


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1]), indent=2))
