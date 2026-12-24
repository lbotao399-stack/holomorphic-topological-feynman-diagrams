"""Descent onto the triple, pair and singleton at three tails."""

from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import nmod_mat

src = Path(__file__).resolve().parents[1]
pa = run_path(str(src / "plane-thirteen-pair" / "check.py"))
dc = pa["dc"]
p = pa["p"]
f = pa["chars"]["forms"]
inserted = pa["inserted"]
exps = pa["exps"]
piv = dc["t"]["piv"]
inverse = dc["t"]["inverse"]


def kernel(A):
    """Free-coordinate kernel after taking the independent rows."""
    J, n = nmod_mat((A % p).tolist(), p).nullspace()
    if not n:
        return np.zeros((A.shape[1], 0), dtype=np.int64)
    H = np.array(J.tolist(), dtype=np.int64)[:, :n]
    cols = piv(H.T)
    assert len(cols) == n
    H = H @ inverse(H[cols]) % p
    assert np.array_equal(H[cols], np.eye(n, dtype=np.int64))
    return H


def rank(A):
    return nmod_mat((A % p).tolist(), p).rank()


@cache
def terms(D, q, single):
    return [
        (w, a, b, T)
        for s in range(D + 1)
        for w in exps(q, s, 1)
        for a in range(D - s + 1)
        for b in (range(D - s - a + 1) if single else [0])
        for T in exps(3, D - s - a - b)
    ]


def differential(D, q, single, v):
    """The three-tail differential with and without the singleton."""
    X = terms(D, q, single)
    R = terms(D, q + 1, single)
    if single:
        assert q == 0
        R = [r for r in R if r[0][0] <= 2]
    M = np.zeros((len(R), len(X)), dtype=np.int64)
    ids = {t: i for i, t in enumerate(X)}
    for i, (W, a, b, T) in enumerate(R):
        for j, k in combinations(range(len(W)), 2):
            u, g = inserted(W[j] + W[k], W[:j] + W[j + 1 : k] + W[k + 1 :])
            if g:
                M[i, ids[u, a, b, T]] += g * (W[k] - W[j]) * (-1) ** (j + k + 1)
        for l0, j in enumerate(W):
            u = W[:l0] + W[l0 + 1 :]
            z = (-1) ** l0
            before = (a, b) + T
            coeff = [a + 12 + 2 * single - (j + 1) * (2 + v), b + 8 - 2 * (j + 1)] + [
                t + j + 6 + single for t in T
            ]

            def add(V, c, i=i, u=u, z=z):
                t = V[2:]
                if len(set(t)) < 3:
                    return
                M[i, ids[u, *V[:2], tuple(sorted(t))]] += (
                    c * z * (-1) ** sum(r > s for r, s in combinations(t, 2))
                )

            for k in range(5):
                if not single and k == 1:
                    continue
                w = list(before)
                w[k] += j
                add(w, coeff[k])
                for k2 in range(k + 1, 5):
                    if k >= 2 or (not single and k2 == 1):
                        continue
                    for h in range(1, j):
                        w = list(before)
                        w[k] += h
                        w[k2] += j - h
                        add(w, 2 - k)
    return X, R, M % p


def alpha(v, R):
    """Project normalized five-argument cocycles onto the three-center equation."""
    _, _, B = differential(21, 1, 0, v)
    X, _, A = differential(21, 2, 0, v)
    cols = np.setdiff1d(np.arange(A.shape[1]), piv(B.T))
    H = kernel(A[:, cols])
    assert H.shape == (1078, 9)
    U = np.zeros((len(X), H.shape[1]), dtype=np.int64)
    U[cols] = H
    assert not np.any(A @ U % p)
    ids = {w: i for i, w in enumerate(X)}
    V = np.zeros((len(R), U.shape[1]), dtype=np.int64)
    for i, (W, a, b, T) in enumerate(R):
        for r in range(3):
            for mask in range(8):
                q = 4 + b - r + mask.bit_count()
                w, g = inserted(q, W)
                u = tuple(t + 1 - ((mask >> k) & 1) for k, t in enumerate(T))
                if not g or len(set(u)) < 3:
                    continue
                V[i] += (
                    comb(2, r)
                    * (-1) ** (r + mask.bit_count())
                    * g
                    * U[ids[w, a + r, 0, u]]
                )
    return V % p


@cache
def uterms(D, j):
    return [
        (a, b, T)
        for a in range(D - j + 1)
        for b in range(D - j - a + 1)
        for T in exps(4, D - j - a - b)
    ]


def restriction(v, d):
    """Cocycles after setting the chosen transverse weight to zero."""
    D = 13 + d
    C = uterms(D, 0)
    R = [(j, *t) for j in (1, 2) for t in uterms(D, j)]
    X = np.zeros((len(R), len(C)), dtype=np.int64)
    ids = {t: i for i, t in enumerate(C)}
    for i, (j, a, b, T) in enumerate(R):
        X[i, ids[a + j, b, T]] += a + 14 - (j + 1) * (2 + v)
        X[i, ids[a, b + j, T]] += b + 4 - 2 * (j + 1)
        for k, y in enumerate(T):
            for h in range(1, j + 1):
                u, g = inserted(y + h, T[:k] + T[k + 1 :])
                if not g:
                    continue
                if h == j:
                    X[i, ids[a, b, u]] += g * (-1) ** k * (y + j + 7)
                else:
                    X[i, ids[a + 1, b, u]] += g * (-1) ** k * 2
                    X[i, ids[a, b + 1, u]] += g * (-1) ** k
    U = kernel(X)
    assert not np.any(X @ U % p)
    assert U.shape == [(109, 2), (162, 0)][d]
    return ids, U


def descent(v):
    ids, U = restriction(v, 0)
    restriction(v, 1)
    _, R, M = differential(14, 0, 1, v)
    V = alpha(v, R)
    H = np.zeros((len(R), U.shape[1]), dtype=np.int64)
    for i, ((j,), a, b, T) in enumerate(R):
        parts = [(0, 0, 0, 7)] if j == 1 else [(1, 0, 0, 8), (0, 1, 0, 8), (0, 0, 1, 2)]
        for r, s, l0, c in parts:
            t, g = inserted(r, T)
            if g:
                H[i] += c * g * U[ids[a + l0, b + s, t]]
    B = np.column_stack([M, V, H])
    n = rank(B)
    print(
        "pair",
        v,
        "primitive insertion restriction",
        M.shape[1],
        V.shape[1],
        H.shape[1],
        "rows rank",
        len(R),
        n,
        flush=True,
    )
    assert B.shape == (445, 350) and n == 350


def divisible(v):
    """Multiply by all four u variables in the trace-reduced basis."""
    data = {}
    for ell, (A, J) in pa["basis"](v - 4).items():
        ids = {t: i for i, t in enumerate(pa["mon"](4, v - 3, ell))}
        shift = np.array(
            [ids[tuple((u + 1, x) for u, x in t)] for t in pa["mon"](4, v - 7, ell)]
        )
        U = np.zeros((len(ids), A.shape[1]), dtype=np.int64)
        U[shift] = A
        data[ell] = U, shift[J]
    return data


def four(v):
    data = divisible(v)
    counts = [0 if ell not in data else data[ell][0].shape[1] for ell in range(4)]

    @cache
    def get(ell, w):
        if w == 0:
            return np.eye(counts[ell], dtype=np.int64)
        h = abs(w)
        A, _ = data[ell + h]
        B, J = data[ell]
        ids = {t: k for k, t in enumerate(pa["mon"](4, v - 3, ell))}
        U = np.zeros((len(ids), A.shape[1]), dtype=np.int64)
        for c, t in enumerate(pa["mon"](4, v - 3, ell + h)):
            # The inherited action includes five P_h. Four tails and a pair give six.
            for kind in ["L", "P"] if w > 0 else ["P"]:
                for x, k in pa["op"](t, kind, h):
                    for y, b in pa["red"](x).items():
                        U[ids[y]] += A[c] * (k * b % p)
        U %= p
        H = U[J]
        assert np.array_equal(U, pa["mat"](B, H))
        return H

    starts = np.cumsum(
        [0] + [len(pa["states"](ell)[0]) * k for ell, k in enumerate(counts)]
    )
    m = int(starts[-1])
    r = sum(len(pa["states"](ell)[1]) * k for ell, k in enumerate(counts))
    X = np.zeros((r, m), dtype=np.int64)
    i = 0
    for ell in range(4):
        if ell not in data:
            continue
        for j, a, T in pa["states"](ell)[1]:
            for y, k, w in pa["act"](v, j, a, T):
                b = ell + abs(w)
                if b not in data:
                    continue
                c = starts[b] + counts[b] * pa["states"](b)[0].index(y)
                X[i : i + counts[ell], c : c + counts[b]] += (k % p) * get(ell, w)
            i += counts[ell]
    assert i == r
    rank = nmod_mat((X % p).tolist(), p).rank() if X.size else 0
    print("four", v, "columns rank upper", m, rank, m - rank, flush=True)
    return m - rank


def triple(v):
    """The even triple retains its old multiplicity. The odd triple is divisible."""
    a = 40 - v
    b = v + 1
    n = f(a - 3) * (f(b - 6) + f(b - 8)) + f(a - 5) * f(b - 6)
    print("three plus three", a, b, "upper", n)
    return n


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for v in range(2, 36, 2):
        descent(v)
    n = sum(four(v) for v in range(7, 40, 2))
    m = sum(triple(v) for v in range(2, 36, 2))
    print("remaining splits", n, m)
    print("plane upper", 4259 - 408 - 399 + n + m)
    assert (n, m) == (294, 240)


if __name__ == "__main__":
    main()
