"""Order-five compatibility on the lowest four-tail coefficient at m=7."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb
from random import Random

import numpy as np
import sympy as s
from flint import nmod_mat

p = 251


@cache
def tails(k):
    return [w for w in combinations(range(k + 4), 4) if sum(w) == 6 + k]


def raise0(T, i, j):
    if T[i] + j in T:
        return None, 0
    w = tuple(x + j * (k == i) for k, x in enumerate(T))
    return tuple(sorted(w)), (-1) ** sum(t < w[i] for t in T[i + 1 :])


def build():
    """Eliminate the 1- and 2-field equations through order five."""
    P = s.symbols("p0:6")
    R = [0, -6 * P[1], -(7 * P[2] + P[1] ** 2) / 2]
    v = {tails(0)[0]: {(): s.Integer(1)}}
    for h in range(1, 6):
        M = []
        ops = []
        for j in (1, 2):
            for T in tails(h - j):
                row = [0] * len(tails(h))
                op = Counter()
                for i in range(4):
                    w, a = raise0(T, i, j)
                    if a:
                        row[tails(h).index(w)] += a * (T[i] + j + 8)
                    if j == 2:
                        w, a = raise0(T, i, 1)
                        if a:
                            for t, z in v[w].items():
                                op[t] -= a * P[1] * z
                for t, z in v[T].items():
                    op[(j, *t)] += z
                    op[t] += s.expand(
                        R[j] * z
                        + sum(i * P[i + j] * z.diff(P[i]) for i in range(1, 6 - j))
                    )
                M.append(row)
                ops.append(op)
        M = s.Matrix(M)
        words = sorted({w for a in ops for w in a})

        def comb0(coeff, words=words, ops=ops):
            ret = {}
            for w in words:
                z = s.expand(sum(a * y[w] for a, y in zip(coeff, ops, strict=True)))
                if z != 0:
                    ret[w] = z
            return ret

        assert M.rank() == len(tails(h))
        assert (M.rows, M.cols) == [(1, 1), (2, 2), (3, 3), (5, 5), (8, 6)][h - 1]
        if h == 5:
            rel = [comb0(z) for z in M.T.nullspace()]
            return P, rel
        assert M.rows == M.cols
        inv = M.inv()
        for i, w in enumerate(tails(h)):
            v[w] = comb0(inv[i, :])


@cache
def mon(d, n=4):
    if n == 0:
        return [()]
    return [(i, *u) for i in range(d + 1) for u in mon(d - i, n - 1)]


def rref(A):
    A = nmod_mat(A.tolist(), p)
    R, n = A.rref()
    R = np.array(R.tolist(), dtype=np.int64)[:n]
    piv = np.argmax(R != 0, axis=1)
    assert np.all(R[:, piv] == np.eye(n, dtype=np.int64))
    rem = np.setdiff1d(np.arange(A.ncols()), piv)
    v = np.zeros((len(rem), A.ncols()), dtype=np.int64)
    v[:, rem] = np.eye(len(rem), dtype=np.int64)
    v[:, piv] = -R[:, rem].T % p
    return v


def sample(rng):
    """Full moment quotient in degree nine via the affine simplex grid."""
    while True:
        u = [rng.randrange(1, p) for i in range(7)]
        u[0] = -sum(u[1:]) % p
        if u[0]:
            break
    A = np.array([(1, *a) for a in mon(9)], dtype=np.int64)
    X = np.zeros((7, 5), dtype=np.int64)
    X[1:6] = np.eye(5, dtype=np.int64)
    X[0] = (-pow(u[0], -1, p) * np.array(u[1:6])) % p
    X = (A @ X.T) % p
    u = np.array(u, dtype=np.int64)
    assert not np.any((X @ u) % p)
    U = np.array([u**i % p for i in range(8)]).T
    V = []
    v = np.ones_like(X)
    for _d in range(10):
        V.append(v @ U % p)
        v = v * X % p
    V = np.array(V)

    # unisolvent since total degree <=9 <251 on the affine grid
    @cache
    def power(alpha):
        for j, k in enumerate(alpha):
            if k:
                b = alpha[:j] + (k - 1,) + alpha[j + 1 :]
                return A[:, j + 1] * power(b) % p
        return A[:, 0]

    W = np.array([power(x) for x in mon(9)])
    power.cache_clear()
    B = np.concatenate(
        [
            V[k, :, 1] * np.array([W[mon(9).index(x)] for x in mon(9 - k)])
            for k in range(2, 7)
        ]
    )
    R = rref(B)
    return V, R


def allwords(d):
    yield ()
    for a in (1, 2):
        if d >= a:
            for w in allwords(d - a):
                yield (a, *w)


words = list(allwords(5))


def split(w):
    for flags in product(range(2), repeat=len(w)):
        yield (
            tuple(i for i, b in zip(w, flags, strict=True) if b == 0),
            tuple(i for i, b in zip(w, flags, strict=True) if b),
        )


table = {w: Counter(split(w)) for w in words}


def multiply(X, Y):
    return {
        w: sum(c * X[i] * Y[j] for (i, j), c in v.items()) % p for w, v in table.items()
    }


def frac(z):
    return int(z.p) * pow(int(z.q), -1, p) % p


def action(P, op, V, T, buckets, M, mons):
    # centered tagged sums with generators x^a u^k.
    @cache
    def raw(a, k):
        ret = {}
        for w in words:
            c = 1
            b = a
            for j in reversed(w):
                c = c * (b + (j + 1) * k) % p
                b += j
            ret[w] = c * V[b, :, k] % p
        return ret

    @cache
    def centered(a, k):
        ret = raw(a, k).copy()
        for j in range(a):
            v = raw(j, k)
            for _ in range(a - j):
                v = multiply(v, raw(1, 0))
            c = comb(a, j) * pow(-7, j - a, p) % p
            for w, t in v.items():
                ret[w] = (ret[w] + c * t) % p
        return ret

    @cache
    def tag(t):
        a, k = t[-1]
        if len(t) == 1:
            return centered(a, k)
        return multiply(tag(t[:-1]), centered(a, k))

    A = [tag(t) for t in T]
    Z = {}
    for w in words:
        val = np.zeros(V.shape[1], dtype=np.int64)
        for y, c in s.Poly(op[w], *P).terms():
            v = frac(c) * np.ones_like(val)
            for j, k in enumerate(y):
                for _ in range(k):
                    v = v * V[j, :, 0] % p
            val = (val + v) % p
        Z[w] = val
    # partial coefficient K_{i,j} for words hitting each factor
    K = {}
    for w in words:
        for (i, j), c in table[w].items():
            K[i, j] = (K.get((i, j), 0) + c * Z[w]) % p
    X = {w: np.array([r[w] for r in A]).T.astype(np.int32) for w in words}
    tag.cache_clear()
    rows = np.empty(
        (len(V[0]), sum(len(t) * len(M[d]) for d, t in buckets.items())), dtype=np.int32
    )
    offset = 0

    @cache
    def pure(u):
        if len(u) == 1:
            return raw(0, u[0])
        return multiply(pure(u[:-1]), raw(0, u[-1]))

    for d, tags in reversed(buckets.items()):
        # all nearby factors as vectors of 715 row values
        groups = list(mons(d))
        pure.cache_clear()
        values = [pure(v) for v in groups]
        Y = {w: np.array([r[w] for r in values]).T for w in words}
        chunk = np.zeros((V.shape[1], len(tags), len(groups)), dtype=np.int32)
        for i in words:
            fac = sum(z[:, None] * Y[j] for (a, j), z in K.items() if a == i) % p
            chunk += X[i][:, tags, None] * fac[:, None, :].astype(np.int32)
        end = rows.shape[1] - offset
        offset += len(tags) * len(groups)
        rows[:, rows.shape[1] - offset : end] = chunk.reshape((V.shape[1], -1)) % p
    pure.cache_clear()
    raw.cache_clear()
    centered.cache_clear()
    return rows


def delta(n, T, buckets, M, mons):
    P, rel = build()
    rng = Random(0)
    for _ in range(n):
        V, G = sample(rng)
        while G.shape[0] != 90:
            V, G = sample(rng)
        H = action(P, rel[0], V, T, buckets, M, mons)
        # Integer dot products, each at most 715*250**2.
        F = np.einsum(
            "ij,kj->ik", G.astype(np.int32), np.ascontiguousarray(H.T), optimize=False
        )
        yield (F % p).astype(np.uint8)
