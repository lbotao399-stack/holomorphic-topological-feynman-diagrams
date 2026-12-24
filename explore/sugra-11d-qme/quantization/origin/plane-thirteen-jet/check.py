"""Evaluate the order-three relation modulo each sampled full-collision ideal."""

from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np
from flint import nmod_mat

here = Path(__file__).resolve().parent
jet = run_path(str(here / "jet.py"))
low = run_path(str(here.parent / "plane-thirteen-six" / "low.py"))
p = jet["p"]
piv = jet["piv"]
power = low["powers"]


def ker(A):
    S, k = nmod_mat(A.tolist(), p).nullspace()
    return np.array(S.tolist(), dtype=np.int64)[:, :k]


def columns():
    rng = Random(0)
    samples = [
        low["sample"](rng, a)
        for a, total in enumerate((355, 205, 170), 1)
        for _ in range(total)
    ]
    sums = np.array([w for w, _ in samples])
    linear = np.concatenate([f for _, f in samples])
    rows = np.repeat(np.arange(len(sums)), [len(f) for _, f in samples])

    def terms(e):
        for v in power(e):
            val = np.ones(len(sums), dtype=np.int64)
            for j in v:
                val = val * sums[:, j] % p
            yield val

    F = np.column_stack(list(terms(40)))
    G = np.column_stack(
        [linear[:, j] * val[rows] % p for j in range(2, 6) for val in terms(40 - j)]
    )
    X = ker(F)
    Y = ker(G)
    print("sample kernels", X.shape, Y.shape)
    return X, Y


@cache
def allwords(d):
    if not d:
        return [()]
    return [()] + [(j, *t) for j in range(1, d + 1) for t in allwords(d - j)]


@cache
def partition(w):
    return Counter(
        (
            tuple(a for a, k in zip(w, mask, strict=True) if k),
            tuple(a for a, k in zip(w, mask, strict=True) if not k),
        )
        for mask in product(range(2), repeat=len(w))
    )


@cache
def mon(d, n=3):
    if n == 0:
        return [()]
    return [(i, *v) for i in range(d + 1) for v in mon(d - i, n - 1)]


def sample(rng, d):
    while True:
        u = np.array([rng.randrange(1, p) for _ in range(6)], dtype=np.int64)
        u[0] = -sum(u[1:]) % p
        if not u[0]:
            continue
        X = np.zeros((len(mon(d)), 6), dtype=np.int64)
        X[:, 1:5] = np.array([(1, *v) for v in mon(d)])
        X[:, 0] = (-pow(int(u[0]), -1, p) * (X @ u)) % p
        assert not np.any(X @ u % p)
        V = np.array(
            [
                X**i % p @ np.array([u**j % p for j in range(7)]).T % p
                for i in range(d + 1)
            ]
        )
        W = np.array(
            [np.prod(X[:, 2:5] ** np.array(v) % p, axis=1) % p for v in mon(d)]
        )
        assert len(piv(W)) == len(mon(d))
        B = np.concatenate(
            [
                V[k, :, 1] * np.array([W[mon(d).index(x)] for x in mon(d - k)]) % p
                for k in range(2, min(6, d + 1))
            ]
        )
        R = ker(B).T
        assert d == 3 and R.shape == (15, 20)
        return V, R


def evaluate(V, d, op, X, Y):
    words = allwords(d)

    def mul(A, B, w):
        return sum(f * A[u] * B[v] for (u, v), f in partition(w).items()) % p

    @cache
    def raw(i, j):
        out = {}
        for w in allwords(d - i):
            c = 1
            a = i
            for k in reversed(w):
                c = c * (a + (k + 1) * j) % p
                a += k
            out[w] = V[a, :, j] * c % p
        return out

    @cache
    def pure(t):
        if not t:
            return {w: np.full(len(V[0]), int(not w), dtype=np.int64) for w in words}
        if len(t) == 1:
            return raw(0, t[0])
        A = pure(t[1:])
        B = raw(0, t[0])
        return {w: mul(A, B, w) for w in words}

    def projected(coeff, terms, weight):
        items = list(terms)
        return {
            w: np.column_stack([pure(t)[w] for t in items]) @ coeff % p
            for w in allwords(weight)
        }

    A = projected(X, power(40), d)
    G = raw(1, 0)
    F = {
        w: sum(c * A[a] * G[b][:, None] for (a, b), c in partition(w).items()) % p
        for w in allwords(d - 1)
    }
    B = {w: np.zeros((len(V[0]), Y.shape[1]), dtype=np.int64) for w in allwords(d - 1)}
    offset = 0
    for j in range(2, 6):
        ts = list(power(40 - j))
        T = projected(Y[offset : offset + len(ts)], ts, d - 1)
        offset += len(ts)
        Z = {
            w: (raw(1, j)[w] - pow(6, -1, p) * mul(G, raw(0, j), w)) % p
            for w in allwords(d - 1)
        }
        for w in allwords(d - 1):
            B[w] = (
                B[w]
                + sum(c * T[a] * Z[b][:, None] for (a, b), c in partition(w).items())
            ) % p
    assert offset == len(Y)
    col = [A, A, B, F]
    out = []
    for i, Z in enumerate(col):
        mat = np.zeros_like(Z[()])
        for w, u in op.items():
            c = u[min(i, 2)]
            if not c:
                continue
            m = np.ones(len(V[0]), dtype=np.int64) * c
            for j in w:
                if j < 0:
                    m = m * V[-j, :, 0] % p
            mat += m[:, None] * Z[tuple(j for j in w if j > 0)]
        out.append(mat % p)
    return np.column_stack(out)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    jet["compositions"]()
    rng = Random(0)
    X, Y = columns()
    assert X.shape == (361, 6) and Y.shape == (1064, 35)
    ((d, op),) = jet["all_ops"]()
    rows = []
    for k in range(4):
        V, R = sample(rng, d)
        H = evaluate(V, d, op, X, Y)
        rows.append(R @ H % p)
        test = np.concatenate(rows)
        print("samples", k + 1, "shape", test.shape, "rank", len(piv(test)), flush=True)
    assert test.shape == (60, 53) and len(piv(test)) == 53


if __name__ == "__main__":
    main()
