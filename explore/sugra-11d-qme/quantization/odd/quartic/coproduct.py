"""Exterior multiplication and the one-letter coproduct in highest tensors."""

import pickle
from collections import Counter
from functools import lru_cache

import numpy as np
from flint import nmod_mat

from active import K, load_maps
from algebra import P, channels, qs, reduceq, three, zero
from cup import matrices, sizes


def coordinated(lines):
    basis = {}
    for a, z in lines.items():
        z = dict(z)
        x = {a: 1}
        while z:
            k = min(z)
            if k in basis:
                t = z[k]
                for h, y in zip((z, x), basis[k]):
                    for i, val in y.items():
                        v = (h.get(i, 0) - val * t) % P
                        if v:
                            h[i] = v
                        else:
                            h.pop(i, None)
            else:
                t = pow(z[k], -1, P)
                basis[k] = tuple({s: c * t % P for s, c in h.items()} for h in (z, x))
                break
        assert z, a
    return basis


def coordinates(basis, z):
    x = {}
    while z:
        k = min(z)
        assert k in basis, k
        t = z[k]
        for i, val in basis[k][0].items():
            v = (z.get(i, 0) - val * t) % P
            if v:
                z[i] = v
            else:
                z.pop(i, None)
        for i, val in basis[k][1].items():
            x[i] = (x.get(i, 0) + val * t) % P
    return {k: v for k, v in x.items() if v}


def lines(u, w):
    raw = {}
    for v, z in channels(u).items():
        for j, (p, _) in enumerate(channels(v).get(w, [])):
            for i, (_, q) in enumerate(z):
                f = three(v, p, {qs[a]: t for a, t in q.items()})
                g = Counter()
                for x, c in f.items():
                    for a, t in reduceq(*x[:3]):
                        for b, r in reduceq(*x[3:]):
                            g[a, b] += c * t * r
                raw[v, i, j] = {a: t % P for a, t in g.items() if t % P}
    return raw


@lru_cache(maxsize=256)
def swap(u, w):
    raw = lines(u, w)
    basis = coordinated(raw)
    return {
        k: coordinates(basis, {(b, a): v for (a, b), v in z.items()})
        for k, z in raw.items()
    }


def decomp(old, w):
    out = {}
    k = 0
    for v, n in old.items():
        for i in range(len(channels(v).get(w, ()))):
            out[v, i] = slice(k, k + n)
            k += n
    return out, k


def block(prev, old, M, C, w, limit=0):
    D, n = decomp(old, w)
    idx = np.arange(n)
    if limit and limit < n:
        idx = np.sort(np.random.default_rng(62021).choice(n, limit, replace=False))
    h = len(idx)
    sub = {}
    target = {}
    at = 0
    for j, x in D.items():
        u = idx[(idx >= x.start) & (idx < x.stop)] - x.start
        if len(u):
            sub[j] = u
            target[j] = slice(at, at + len(u))
            at += len(u)
    assert at == h
    B = np.zeros((h, n), np.int64)
    B[np.arange(h), idx] = 1
    for u in prev:
        T = swap(u, w)
        blocks = {}
        for (v1, i1, j1), row in T.items():
            key1 = u, v1, i1
            if key1 not in C:
                continue
            for (v2, i2, j2), c in row.items():
                if (v2, j2) not in sub:
                    continue
                key2 = u, v2, i2
                if (key2, key1) not in blocks:
                    blocks[key2, key1] = M[key2] @ C[key1]
                B[target[v2, j2], D[v1, j1]] -= c * blocks[key2, key1][sub[v2, j2]]
    return B % P


def fl(A):
    if 0 in A.shape:
        return nmod_mat(*A.shape, P)
    return nmod_mat(A.tolist(), P)


def np1(A):
    return np.array(A.tolist(), np.int64).reshape(A.nrows(), A.ncols())


def piv(A):
    assert A.ndim == 2
    return np.argmax(A != 0, axis=1)


def step(prev, old, M, C, h, targets=None):
    ws = sorted(
        {
            w
            for v in old
            for w in channels(v)
            if w[0] <= 12 - h and (targets is None or w in targets)
        }
    )
    B = {}
    X = {}
    Y = {}
    for w in ws:
        D, _ = decomp(old, w)
        A = block(prev, old, M, C, w)

        m, r = fl(A).rref(inplace=True)
        if not r:
            continue
        H = np1(m)[:r]
        G = A[:, piv(H)]
        assert np.array_equal((H @ G) % P, h * np.eye(r)), w
        B[w] = r
        for (v, i), s in D.items():
            X[v, w, i] = H[:, s].copy()
            Y[v, w, i] = G[s, :].copy()
    return B, X, Y


def quotient(old, B, M, oldpi, h):
    Km = {k: np.array(A, dtype=np.int64) for k, A in load_maps(h).items()}
    out = {}
    for w, r in B.items():
        if w not in K(h):
            continue
        D, n = decomp(old, w)
        H = np.empty((r, n), np.int64)
        A = np.zeros((K(h)[w], n), np.int64)
        for (v, i), s in D.items():
            H[:, s] = M[v, w, i]
            if v in oldpi:
                A[:, s] = Km[v, w, i] @ oldpi[v] % P
        U = A[:, piv(H)]
        assert np.array_equal(U @ H % P, A), (w, h)
        out[w] = U
    return out


def chain():

    one = (2, 0, 0, 0, -1)
    prev = {zero: 1}
    old = {one: 1}
    M = {(zero, one, 0): np.array([[1]], np.int64)}
    C = M
    pi = {one: np.array([[1]], np.int64)}
    A = {1: (old, M, C, pi)}
    for h in range(2, 7):
        B, X, Y = step(prev, old, M, C, h)
        if h <= 5:
            pi = quotient(old, B, X, pi, h)
            assert B == sizes(matrices(f"E{h}.json")), (h, B)
        print("exterior", h, len(B), sum(B.values()), max(B.values()), flush=True)
        prev, old = old, B
        M, C = X, Y
        A[h] = (old, M, C, pi)
    with open("exterior.pkl", "wb") as f:
        pickle.dump(A, f, protocol=5)


def targets7():
    return {
        tuple(map(int, s.split()[1:6]))
        for s in open("active.log")
        if s.startswith("7 ") and int(s.split()[-1])
    }


if __name__ == "__main__":
    chain()
