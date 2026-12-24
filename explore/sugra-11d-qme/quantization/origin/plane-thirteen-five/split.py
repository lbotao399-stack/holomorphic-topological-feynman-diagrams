"""A degree-three restriction to bound the two-center cokernel at five labels."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np
from flint import nmod_mat

chars = run_path(str(Path(__file__).resolve().parents[1] / "plane-witt-blocks.py"))
p = 251


def parts(n, k=1):
    if n == 0:
        yield ()
    for a in range(k, n + 1):
        for t in parts(n - a, a):
            yield (a,) + t


def mons(n, m, k=2):
    if not n:
        yield ()
    for a in range(k, min(n, m) + 1):
        for t in mons(n - a, m, a):
            yield (a,) + t


@cache
def basis(n, d):
    return tuple(combinations_with_replacement(range(n), d))


@cache
def mat(n, i, j):
    A = np.zeros(
        (len(basis(n, i)), len(basis(n, j)), len(basis(n, i + j))), dtype=np.int64
    )
    for r, v in enumerate(basis(n, i)):
        for t, w in enumerate(basis(n, j)):
            A[r, t, basis(n, i + j).index(tuple(sorted(v + w)))] = 1
    return A


@cache
def size(m, a, d):
    b = m - a
    v = [1] + [0] * d
    for _ in range(1 if a else 0):
        for h in range(1, d + 1):
            v[h] += v[h - 1]
    for g in (b, a):
        for i in range(2, g):
            v = [sum(v[max(0, h - i + 1) : h + 1]) for h in range(d + 1)]
    return v[d]


@cache
def tags(m, d):
    ret = []
    for v in parts(d):
        for t in product(*(range(m + 1 - i) for i in v)):
            if any(
                k == 1 or k == 0 and a == 1 for a, k in zip(v, t, strict=True)
            ) or any(
                a == b and i > j for a, b, i, j in zip(v, v[1:], t, t[1:], strict=False)
            ):
                continue
            ret.append(tuple(zip(v, t, strict=True)))
    return sorted(ret, key=lambda t: sum(k for a, k in t))


def sample(rng, m, a, d):
    parts = [list(range(a)), list(range(a, m))] if a else [list(range(m))]
    while True:
        u = [rng.randrange(1, p) for i in range(m)]
        for t in parts:
            u[t[0]] = -sum(u[i] for i in t[1:]) % p
        if all(u[t[0]] or len(t) == 1 for t in parts):
            break
    n = m - 1 - (a > 1) - 1
    X = np.zeros((m, n), dtype=np.int64)
    j = 0
    for t in parts:
        if len(t) == 1:
            X[t[0], j] = 1
            j += 1
            continue
        for k in t[1:]:
            if k == m - 1:
                continue
            X[k, j] = 1
            X[t[0], j] = -pow(u[t[0]], -1, p) * u[k] % p
            j += 1
    u = np.array(u, dtype=np.int64)
    assert j == n
    X = (X - X.sum(0) * pow(m, -1, p)) % p
    assert all(not np.any(u[t] @ X[t] % p) for t in parts)
    power = [np.ones((m, 1), dtype=np.int64), X]
    for j in range(2, d + 1):
        power.append(np.einsum("ij,ik,jkl->il", power[-1], X, mat(n, j - 1, 1)) % p)
    M = []
    for t in parts:
        for j in range(2, min(d + 1, len(t))):
            M.extend(
                np.einsum("i,ijk->jk", u[t] @ power[j][t] % p, mat(n, j, d - j)) % p
            )
    U = np.array([u**i % p for i in range(m + 1)])
    G = [U @ f % p for f in power]

    @cache
    def val(t):
        if not t:
            return np.array([1], dtype=np.int64)
        i, k = t[-1]
        if len(t) == 1:
            return G[i][k]
        return (
            np.einsum(
                "i,j,ijk->k", val(t[:-1]), G[i][k], mat(n, sum(r for r, h in t[:-1]), i)
            )
            % p
        )

    forms = np.array([val(t) for t in tags(m, d)])
    val.cache_clear()
    keep = set(range(len(basis(n, d))))
    for j, q in enumerate(M):
        if not np.any(q):
            continue
        h = np.nonzero(q)[0][0]
        keep.remove(h)
        q = q * pow(int(q[h]), -1, p) % p
        forms = (forms - forms[:, h, None] * q) % p
        for idx in range(j + 1, len(M)):
            M[idx] = (M[idx] - M[idx][h] * q) % p
    if len(keep) != size(m, a, d):
        return sample(rng, m, a, d)
    return U.sum(1) % p, forms[:, sorted(keep)].T


def samples(m, d, n_by_a):
    rng = Random(0)
    seq = []
    for a, n in n_by_a.items():
        for _ in range(n):
            seq.append(sample(rng, m, a, d))
    w = np.array([x for x, y in seq])
    f = np.concatenate([y for x, y in seq], axis=0)
    ids = np.repeat(np.arange(len(w)), [len(y) for x, y in seq])
    T = tags(m, d)

    def matrix(e):
        A = []
        offset = 0
        for h, r in Counter(sum(j for i, j in t) for t in T).items():
            g = list(mons(e - h, m))
            if g:
                v = np.ones((len(w), len(g)), dtype=np.int64)
                for i in range(2, m + 1):
                    x = np.ones((len(w), e // i + 1), dtype=np.int64)
                    for j in range(1, x.shape[1]):
                        x[:, j] = x[:, j - 1] * w[:, i] % p
                    v = v * x[:, [t.count(i) for t in g]] % p
                A.append(
                    ((v[ids, None, :] * f[:, offset : offset + r, None]) % p).reshape(
                        len(f), -1
                    )
                )
            offset += r
        assert offset == len(T)
        return np.concatenate(A, axis=1)

    return matrix


def rank(m):
    return nmod_mat(m.tolist(), p).rank()


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    f = chars["forms"]
    triple = 2 * (f(34) + f(32))
    four = sum(chars["one"](4, d, 37) for d in range(4))
    tp = sum(f(37 - 2 * k - i) for k in range(1, 18) for i in (3, 5))
    print("Three centers", triple, "four plus one", four, "three plus two", tp)
    A = samples(5, 3, {1: 170, 2: 170})(37)
    r = rank(A)
    print("Rows columns restriction rank", *A.shape, r)
    assert r == triple + four + tp == 285


if __name__ == "__main__":
    main()
