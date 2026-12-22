"""Initial Cartan and first-bracket tests, and the degree (8,4,4) coefficient."""

import os
import sys
from functools import cache
from itertools import permutations, product
from math import comb, prod
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path.insert(0, str(wall / "h1"))
from cartan import P, R, insert, norm, pair, power


def det(a, b, c):
    return np.sum(a * np.cross(b, c), axis=1) % P


def mul(*args):
    u = 1
    for a in args:
        u = u * a % P
    return u


def triples():
    out = []
    for i in range(240):
        J = np.where(pair[i] == 1)[0]
        s, t = np.where(pair[J[:, None], J[None, :]] == 1)
        out.append(np.array([np.full_like(s, i), J[s], J[t]]))
    return np.concatenate(out, axis=1).T


T = triples()


def sample(i):
    X = np.array(
        [[pow(103 + 29 * i + 17 * z + j, 17, P) for z in range(8)] for j in range(3)],
        dtype=np.int64,
    )
    X[:, 7] = X[:, 6]
    h = np.array([0, 0, 0, 0, 0, 0, 1, -1], dtype=np.int64)
    V = np.vstack((X, h))
    return V @ R.T % P, X @ X.T % P


def tetra(i):
    A, S = sample(i)
    X, Y, Z, H = [v[T] for v in A]
    D = det(X, Y, Z)
    E = det(X, Y, H)
    F = mul(D, D, E, E)
    G = mul(X[:, 0], X[:, 0], X[:, 1], X[:, 2])
    dG = (
        mul(2, Y[:, 0], X[:, 0], X[:, 1], X[:, 2])
        + mul(X[:, 0], X[:, 0], Y[:, 1], X[:, 2])
        + mul(X[:, 0], X[:, 0], X[:, 1], Y[:, 2])
    ) % P
    return int(mul(F, 4 * G * S[0, 1] - dG * S[0, 0]).sum()) % P


@cache
def sampdata():
    return np.stack([sample(i)[0] for i in range(23)])


@cache
def fpower(u):
    a = 1
    for k, n in enumerate(u):
        if n:
            a = mul(a, power(sampdata()[:, k, :], n))
    return a


@cache
def mult(u, is66):
    t = norm if is66 else pair
    return fpower(u) @ t % P


@cache
def fval(kind, a, b):
    if kind in ("66", "77"):
        return (mult(a, kind == "66") * fpower(b)).sum(axis=1) % P
    return fpower(a).sum(axis=1) % P


@cache
def farr(key):
    kind, a, b, metrics = key
    if kind == "0":
        v = 1
    elif kind == "88":
        v = mul(fval("8", a, ()), fval("8", b, ()))
    else:
        v = fval(kind, a, b)
    for t in metrics:
        v = mul(v, fval("2", t, ()))
    return v


@cache
def words(shape):
    def sgn(u):
        return (-1) ** sum(x > y for i, x in enumerate(u) for y in u[i + 1 :])

    cols = []
    for j in range(shape[0]):
        h = sum(x > j for x in shape)
        cols.append([(u, sgn(u)) for u in permutations(range(h))])
    return [
        (tuple(x for u, _ in parts for x in u), prod(v for _, v in parts))
        for parts in product(*cols)
    ]


def run(shape, kind, k1, k2, p):
    if kind in ("66", "77", "88"):
        m = n = int(kind[0])
    elif kind == "0":
        m = n = 0
    else:
        m = int(kind)
        n = 0
    m -= k1
    n -= k2
    assert m >= 0 and n >= 0 and m + n <= len(p) and (len(p) - m - n) % 2 == 0

    def counts(v, c):
        return (v.count(0), v.count(1), v.count(2), c)

    D = {}
    for u, z in words(shape):
        v = tuple(u[i] for i in p)
        a, b = counts(v[:m], k1), counts(v[m : m + n], k2)
        met = tuple(sorted(counts(v[j : j + 2], 0) for j in range(m + n, len(v), 2)))
        key = (kind, a, b, met)
        D[key] = D.get(key, 0) + z
    return (
        sum((farr(k) * z for k, z in D.items() if z), np.zeros(23, dtype=np.int64)) % P
    )


def generator(q):
    for name in ("0", "8", "12", "14", "88", "66", "77"):
        yield name, 0, 0
        if q == 19 and name != "0":
            yield name, 2, 0
            if name in ("66", "77"):
                yield name, 1, 1


def calc(t):
    x, y, z = t
    E = np.zeros((3, 8), dtype=np.int64)
    for i, (lo, h) in enumerate([(0, x), (x, x + y), (x + y, x + y + z)]):
        E[i, lo:h] = 1
    out = 0
    for _ in range(1 if sum(t) < 8 else 2):
        E[2, 7] *= -1
        X, Y, Z = [v[T] for v in (E @ R.T) % P]
        D = det(X, Y, Z)
        out += int(mul(power(D, 4), X[:, 0], X[:, 0], X[:, 1], X[:, 2]).sum())
    return out * (1 if sum(t) < 8 else pow(2, -1, P)) % P


def coefficient():
    tot = 0
    for t in product(range(1, 5), range(1, 3), range(1, 3)):
        v = calc(t)
        w = 1
        for i, j in zip((4, 2, 2), t):
            w = w * comb(i, j) * pow(j, -1, P) * (-1) ** (j - 1) % P
        tot = (tot + v * w) % P
    assert tot == 588
    print("tetrahedron 844 Cartan coefficient", tot)


def main():
    assert len(T) == 362880
    ranks = {}
    for line in (here / "first.txt").read_text().splitlines():
        name, kind, *rest = line.split()
        t = tuple(int(x, 36) for x in name)
        q = sum(t)
        assert q in (18, 19)
        sh = t if q == 18 else tuple(x - 1 for x in t if x > 1)
        iv = ranks.setdefault(name, {})
        if kind == "844":
            assert t == (10, 6, 3) and not rest
            v = np.array([tetra(i) for i in range(23)])
        else:
            a, b, record = rest
            k1, k2 = int(a), int(b)
            assert (kind, k1, k2) in generator(q)
            perm = [int(x, 36) for x in record]
            assert sorted(perm) == list(range(sum(sh)))
            v = run(sh, kind, k1, k2, perm)
        assert insert(iv, v)
    for name, d in ranks.items():
        print(name, "first rank", len(d))
    coefficient()


if __name__ == "__main__":
    main()
