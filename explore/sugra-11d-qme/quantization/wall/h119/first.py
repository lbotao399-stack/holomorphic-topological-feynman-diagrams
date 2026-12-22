"""First-bracket Cartan restrictions on the new nineteen-letter types."""

import os
import sys
from functools import cache
from itertools import permutations, product
from math import prod
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path.insert(0, str(wall / "h1"))
import numpy as np
from cartan import P, R, insert, pair


def get(name):
    return tuple(int(t, 36) for t in name)


# 6 Cartan arguments, one coroot
n = 32


def sample(i):
    X = np.array(
        [[pow(103 + 29 * i + 17 * z + j, 17, P) for z in range(8)] for j in range(6)],
        dtype=np.int64,
    )
    X[:, 7] = X[:, 6]
    h = np.array([0, 0, 0, 0, 0, 0, 1, -1], dtype=np.int64)
    Z = np.array(
        [[pow(241 + 61 * i + 29 * z + j, 23, P) for z in range(3)] for j in range(6)],
        dtype=np.int64,
    )
    return np.vstack((X, h)) @ R.T % P, Z


W, Z = (np.stack(u) for u in zip(*(sample(i) for i in range(n))))


@cache
def fpower(u):
    a = 1
    for k in u:
        a = a * W[:, k, :] % P
    return a


@cache
def trace(u):
    return fpower(u).sum(axis=1) % P


@cache
def mult(u):
    return fpower(u) @ pair % P


@cache
def fval(a, b):
    return (mult(a) * fpower(b)).sum(axis=1) % P


@cache
def det(t):
    x, y, z = t
    return (np.cross(Z[:, x, :], Z[:, y, :]) * Z[:, z, :]).sum(axis=1) % P


@cache
def values(v):
    kind, t, a, b, pairs = v
    u = det(t)
    if kind == "88":
        u = u * trace(a) % P * trace(b) % P
    elif b:
        u = u * fval(a, b) % P
    elif a:
        u = u * trace(a) % P
    for h in pairs:
        u = u * trace(h) % P
    return u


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


def lengths(kind, i):
    a, b = {
        "0": (0, 0),
        "8": (8, 0),
        "12": (12, 0),
        "14": (14, 0),
        "88": (8, 8),
        "77": (7, 7),
        "711": (7, 11),
    }[kind]
    assert i in (0, 1, 2) and (
        i == 2 and a + b < 18 or i == 0 and a or i == 1 and b and kind == "711"
    )
    return (
        [1, 1, a - (i == 0), b - (i == 1)]
        + [1] * (i == 2)
        + [2] * ((18 - a - b) // 2 - (i == 2))
    )


def run(shape, kind, i, p):
    groups = lengths(kind, i)
    D = {}
    for u, z in words(shape):
        v = tuple(u[j] for j in p)
        if v[0] == v[1]:
            continue
        a, b = v[2 : 2 + groups[2]], v[2 + groups[2] : 2 + groups[2] + groups[3]]
        start = 2 + groups[2] + groups[3] + (i == 2)
        pairs = tuple(sorted(tuple(sorted(v[j : j + 2])) for j in range(start, 19, 2)))
        jrange = [start - 1] if i == 2 else range(2, start)
        for j in jrange:
            row = 0 if j < 2 + groups[2] else 1
            if i < 2 and row != i and kind == "88":
                continue
            if v[j] in v[:2]:
                continue
            t = v[:2] + (v[j],)
            sign = z * (-1) ** sum(x > y for m, x in enumerate(t) for y in t[m + 1 :])
            a0, b0 = a, b
            if i < 2:
                if row == 0:
                    a0 = v[2:j] + v[j + 1 : 2 + groups[2]]
                else:
                    b0 = v[2 + groups[2] : j] + v[j + 1 : start]
                a0 += (6,) * ((i == 0) + (row == 0))
                b0 += (6,) * ((i == 1) + (row == 1))
            a0 = tuple(sorted(a0))
            b0 = tuple(sorted(b0))
            if kind in ("77", "88") and a0 > b0:
                a0, b0 = b0, a0
            key = (kind, tuple(sorted(t)), a0, b0, pairs)
            D[key] = D.get(key, 0) + sign
    return (
        sum((values(k) * w for k, w in D.items() if w), np.zeros(n, dtype=np.int64)) % P
    )


if __name__ == "__main__":
    ranks = {}
    for line in (here / "first.txt").read_text().splitlines():
        name, kind, index, perm = line.split()
        shape = get(name)
        p = get(perm)
        assert sum(shape) == 19 and len(shape) <= 6 and sorted(p) == list(range(19))
        assert insert(ranks.setdefault(name, {}), run(shape, kind, int(index), p))
    for name, d in ranks.items():
        print(name, "first rank", len(d))
