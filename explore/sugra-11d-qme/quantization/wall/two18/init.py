"""Eighteen unbracketed slots. Cartan restrictions on the doubled E8 roots."""

import os
import sys
from functools import cache
from itertools import permutations
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path.insert(0, str(wall / "h1"))
from cartan import P, R, insert, norm, pair

families = {
    "0": (0, 0),
    "8": (8, 0),
    "12": (12, 0),
    "66": (6, 6),
    "77": (7, 7),
    "88": (8, 8),
}
X = (
    np.array(
        [
            [
                [pow(103 + 29 * i + 17 * z + j, 17, P) for z in range(8)]
                for j in range(6)
            ]
            for i in range(12)
        ],
        dtype=np.int64,
    )
    @ R.T
    % P
)


@cache
def power(word):
    a = 1
    for x in word:
        a = a * X[:, x, :] % P
    return a


@cache
def single(w):
    return power(w).sum(axis=1) % P


@cache
def weighted(w):
    return power(w) @ (pair if len(w) == 7 else norm) % P


@cache
def high(a, b):
    if len(a) in (6, 7):
        return (weighted(a) * power(b)).sum(axis=1) % P
    if not a:
        return 1
    return single(a) * (single(b) if b else 1) % P


@cache
def labels(name):
    shape = tuple(int(c, 36) for c in name)
    assert sum(shape) == 18 and len(shape) <= 6
    lab = np.zeros((1, 0), dtype=np.int64)
    signs = np.ones(1, dtype=np.int64)
    for j in range(shape[0]):
        h = sum(x > j for x in shape)
        choices = list(permutations(range(h)))
        z = [
            (-1) ** sum(x > y for i, x in enumerate(t) for y in t[i + 1 :])
            for t in choices
        ]
        signs = np.kron(signs, z)
        lab = np.column_stack(
            (lab.repeat(len(z), axis=0), np.tile(choices, (len(lab), 1)))
        )
    return lab, signs


def col(name, kind, perm):
    assert sorted(perm) == list(range(18))
    lab, z = labels(name)
    u = lab[:, perm]
    m, n = families[kind]
    w = np.zeros(len(z), dtype=np.int64)
    for a, b in [(0, m), (m, m + n)]:
        for v in np.sort(u[:, a:b], axis=1).T:
            w = 8 * w + v
    a, b = u[:, m + n :: 2], u[:, m + n + 1 :: 2]
    for t in np.sort(8 * np.minimum(a, b) + np.maximum(a, b), axis=1).T:
        w = 64 * w + t
    vals, inds = np.unique(w, return_inverse=True)
    multipliers = np.zeros(len(vals), dtype=np.int64)
    np.add.at(multipliers, inds, z)
    out = np.zeros(12, dtype=np.int64)
    for j in np.flatnonzero(multipliers):
        v = tuple(int(vals[j] >> (3 * i)) & 7 for i in reversed(range(18)))
        y = high(v[:m], v[m : m + n]) * multipliers[j] % P
        for k in range(m + n, 18, 2):
            y = y * single(v[k : k + 2]) % P
        out += y
    return out % P


def main():
    assert __debug__
    d = {}
    for row in (here / "first.txt").read_text().splitlines():
        name, kind, plan = row.split()
        perm = [int(x, 36) for x in plan]
        assert insert(d.setdefault(name, {}), col(name, kind, perm))
    for s, h in d.items():
        print("Cartan", s, len(h))


if __name__ == "__main__":
    main()
