"""Two orientations of the primary closed wheel in exterior coordinates."""

import sys
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from waves import P


@cache
def wedge(n, r):
    """Matrices of e_i wedge (-), from rank r to r+1. Transpose is contraction."""
    src = list(combinations(range(n), r))
    dst = list(combinations(range(n), r + 1))
    op = np.zeros((n, len(dst), len(src)), dtype=np.int64)
    for i, row in enumerate(src):
        for j in range(n):
            if j not in row:
                col = tuple(sorted((*row, j)))
                op[j, dst.index(col), i] = (-1) ** col.index(j)
    return op


def multiply(v, r):
    return np.tensordot(v, wedge(len(v), r), axes=1)


def trace_loop(v, p, y, r):
    n = len(p[0])
    raw = []
    ambient = []
    eye = np.eye(wedge(n, r).shape[2], dtype=np.int64)
    for i, (u, q, b) in enumerate(zip(v, p, y)):
        a = y[i - 1]
        assert np.array_equal(q, b - a)
        assert u @ q == 0
        # Wedge the incoming polyvector with the vector, then take outgoing divergence.
        g = multiply(b, r).T @ multiply(u, r)
        h = eye * (u @ a)
        if r:
            h -= multiply(u, r - 1) @ multiply(q, r - 1).T
            assert np.array_equal(h - g, multiply(u, r - 1) @ multiply(a, r - 1).T)
        if r:
            assert not (multiply(b, r - 1).T @ g).any()
        raw.append(g)
        ambient.append(h)

    def trace(blocks):
        m = eye
        bound = prod(int(abs(g).sum(axis=1).max()) for g in blocks) * len(eye)
        assert bound < 2**59
        for g in blocks:
            m = g @ m
        return int(m.trace())

    return trace(raw), trace(ambient)


def check():
    rng = Random(53135)
    for d, ntrials in ((3, 16), (5, 24), (7, 8)):
        count = 0
        for _ in range(ntrials):
            p = np.vstack((np.eye(d, dtype=np.int64), -np.ones(d, dtype=np.int64)))
            if d == 5:
                assert np.array_equal(p, P)
            v = np.array(
                [
                    [rng.choice((-1, 0, 1)) if i != j else 0 for j in range(d)]
                    for i in range(d + 1)
                ]
            )
            v[-1] = rng.sample([1, -1] + [0] * (d - 2), d)
            t = np.array([rng.randint(1, 2) for _ in range(d + 1)])
            partial = p.cumsum(axis=0)
            y = t.sum() * partial - t @ partial
            p = t.sum() * p
            pairs = []
            prev = 0
            for r in range(d):
                direct, ambient = trace_loop(v, p, y, r)
                assert direct == ambient - prev
                prev = direct
                if r % 2:
                    pairs.append(direct)
                    reversed_trace, _ = trace_loop(
                        v[::-1], p[::-1], -np.roll(y, 1, axis=0)[::-1], d - 1 - r
                    )
                    assert direct == reversed_trace
            count += bool(sum(pairs))
        assert count
        print("dimension", d, "trials", ntrials, "nonzero odd trace sums", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
