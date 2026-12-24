"""Active equations in centered dual variables, after eliminating the trace."""

from collections import Counter
from functools import cache

import numpy as np


@cache
def mon(m, u, x, prev=(0, -1)):
    """Increasing (u, X) pairs, omitting the leading terms of trace multiples."""
    if m == 0:
        return ((),) if u == x == 0 else ()
    out = []
    for i in range(prev[0], u // m + 1) if m > 1 else [u]:
        for j in range(x + 1) if m > 1 else [x]:
            if (i, j) <= prev or m == 1 and (i - 1, j) > prev:
                continue
            for tail in mon(m - 1, u - i, x - j, (i, j)):
                out.append(((i, j),) + tail)
    return tuple(out)


def change(t, i, a, b):
    u, x = t[i]
    v = (u + a, x + b)
    if v in t:
        return (), 0
    y = list(t)
    del y[i]
    pos = sum(w < v for w in y)
    y.insert(pos, v)
    return tuple(y), (-1) ** (i + pos)


@cache
def red(t):
    """Reduce a sorted wedge of pairs modulo multiplication by the trace."""
    u, x = t[-1]
    if (u - 1, x) <= t[-2]:
        return {t: 1}
    v = t[:-1] + ((u - 1, x),)
    out = Counter()
    for i in range(len(v) - 1):
        w, s = change(v, i, 1, 0)
        if s:
            for a, b in red(w).items():
                out[a] -= s * b
    return {a: b % 251 for a, b in out.items() if b % 251}


def matrix(m, u, x):
    """Stack the derivative for centering X and all nonzero moment equations."""
    cols = mon(m, u, x)
    rows = [((0, 0), w) for w in mon(m, u, x - 1)]
    for j in range(1, x + 1):
        rows.extend(((j, 1), w) for w in mon(m, u + 1, x - j))
    print("matrix", m, u, x, len(rows), len(cols), flush=True)
    ids = dict(zip(rows, range(len(rows))))
    A = np.zeros((len(rows), len(cols)), dtype=np.uint8)
    for k, t in enumerate(cols):
        for i, (_, j) in enumerate(t):
            fact = 1
            for r in range(1, j + 1):
                fact *= j + 1 - r
                for f in [0, 1] if r == 1 else [1]:
                    w, s = change(t, i, f, -r)
                    if s:
                        for a, b in red(w).items():
                            row = ids[((r * f, f), a)]
                            A[row, k] = (int(A[row, k]) + s * fact * b) % 251
    return A
