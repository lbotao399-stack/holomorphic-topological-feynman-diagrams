"""Two alternating planar marks, corresponding to two symmetric function slots."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from marks import Span, words


def basis(weight):
    data = words(weight, 2, max_charge=weight % 2 + 2)
    out = defaultdict(list)
    for (q, w), rows in data.items():
        if w % 2 != weight % 2:
            continue
        for t in rows:
            a = tuple((h, i) for k, h, i in t)
            if a[-2] < a[-1]:
                out[q, w].append(a)
    return out


def normalize(a):
    if a[-2] < a[-1]:
        return a, 1
    if a[-2] == a[-1]:
        return a, 0
    return a[:-2] + (a[-1], a[-2]), -1


def lower(w):
    n = len(w) - 2
    for k, (h, i) in enumerate(w):
        z = h, i + 1
        if i >= h + 2 or k < n - 1 and w[k + 1] == z:
            continue
        a, b = normalize(w[:k] + (z,) + w[k + 1 :])
        if b:
            yield a, b * (h + 2 - i)


def bracket(w):
    n = len(w) - 2
    for j, k in combinations(range(len(w)), 2):
        if j >= n:
            continue
        h, i = w[j]
        t, l = w[k]
        c = (h + 2) * l - (t + 2) * i
        if not c:
            continue
        z = h + t, i + l - 1
        if k >= n:
            a, b = normalize(w[:j] + w[j + 1 : k] + (z,) + w[k + 1 :])
            if b:
                yield a, b * (-1) ** (j + 1) * c
        else:
            v = w[:j] + w[j + 1 : k] + w[k + 1 :]
            if z in v[:-2]:
                continue
            pos = sum(y < z for y in v[:-2])
            yield v[:pos] + (z,) + v[pos:], (-1) ** (j + k + pos) * c


def curl(word):
    n = len(word) - 2
    for i, (h, s) in enumerate(word):
        if s == h + 2 or h <= (-1 if i >= n else 1):
            continue
        z = (h - 1, s)
        if i >= n:
            a, b = normalize(word[:i] + (z,) + word[i + 1 :])
            if b:
                yield a, b * (h + 2 - s)
        else:
            other = word[:i] + word[i + 1 :]
            if z not in other[:-2]:
                pos = sum(v < z for v in other[:-2])
                yield other[:pos] + (z,) + other[pos:], (-1) ** (i + pos) * (h + 2 - s)


def quotient(V, q, t, P):
    sp = Span(V[q, t], P)
    for w in V[q, t + 2]:
        assert sp.add(lower(w))
    return sp, [w for j, w in enumerate(V[q, t]) if j not in sp.piv]


def rank(weight, P):
    V = basis(weight)
    rows = {}
    src = []
    for q in reversed(range(2, 11)):
        sp, here = quotient(V, q, weight % 2, P)
        i = sum(sp.add(bracket(w)) for w in src)
        rows[q] = len(here), i
        src = here
    rows = [
        (q, *rows[q], rows.get(q - 1, (0, 0))[1]) for q in sorted(rows) if rows[q][0]
    ]
    print("weight", weight, "q, dimensions, incoming and outgoing", *rows)
    assert [(q, d - i - o) for q, d, i, o in rows if d - i - o] == (
        [(5, 1)] if weight in (6, 7) else []
    )
    return V


def stream_test(C, S, P):
    q = 5
    space = Span([(0, k) for k in C[q - 1, 1]] + [(1, k) for k in S[q, 0]], P)
    for w in C[q - 1, 3]:
        assert space.add(((0, k), v) for k, v in lower(w))
    for w in S[q, 2]:
        assert space.add(((1, k), v) for k, v in lower(w))
    for w in quotient(S, q + 1, 0, P)[1]:
        space.add(((1, k), v) for k, v in bracket(w))
    prior = len(space.piv)
    for w in quotient(C, q, 1, P)[1]:
        col = [((0, k), v) for k, v in bracket(w)] + [((1, k), v) for k, v in curl(w)]
        space.add(col)
    r = len(space.piv) - prior
    assert r == 92
    print("prime", P, "curl and bracket", r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for p in (251, 1009):
        S, C, T = (rank(r, p) for r in (6, 7, 8))
        stream_test(C, S, p)
