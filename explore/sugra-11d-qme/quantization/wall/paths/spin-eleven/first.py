"""Support for the first Clifford family and its two comparison edges."""

import sys
from importlib import import_module
from collections import defaultdict
from functools import cache
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

path = Path(__file__).resolve().parent.parent
prior = path / "spin-ten"
sys.path.insert(0, str(path / "twelve"))
prepare = import_module("prepare")
tr = import_module("transport")

assert prepare.paths == path
helper = run_path(str(prior / "first.py"))
marks = helper["marks"]
pieri = helper["pieri"]
kostant = helper["kostant"]
edge = run_path(str(prior / "edges.py"))
paths = edge["paths"]
allowed = edge["allowed"]


def complementary(w):
    return tuple(11 - x for x in w[::-1])


tr.dual = complementary
H = tr.rows()
H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})


def fits(w, h, s, r):
    # One extra single box per two-current, one exterior triple per four-current or vector.
    N = 11 + h
    n = h + s + r
    return any(
        x[0] <= N and (n >= 5 or x[4 - n] == N)
        for x in pieri(w, (1,) * s + (3,) * (h + r))
    )


def supports(f, h):
    N = 11 + h
    groups = {}
    for p in range(2):
        for j in range(7):
            for s in range(7):
                for r in range(4):
                    e0 = 8 + f - h - 2 * s - 4 * r - j + p
                    budget = e0 + f - j - 7
                    if budget < 0:
                        continue
                    for e in range(2 * budget + 1):
                        for ks, i1, i2 in marks(e):
                            holes = budget - e - len(ks) + i1 + i2
                            if holes < 0:
                                continue
                            L = 5 - f - p - len(ks) + i1
                            for alpha, b in kostant(N, holes, e0 - e, L):
                                # Required ordinary lowering weight.
                                delta = 2 * L - b + i2 - i1
                                if (p == 1 and delta < 0) or (p == 0 and delta > 0):
                                    continue
                                for w in pieri(alpha, ks):
                                    if fits(w, h, s, r):
                                        groups.setdefault((s, r), set()).add(w)
    return groups


def artificial():
    for h in range(8):
        N = 11 + h
        for i in (0, 1):
            for m in range(-10, 0):
                for s in range(5):
                    for r in range(3):
                        for ks, tau, i1, i2 in paths(9 + m - h - 2 * s - 4 * r + i):
                            n = (32 - 2 * m + tau - i1 - i2) // 2
                            for a in range(6):
                                for b in range(6):
                                    c = n - a - b
                                    v = 16 - 2 * m - i2 - b - 2 * c
                                    if not 0 <= c <= 5 or v < 0:
                                        continue
                                    for u in range(N + 1):
                                        t = u + v + tau - 1
                                        if t < 0 or (i == 1 and 2 * m + 1 + t > 0):
                                            continue
                                        assert 2 * a + b + u + i1 == 17 + t
                                        cols = (
                                            ks + (a, b, c) + (2,) * s + (4,) * (h + r)
                                        )
                                        if not allowed(N, cols, (u, v), 1 + h + s + r):
                                            continue
                                        yield (
                                            h,
                                            "artificial",
                                            m,
                                            s,
                                            r,
                                            tuple(sorted(ks + (a, b, c))),
                                            tuple(sorted((u, v))),
                                            None,
                                        )


def free():
    for h in range(8):
        for m in range(9, 12):
            for x in range(6):
                for c in range(5):
                    b = m - x - c
                    for s in range(5):
                        for r in range(3):
                            if b >= 0 and 25 - h == x + 3 * b + 5 * c + 2 * s + 4 * r:
                                yield (
                                    h,
                                    "high",
                                    m,
                                    s,
                                    r,
                                    (x,) + (3,) * b + (5,) * c,
                                    (),
                                    None,
                                )


def odd():
    for m in (5, 6, 7):
        t = 15 - 2 * m
        for h in range(8):
            N = 11 + h
            for s in range(5):
                for r in range(3):
                    for ks, tau, i1, i2 in paths(8 + m - h - 2 * s - 4 * r):
                        if tau or i2:
                            continue
                        a = (17 + t - i1) // 2
                        if not 0 <= a <= 5:
                            continue
                        for j in range(N - t):
                            if not (m - j) % 2 or m - j > 5:
                                continue
                            if not allowed(
                                N,
                                ks + (a,) + (2,) * s + (4,) * (r + h),
                                (t + 1 + j,),
                                s + r + h,
                            ):
                                continue
                            yield h, "odd", m, s, r, (a,) + ks, (t + 1 + j,), 0


@cache
def targets(h, s, r):
    return tr.targets(H, h, (2,) * s + (4,) * r)


def high(h, w):
    a, b, c, d, e = tr.dual(w)
    positive = sum(max(v, 0) for v in (a, b, c, d, e))
    if a + b + c + d + e < h or positive - a - b - c - d - e > h:
        return True
    if h == 6:
        return (
            a <= 12
            and (d >= 3 or e >= 2 or b >= 5 and positive >= 13)
            or a <= 13
            and c >= 5
        )
    if h == 7:
        return (
            a <= 11
            and (e >= 3 or c >= 5 or a == b == 10 and c == d == 4)
            or a <= 12
            and (e >= 4 or d >= 5)
        )
    return a <= 11 and (e >= 5 or a <= 10 and d >= 5)


def test(h, s, r, ws):
    W = targets(h, s, r) & set(ws)
    if h >= 6:
        for w in ws:
            if any(not high(h, v) for v in tr.append(w, (2,) * s + (4,) * r, h)):
                W.add(w)
    return W


@cache
def grow(w, b, n):
    return {
        x
        for x in product(range(w[0], n + 1), *(range(i, j + 1) for j, i in pairwise(w)))
        if b is None or sum(x) == sum(w) + b
    }


def allowable(key, w):
    _h, name, m, _s, _r, cs, k, _l = key
    return (name not in ("high", "artificial")) or (
        m - (sum(w) - sum(cs) - sum(k)) <= 5
        and (m - (sum(w) - sum(cs) - sum(k))) % 2 == 1
    )


def check(f):
    W = defaultdict(set)
    for key in sorted(set(f())):
        h, _name, m, s, r, cs, k, strip_length = key
        n = 11 + h
        T = targets(h, s, r).copy()
        if h < 6:
            if strip_length is None:
                T = {w for w in T if sum(w) >= sum(cs) + sum(k) and allowable(key, w)}
            else:
                T = {w for w in T if sum(w) == sum(cs) + sum(k)}
            if not T:
                continue
            original_targets = T.copy()
            if strip_length is None:
                T = {
                    v
                    for w in T
                    for v in tr.horizontalstrip(w)
                    if sum(v) == sum(cs) + sum(k)
                }
            for b in reversed(k):
                T = {
                    v for w in T for v in tr.horizontalstrip(w) if sum(v) == sum(w) - b
                }
            T = T & pieri((0,) * 5, cs)
            if not T:
                continue
        else:
            T = pieri((0,) * 5, cs)
        for b in k:
            T = {v for w in T for v in grow(w, b, n)}
        if strip_length is None:
            T = {v for w in T for v in grow(w, None, n) if allowable(key, v)}
        if h < 6:
            T &= original_targets
        else:
            T = test(h, s, r, T)
        if T:
            W[h, m, s, r].update(T)
    return W


def collect():
    D = defaultdict(set)
    for f in odd, free, artificial:
        for (h, m, s, r), ws in check(f).items():
            assert h <= 2 and r == 0
            D[h, s].update(tr.dual(w) for w in ws)
    for h in range(8):
        for f in (-1, 1, 3, 5):
            for (s, r), ws in sorted(supports(f, h).items()):
                V = test(h, s, r, ws)
                if V:
                    assert s and not r and h <= 3 and f == 5
                    if h == 3:
                        assert not V & targets(0, s, r)
                    D[h, s].update(complementary(w) for w in V)
            tr.previous.cache_clear()
            tr.horizontalstrip.cache_clear()
    return D
