"""Support for the first Clifford family and its two comparison edges."""

import sys
from collections import defaultdict
from functools import cache
from importlib import import_module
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
    return tuple(12 - x for x in w[::-1])


tr.dual = complementary
H = tr.rows()
H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})


witness = set()


def fits(w, h, s, r):
    # One extra single box per two-current, one exterior triple per four-current or vector.
    N = 12 + h
    n = h + s + r
    return any(
        x[0] <= N and (n >= 5 or x[4 - n] == N)
        for x in pieri(w, (1,) * s + (3,) * (h + r))
    )


def supports(f, h):
    N = 12 + h
    groups = {}
    for p in range(2):
        for j in range(8):
            for s in range(8):
                for r in range(4):
                    e0 = 10 + f - h - 2 * s - 4 * r - j + p
                    budget = e0 + f - j - 7
                    if budget < 0:
                        continue
                    for e in range(2 * budget + 1):
                        for ks, i1, i2 in marks(e):
                            holes = budget - e - len(ks) + i1 + i2
                            if holes < 0:
                                continue
                            L = 5 - f - p - len(ks) + i1
                            if holes >= 10:
                                assert L < 5
                            for alpha, b in kostant(N, holes, e0 - e, L):
                                # Required ordinary lowering weight.
                                delta = 2 * L - b + i2 - i1
                                if (p == 1 and delta < 0) or (p == 0 and delta > 0):
                                    continue
                                for w in pieri(alpha, ks):
                                    if fits(w, h, s, r) and w in targets(h, s, r):
                                        groups.setdefault((s, r), set()).add(w)
                                        if h == 6:
                                            witness.add(
                                                (
                                                    "open",
                                                    f,
                                                    s,
                                                    r,
                                                    p,
                                                    j,
                                                    tuple(ks),
                                                    i1,
                                                    i2,
                                                    holes,
                                                    L,
                                                    w,
                                                )
                                            )
    return groups


def artificial(h):
    N = 12 + h
    for i in (0, 1):
        for m in range(-12, 0):
            for s in range(8):
                for r in range(4):
                    for ks, tau, i1, i2 in paths(11 + m - h - 2 * s - 4 * r + i):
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
                                    cols = ks + (a, b, c) + (2,) * s + (4,) * (h + r)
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


def free(h):
    for m in range(9, 13):
        for x in range(6):
            for c in range(6):
                b = m - x - c
                for s in range(8):
                    for r in range(4):
                        if b >= 0 and 27 - h == x + 3 * b + 5 * c + 2 * s + 4 * r:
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


def odd(h):
    for m in (4, 5, 6, 7):
        t = 15 - 2 * m

        N = 12 + h
        for s in range(8):
            for r in range(4):
                for ks, tau, i1, i2 in paths(10 + m - h - 2 * s - 4 * r):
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
    if h < 6:
        return tr.targets(H, h, (2,) * s + (4,) * r)
    assert h == 6
    return tr.targets({6: H[6]}, h, (2,) * s + (4,) * r)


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


def check(f, h):
    W = defaultdict(set)
    for key in sorted(set(f(h))):
        h, _name, m, s, r, cs, k, strip_length = key
        n = 12 + h
        T = targets(h, s, r).copy()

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
            T = {v for w in T for v in tr.horizontalstrip(w) if sum(v) == sum(w) - b}
        T = T & pieri((0,) * 5, cs)
        if not T:
            continue
        for b in k:
            T = {v for w in T for v in grow(w, b, n)}
        if strip_length is None:
            T = {v for w in T for v in grow(w, None, n) if allowable(key, v)}

        T &= original_targets
        if T:
            W[h, m, s, r].update(T)
            if h == 6:
                witness.add(key[1:7])
    return W


def low(h):
    N = 12 + h
    for ell in range(17, 22):
        for y in [ell, ell + 1]:
            for d in (1, 2, 3, 4):
                for z in (0, 1):
                    A = 2 * d + z
                    for s in range(5):
                        for r in range(3):
                            e = 28 - h - ell - 2 * s - 4 * r - d - z
                            if e < y + d - 15:
                                continue
                            for ks, w, i1, i2 in paths(e):
                                n = y + d + (w - i1 - i2) // 2
                                for a in range(6):
                                    for b in range(6):
                                        c = n - a - b
                                        if not 0 <= c <= 5:
                                            continue
                                        for t in (
                                            range(A - 1, 2 * N + w + 1)
                                            if z
                                            else range(A - 1)
                                        ):
                                            u, v = (
                                                (y + t, y + 2 * d)
                                                if z
                                                else (y + 2 * d - 1, y + 1 + t)
                                            )
                                            l1 = u - 2 * a - b - i1
                                            l2 = v - b - 2 * c - i2
                                            assert l1 + l2 + w == t
                                            if not (0 <= l1 <= N and 0 <= l2 <= N):
                                                continue
                                            cols = (
                                                ks
                                                + (a, b, c)
                                                + (2,) * s
                                                + (4,) * (r + h)
                                            )
                                            if not allowed(
                                                N, cols, (l1, l2), 1 + h + s + r
                                            ):
                                                continue
                                            yield (
                                                h,
                                                "artificial",
                                                -d,
                                                s,
                                                r,
                                                tuple(sorted(ks + (a, b, c))),
                                                tuple(sorted((l1, l2))),
                                                None,
                                            )


def collect(h):
    for edge in free, odd, artificial, low:
        for (_, m, s, r), ws in sorted(check(edge, h).items()):
            yield edge.__name__, m, s, r, ws
        grow.cache_clear()
    for f in (-1, 1, 3, 5):
        for (s, r), ws in sorted(supports(f, h).items()):
            yield "first", f, s, r, ws
    clear()


def clear():
    for fn in [targets, pieri, grow, tr.horizontalstrip, tr.previous]:
        fn.cache_clear()
