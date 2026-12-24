"""Rational signed binary sections and the undifferentiated mixed mark."""

import gc
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import lattice as l

assert __debug__
axes = range(3)
group = tuple(permutations(axes))


def sign(s):
    return (-1) ** sum(i > j for i, j in combinations(s, 2))


def allowed(w):
    z = [0] * 3
    for x in w:
        k = l.kind(x)
        if k in (2, 3, 4, 6, 7, 8):
            z[(k - 2) % 4] += 1
    return z[0] % 2 == z[1] % 2 == z[2] % 2


def permute(w, s):
    a = ()
    c = 1
    for x in w:
        k = l.kind(x)
        if k in (2, 3, 4, 6, 7, 8):
            i = (k - 2) % 4
            x += 32 * (s[i] - i)
            c *= sign(s)
        a, t = l.insert(x, a)
        c *= t
    return a, c


@cache
def harmonic(m, s):
    eps = m % 2
    if m < 3 * eps:
        return ()
    b = (m - 3 * eps) // 2
    out = []
    for i in range(b + 1):
        n = tuple((2 * i + eps, 2 * (b - i) + eps, eps)[s[j]] for j in axes)
        x, y, z = n
        v = Counter()
        for j in range(x + 1):
            for k in range(y + 1):
                d = 2 * (j + k) + z
                v[d] += sign(s) ** m * Fraction(
                    (1 << z) * (-1) ** (j + y // 2) * comb(x, j) * comb(y, k),
                    comb(2 * m, d),
                )
        out.append({j: t for j, t in v.items() if t})
    return tuple(out)


def projector(A, I):
    old = defaultdict(dict)
    for w, i in I.items():
        p = l.pnum(w)
        if not allowed(w):
            continue
        for s in group:
            hv = {}
            for u, a in A[w].items():
                b, t = permute(u, s)
                l.add(hv, b, t * a)
            u = l.open_projection(hv, A)
            for k, f in enumerate(harmonic(8 - p, s)):
                for r, c in u.items():
                    assert l.cnum(r) == l.cnum(w)
                    for j, z in f.items():
                        l.add(old[i + j], (r, k), z * c * sign(s))
    return old


def project(u, B):
    r = {}
    for j, c in u.items():
        if j in B:
            l.ax(r, B[j], c)
    return r


def test(mu):
    N = l.bases(mu)
    A = {w: v for w, v in N.items() if not w or l.kind(w[0])}
    I = {}
    size = 0
    for w in A:
        I[w] = size
        size += 17 - 2 * l.pnum(w)
    if not I:
        return (0,) * 5
    B = projector(A, I)
    p = l.rank(iter(r.copy() for r in B.values()))
    p0 = l.rank(
        iter(r.copy() for r in B.values() if r and not l.cnum(next(iter(r))[0]))
    )
    rows = []
    diag = defaultdict(list)
    for i, r, ids, n in l.mats(mu):
        if i < 0:
            break
        R = project(r, B)
        if R:
            rows.append(R)
            diag[i].append({(w, k): t for (w, k), t in R.items() if l.cnum(w) == i})
    assert ids == I
    if mu == (2, 2, 2, 1, 1):
        mixed = project(
            {I[(32 * (2 + i) + 7, 32 * (6 + i) + 31)]: 1 for i in (0, 1)}, B
        )
        a0 = l.rank([r.copy() for r in diag[0]])
        a1 = l.rank([r.copy() for r in diag[0]] + [mixed.copy()])
        print("mixed", a0, a1)
        assert a1 == a0 + 1
    a = l.rank(rows)
    z = {i: l.rank(r) for i, r in diag.items()}
    b = sum(z.values())
    print("weight", mu, p, p0, a, b, p0 - z.get(0, 0), *(("EXTRA",) if a != b else ()))
    return p, p0, a, b, p0 - z.get(0, 0)


if __name__ == "__main__":
    for q, k in (
        (0, 0),
        (2, 0),
        (4, 0),
        (6, 0),
        (8, 0),
        (9, 0),
        (10, 0),
        (11, 3),
        (12, 4),
    ):
        sums = [0] * 5
        for w in combinations(range(q + 5), 5):
            mu = tuple(reversed([v - j for j, v in enumerate(w)]))
            if sum(mu) != q or not k <= mu[0] <= q // 2:
                continue
            vals = test(mu)
            sums = [x + y for x, y in zip(vals, sums)]
            for v in vars(l).values():
                if hasattr(v, "cache_clear"):
                    v.cache_clear()
            gc.collect()
        print("total", q, *sums)
