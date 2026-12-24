"""Minimal right-module differentials for positive Witt weights 35, 40 and 51."""

from fractions import Fraction
from functools import cache, lru_cache
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

base = run_path(
    str(Path(__file__).resolve().parents[1] / "plane-witt.py"),
    init_globals={"rational": True},
)
ops = base["operators"]


@cache
def monomials(d, lo=1):
    if not d:
        return ((),)
    return tuple((a,) + x for a in range(lo, d + 1) for x in monomials(d - a, a))


@lru_cache(maxsize=20000)
def left(a, v):
    if not v or a <= v[0]:
        return {(a,) + v: 1}
    b = v[0]
    z = {(b,) + u: c for u, c in left(a, v[1:]).items()}
    add(z, left(a + b, v[1:]), b - a)
    return z


def add(z, h, c):
    if not c:
        return
    for k, v in h.items():
        z[k] = z.get(k, 0) + v * c
        if not z[k]:
            del z[k]


def prod(a, w):
    out = {}
    for u, k in a.items():
        z = {w: k}
        for b in reversed(u):
            y = {}
            for t, v in z.items():
                add(y, left(b, t), v)
            z = y
        add(out, z, 1)
    return out


def normalize(h):
    g = gcd(*h.values())
    if g > 1:
        for k in h:
            h[k] //= g


def integer(a):
    den = lcm(*(v.denominator for v in a.values()))
    raw = {w: int(den * v) for w, v in a.items() if v}
    g = gcd(*raw.values())
    return {w: v // g for w, v in raw.items()}, Fraction(den, g)


def joint(h, k):
    g = lcm(h.denominator, k.denominator)
    return int(g * h), int(g * k)


def solve(k, lower, r, u, v, omit=0):
    a, g = integer(u)
    b, h = integer(v)
    dl = sum(next(iter(a)))
    assert a[(1,) * dl] == 1
    M = monomials(k - lower)
    L = {(1,) * dl + w: (w, prod(a, w)) for w in M}
    W = [w for w in monomials(k - r) if not omit or w[:omit] != (1,) * omit]
    rows = {}
    residual = {}
    rem = {}
    for j, w in enumerate(W):
        y = prod(b, w)
        rr = {}
        for top, (x, f) in L.items():
            if top in y:
                val = -y[top]
                rr[x] = val
                add(y, f, val)
        residual[w] = y
        rem[w] = rr
        assert not (y.keys() & L.keys())
        for z, n in y.items():
            rows.setdefault(z, {})[j] = n
    piv = {}
    for word in sorted(rows, key=lambda w: (len(rows[w]), w)):
        eq = rows[word]
        normalize(eq)
        while eq:
            i = min(eq)
            if i not in piv:
                piv[i] = eq
                break
            e = piv[i]
            n, m = e[i], eq[i]
            g0 = gcd(n, m)
            n //= g0
            m //= g0
            for j in eq:
                eq[j] *= n
            add(eq, e, -m)
            normalize(eq)
    assert len(piv) == len(W) - 1
    (root,) = set(range(len(W))) - piv.keys()
    X = {root: Fraction(1)}
    for j in sorted(piv, reverse=True):
        X[j] = -sum(v * X[i] for i, v in piv[j].items() if i != j) / Fraction(piv[j][j])
    rr, _ = integer({W[i]: v for i, v in X.items()})
    check = {}
    for word, value in rr.items():
        add(check, residual[word], value)
    assert not check
    ll = {}
    for w, n in rr.items():
        add(ll, rem[w], n)
    aa, bb = joint(g, h)
    ll = {w: v * aa for w, v in ll.items()}
    rr = {w: v * bb for w, v in rr.items()}
    div = gcd(*ll.values(), *rr.values())
    if rr[min(rr)] < 0:
        div = -div
    ll = {w: v // div for w, v in ll.items()}
    rr = {w: v // div for w, v in rr.items()}
    print(
        "Source",
        k,
        "leading columns",
        len(L),
        "residual columns",
        len(W),
        "pivots",
        len(piv),
        "nonzero terms",
        len(ll),
        len(rr),
    )
    return ll, rr


@cache
def columns():
    u = ops(4, 22)[15]
    v = ops(4, 26)[15]
    a, b = solve(35, 22, 26, u, v)
    assert min(b) == (1,) * 9 and integer(b)[0][min(b)] == 1
    c, d = solve(40, 22, 26, u, v, 9)
    e, f = solve(51, 35, 40, b, d)
    left.cache_clear()
    return {35: {22: a, 26: b}, 40: {22: c, 26: d}, 51: {35: e, 40: f}}


def verify():
    from math import prod

    for k, t, slope, scale, roots in [
        (35, 26, 1, 3476088, (-1, 0, 1, 4, 6, 11, 14, 21, 25)),
        (35, 26, -1, 3476088, (1, 2, 3, 6, 8, 13, 16, 27, 41)),
        (51, 40, 1, 1, (-1, 0, 1, 4, 6, 11, 14, 21, 25, 34, 39)),
    ]:
        words = columns()[k][t]
        assert len(roots) == k - t
        for n in range(k - t + 1):
            ans = 0
            for word, c in words.items():
                power = n - k
                for j in reversed(word):
                    c *= power + (j + 1) * slope
                    power += j
                assert power == n - t
                ans += c
            assert ans == scale * prod(n - i for i in roots)
        print(
            "Entry", k, t, "slope", slope, "leading coefficient", scale, "roots", *roots
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    verify()
