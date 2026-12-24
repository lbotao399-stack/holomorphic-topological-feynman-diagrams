"""Weight 57 in the minimal positive Witt resolution."""

from fractions import Fraction
from functools import cache, lru_cache
from math import gcd
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
prior = run_path(str(here.parent / "plane-ten" / "pbw.py"))
monomials, integer, joint, add, normalize = (
    prior[k] for k in ("monomials", "integer", "joint", "add", "normalize")
)


@lru_cache(maxsize=20000)
def left(a, v):
    """Commute a letter through all equal initial letters in one step."""
    if not v or a <= v[0]:
        return {(a,) + v: 1}
    b = v[0]
    n = 1
    while n < len(v) and v[n] == b:
        n += 1
    z = {}
    val = 1
    for i in range(n + 1):
        prefix = (b,) * (n - i)
        for item, co in left(a + i * b, v[n:]).items():
            word = prefix + item
            z[word] = z.get(word, 0) + co * val
        val = val * (n - i) * (b - a - i * b) // (i + 1)
    return z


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


def solve(k, lower, r, u, v, omit=0):
    a, g = integer(u)
    b, h = integer(v)
    dl = sum(next(iter(a)))
    assert a[(1,) * dl] == 1
    M = monomials(k - lower)
    L = {(1,) * dl + w: (w, prod(a, w)) for w in M}
    W = [w for w in monomials(k - r) if not omit or w[:omit] != (1,) * omit]
    rows = {}
    rem = {}
    res = {}
    for j, w in enumerate(W):
        y = prod(b, w)
        rr = {}
        for top, (x, f) in L.items():
            if top in y:
                val = -y[top]
                rr[x] = val
                add(y, f, val)
        res[w] = y
        rem[w] = rr
        assert not (y.keys() & L.keys())
        for z, n in y.items():
            rows.setdefault(z, {})[j] = n
    piv = {}
    for word in sorted(rows, key=lambda w: (len(rows[w]), w)):
        if len(piv) == len(W) - 1:
            break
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
    test = {}
    for w, n in rr.items():
        add(test, res[w], n)
    assert not test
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
        flush=True,
    )
    return ll, rr


@cache
def columns():
    result = prior["columns"]()
    h = result[51][40]
    assert min(h) == (1,) * 11 and integer(h)[0][min(h)] == 1
    a, b = solve(57, 35, 40, result[35][26], result[40][26], 11)
    result[57] = {35: a, 40: b}
    left.cache_clear()
    return result
