"""Fixed shifts, clipped polynomial minors and their inductive quotients."""

import gc
from functools import cache, lru_cache
from itertools import combinations_with_replacement, pairwise
from math import comb
from pathlib import Path
from runpy import run_path

from flint import fmpq_mat, fmpq_poly, fmpz_poly, nmod_mat

here = Path(__file__).resolve().parent
prior = run_path(str(here.parent / "plane-ten" / "fixed.py"))
pbw = run_path(str(here / "pbw.py"))
Tr, x, z = (prior[k] for k in ("Transfer", "x", "z"))


@cache
def inter(q):
    if q < 5:
        return x["integral"](q)
    assert q <= 6
    cols = pbw["columns"]()
    return {k: {t: list(p.items()) for t, p in cols[k].items()} for k in x["gon"](q)}


rem = z["remainder"]
base = fmpz_poly([1])


def cutoffkey(x):
    return rem(x), x


class Fast(Tr):
    def __init__(self, *args):
        super().__init__(*args)
        self.go = lru_cache(25000)(self.go.__wrapped__)

    def go(self, k, v, w):
        if not w:
            return {v: base}
        j = w[-1]
        out = {}
        for u, t, r in self.act(v, j):
            t -= r * (k + sum(v))
            if not t and not r:
                continue
            coef = fmpz_poly([t, r]) if r else t
            for vv, h in self.go(k - j, u, w[:-1]).items():
                out[vv] = out.get(vv, 0) + coef * h
        return out

    def column(self, q, key):
        k, v = key
        out = {}
        for target, terms in inter(q)[k].items():
            for word, c in terms:
                for u, p in self.go(k, v, word).items():
                    out[target, u] = out.get((target, u), 0) + c * p
        for w, h in out.items():
            assert h.degree() <= rem(key) - rem(w)
        return {w: h for w, h in out.items() if h}


def indices(A):
    A, n = A.rref(inplace=True)
    i = 0
    for j in range(A.ncols()):
        if i < n and A[i, j]:
            yield j
            i += 1
    assert i == n


def push(r, s, a):
    for w, h in s.items():
        p = r.get(w, 0) - a * h
        if p:
            r[w] = p
        else:
            r.pop(w, None)


def analyze(f, q, K, start):
    rows = sorted(f.basis(q - 1, K), key=cutoffkey, reverse=True)
    cols = f.basis(q, K)
    lookup = {w: i for i, w in enumerate(rows)}
    mat = nmod_mat(len(rows), len(cols), 1009)
    for j, v in enumerate(cols):
        for w, p in f.column(q, v).items():
            mat[lookup[w], j] = int(p(70) % 1009)
    rows = [rows[i] for i in indices(mat.transpose())]
    cols = [cols[j] for j in indices(mat)]
    assert len(rows) == len(cols)
    del mat
    d = sum(map(rem, cols)) - sum(map(rem, rows))
    wc = set(rows)
    piv = {}
    rest = []
    for c in cols:
        r = {w: fmpq_poly(v) for w, v in f.column(q, c).items() if w in wc}
        while r:
            k = max(r, key=cutoffkey)
            if rem(k) < rem(c):
                rest.append(r)
                break
            if k not in piv:
                assert r[k].degree() == 0
                piv[k] = {w: v / r[k][0] for w, v in r.items()}
                break
            push(r, piv[k], r[k])
        assert r
    f.go.cache_clear()
    f.column.cache_clear()
    rr = [k for k in rows if k not in piv]
    assert len(rr) == len(rest)
    keys = sorted(piv, key=cutoffkey, reverse=True)
    for r in rest:
        for k in keys:
            if k in r:
                push(r, piv[k], r[k])

    def value(u):
        if not rr:
            return 1
        return fmpq_mat([[r[k](u) if k in r else 0 for k in rr] for r in rest]).det()

    vals = [value(u) for u in range(start, start + d + 1)]
    for offset in range(32):
        diff = vals
        if vals[0]:
            while diff and vals[0] * diff[0] >= 0:
                diff = [b - a for a, b in pairwise(diff)]
            if not diff:
                return len(rows), d, len(rr), start + offset
        vals = vals[1:] + [value(start + d + offset + 1)]
    raise AssertionError("No sign certificate")


def bound(q, a, b, ordered=False):
    # With only one remaining tail its alternation is vacuous.
    if not q and len(a) == 2 and ordered:
        return 7
    return verified(q, a, b, ordered and len(a) > 2)


@cache
def verified(q, a, b, ordered):
    n = len(a)
    assert n == len(b)
    if n == 1:
        return (1, 8, 12, 22, 35, 51)[q] if a[0] == 1 else (2, 8, 16, 27)[q]
    if not q and not ordered and a[0] == 1:
        return comb(n, 2) + 1
    if not q and n == 2:
        return 7
    threshold = bound(q, a[1:], b[1:], ordered)
    K = (q + 1) * (3 * q + 2) // 2 + (n - 1) * (2 * q + 1) + comb(n - 1, 2)
    if ordered:
        K = {(0, 3): 7, (0, 4): 11, (1, 3): 14, (1, 4): 17}[q, n]
    if q == 1 and a == (-1, -1):
        K = 10
    K = max(K, threshold - 1)
    mix = tuple(
        (i, j, 1) for i in range(n - 1) if a[i + 1] == -1 for j in range(i + 1, n - 1)
    )
    c = (1,) * (n - 1) if a[0] == -1 else ()
    f = Fast(a, b, c, ordered, mix)
    size = len(f.basis(q, K))
    out = analyze(f, q, K, K) if q else (0, 0, 0, K)
    inc = analyze(f, q + 1, K, K)
    assert out[0] + inc[0] == size
    start = max(out[3], inc[3])
    print(q, a, b, int(ordered), K, start, size, *out[:3], *inc[:3], flush=True)
    del f
    gc.collect()
    return start


def main():
    print(
        "q slopes shifts ordered K D0 dimension outgoing and incoming (rank degree residual)"
    )
    for m in range(2, 7):
        for s in range(2, 9 - m):
            if m == 2 and s % 2:
                continue
            q = 9 - m - s
            start = bound(q, (1,) * s, (m,) * s)
            assert start <= {(2, 2): 62, (2, 4): 46, (3, 2): 44, (3, 3): 37}.get(
                (m, s), 40 + 2 * m - comb(m, 2) - m * s
            )
    for m in range(3, 7):
        for w in range(1, min(m - 1, 9 - m) + 1):
            n = m - w
            if n <= 1:
                continue
            for s in range(10 - m - w):
                if s + w < 2:
                    continue
                if (m == 3 or (m == 4 and w == 2)) and s % 2:
                    continue
                q = 9 - m - w - s
                for v in combinations_with_replacement(
                    [n] if m < 5 else range(1, n + 1), w
                ):
                    a = (-1,) * w + (1,) * s
                    b = tuple(y + w + s - 1 for y in v) + (m,) * s
                    start = bound(q, a, b, w > 1 and len(a) >= 3)
                    assert start <= (
                        41
                        if (m, w, s) == (3, 1, 2)
                        else 40 - w + 2 * m - comb(m, 2) - m * s
                    )
    # Auxiliary ordered shifts after clipping a variable pair.
    for a0 in range(4, 7):
        assert bound(0, (-1, 1, 1), (a0, 5, 5), True) <= 10
    for a0 in range(3, 6):
        assert bound(1, (-1, 1), (a0, 5)) <= 15
    for a0 in range(3, 7):
        for b0 in range(a0, 7):
            assert bound(0, (-1, -1), (a0, b0)) <= 8
