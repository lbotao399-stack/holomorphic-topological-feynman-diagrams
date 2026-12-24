"""Rational Witt transfers and polynomial rank certificates for plane degree nine."""

from itertools import combinations, pairwise
from math import gcd
from pathlib import Path
from runpy import run_path

import sympy as sp

src = Path(__file__).resolve().parents[1]
x = run_path(str(src / "plane-eight.py"))
base = x["base"]
hom, retract, insert, pbw = [base[k] for k in ("hom", "retract", "insert", "pbw")]
remainder = x["remainder"]
A, G = sp.symbols("A g")


def transfer(q, k, t):
    out = {}
    pre = {k: {(): hom(q, k)[0]}}
    for m in range(k, t, -1):
        if m not in pre:
            continue
        for w, n in pre.pop(m).items():
            for basis, coeff in n.items():
                for i, a in enumerate(basis):
                    if m - a < t:
                        continue
                    new = basis[:i] + basis[i + 1 :]
                    h = retract(new)
                    if not h:
                        continue
                    for term, s in pbw((a,) + w).items():
                        z = s * coeff * (-1) ** i
                        if m - a == t and None in h:
                            insert(out, term, z * h[None])
                        if m - a > t and len(h) > int(None in h):
                            b = pre.setdefault(m - a, {}).setdefault(term, {})
                            for u, v in h.items():
                                if u is not None:
                                    insert(b, u, -v * z)
    return out


def entry(q, k, t, a, n):
    words = transfer(q, k, t) if q == 5 else base["operators"](q, k)[t]
    value = 0
    for word, c in words.items():
        power = n - k
        for j in reversed(word):
            c *= power + (j + 1) * a
            power += j
        assert power == n - t
        value += c
    return sp.factor(value)


def univariate():
    n = sp.Symbol("N")
    g = 2 * A + n - 1
    u = 4 * A**2 + 4 * A * n - 4 * A + n**2 - 5 * n
    v = u + A * g - 2 * n
    w = u - 9 * n + 24
    for t, scale, factor in ((7, 330, g * u * w), (5, 990, g * (g - 1) * v * w)):
        assert sp.expand(scale * entry(3, 12, t, A, n) - factor) == 0
    one = entry(3, 15, 7, A, 1 - 2 * A)
    assert sp.expand(51480 * one - 210 * u.subs(n, 1 - 2 * A) * A * (A * A - 1)) == 0
    print("Univariate 12 to 7, 12 to 5 and 15 to 7 verified")
    for q, k, t, a, scale, roots in [
        (4, 22, 15, 1, 428400, (-1, 0, 1, 4, 6, 11, 14)),
        (4, 22, 15, -1, 428400, (1, 2, 3, 6, 8, 16, 27)),
        (5, 35, 26, 1, 2167704000, (-1, 0, 1, 4, 6, 11, 14, 21, 25)),
    ]:
        h = entry(q, k, t, a, n)
        assert sp.expand(scale * h - sp.prod(n - i for i in roots)) == 0
        print("Weights", k, t, "slope", a, "roots", *roots)
    # The two-variable coinvariant recurrence.
    C, F, X, Y, i = sp.symbols("C F X Y i")
    P = (
        (X - i + A - 1) * (Y + i) * (Y + i + 1)
        - F * (X - i) * (Y + i + 1)
        + (Y + i + C) * (X - i) * (X - i - 1)
    )
    assert sp.Poly(P, i).degree() == 2
    assert sp.expand(sp.Poly(P, i).LC() - (A + C + F - X - Y - 1)) == 0


class Transfer(x["Transfer"]):
    """Alternate the last n-1 variables unless they are a singleton and a tail."""

    def __init__(self, a, b, c, ordered=False):
        super().__init__(a, b, 0)
        assert len(a) == len(b) and len(c) in (0, len(a) - 1)
        self.cross = c
        self.ordered = ordered
        if ordered:
            assert len(a) == 3 and c == (1, 1)

    def basis(self, q, K):
        return [
            v
            for v in x["basis"](self.n, q, K)
            if self.ordered or all(i < j for i, j in pairwise(v[1]))
        ]

    def act(self, v, j):
        terms = super().act(v, j)
        for i, c in enumerate(self.cross):
            for h in range(1, j):
                u = list(v)
                u[i] += h
                terms.append((tuple(u), c, 0))
        if self.ordered:
            for h in range(1, j):
                terms.append(((v[0] + h, v[1] + j - h), 1, 0))
            return terms
        out = []
        for w, constant, linear in terms:
            if len(set(w)) < len(w):
                continue
            sign = (-1) ** sum(i > k for i, k in combinations(w, 2))
            out.append((tuple(sorted(w)), sign * constant, sign * linear))
        return out


def pivot(f, q, K, sample):
    p = 1009
    piv = {}
    cols = []
    for v in f.basis(q, K):
        r = {w: x["evaluate"](c, sample) % p for w, c in f.column(q, v).items()}
        while r:
            t = max(r, key=lambda a: (remainder(a), a))
            h = r[t] % p
            if not h:
                del r[t]
            elif t not in piv:
                c = pow(h, -1, p)
                piv[t] = {w: a * c % p for w, a in r.items() if a % p}
                cols.append(v)
                break
            else:
                for w, a in piv[t].items():
                    r[w] = r.get(w, 0) - a * h
    return list(piv), cols


def add(r, f, s, p):
    # r <- f*r + p*s where f is integer, p is a polynomial
    if f != 1:
        for k, v in r.items():
            r[k] = [f * x for x in v]
    for k, v in s.items():
        a = r.setdefault(k, [])
        a.extend([0] * (len(v) + len(p) - 1 - len(a)))
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(v):
                    a[i + j] += x * y
        while a and not a[-1]:
            a.pop()
        if not a:
            del r[k]
    g = 0
    for k, v in r.items():
        g = gcd(g, *v)
        if g == 1:
            return
    if g:
        for k, v in r.items():
            r[k] = [x // g for x in v]


def reduced(f, q, K, sample=70):
    rows, cols = pivot(f, q, K, sample)
    wc = set(rows)
    degree = sum(map(remainder, cols)) - sum(map(remainder, rows))
    piv = {}
    rest = []
    for c in cols:
        row = {k: p[:] for k, p in f.column(q, c).items() if k in wc}
        while row:
            top = max(row, key=lambda u: (remainder(u), u))
            if remainder(top) < remainder(c):
                rest.append(row)
                break
            assert len(row[top]) == 1
            if top not in piv:
                piv[top] = row
                break
            s = piv[top]
            add(row, s[top][0], s, [-row[top][0]])
        assert row
    colrest = [k for k in rows if k not in piv]
    assert len(colrest) == len(rest)
    for row in rest:
        for k in sorted(piv, key=lambda u: (remainder(u), u), reverse=True):
            if k in row:
                s = piv[k]
                add(row, s[k][0], s, [-v for v in row[k]])
        assert row
    return len(rows), degree, [[row.get(k, []) for k in colrest] for row in rest]


def analyze(f, q, K, start=0):
    n, d, mat = reduced(f, q, K)
    vals = [
        x["determinant"]([[x["evaluate"](p, D) for p in row] for row in mat])
        for D in range(start, start + d + 1)
    ]
    coeff = []
    for i in range(d + 1):
        coeff.append(vals[0])
        vals = [b - a for a, b in pairwise(vals)]

    def good(c):
        return c[0] and all(t * c[0] >= 0 for t in c)

    assert good(coeff)
    return n, d, len(mat)


def fixed():
    print("q A B cross K D0 dimension, then size degree reduced-size for each minor")
    for q, a, b, c, K, d, ordered in [
        (3, (1, 1), (2, 2), (), 29, 29, False),
        (2, (1, 1, 1), (2, 2, 2), (), 23, 23, False),
        (1, (1, 1, 1, 1), (2, 2, 2, 2), (), 17, 17, False),
        (2, (1, 1), (3, 3), (), 17, 17, False),
        (1, (1, 1, 1), (3, 3, 3), (), 12, 12, False),
        (2, (-1, 1), (3, 3), (1,), 17, 20, False),
        (1, (-1, 1, 1), (4, 3, 3), (1, 1), 12, 14, False),
        (1, (1, 1), (4, 4), (), 8, 8, False),
        (1, (-1, 1), (4, 4), (1,), 8, 9, False),
        (1, (-1, -1), (3, 3), (1,), 10, 10, False),
        (0, (-1, 1, 1, 1), (5, 3, 3, 3), (1, 1, 1), 7, 8, False),
        (0, (-1, 1, 1), (5, 4, 4), (1, 1), 4, 4, False),
        (0, (-1, -1, 1), (4, 4, 4), (1, 1), 7, 7, True),
    ]:
        f = Transfer(a, b, c, ordered)
        n = len(f.basis(q, K))
        out = analyze(f, q, K, d) if q else (0, 0, 0)
        inc = analyze(f, q + 1, K, d)
        assert out[0] + inc[0] == n
        print(q, a, b, c, K, d, n, *out, *inc)


def symbolic(f, q, K, d):
    piv = {}
    rest = []
    rows = f.basis(q - 1, K)

    def remove(r, k):
        a = r[k]
        for w, x in piv[k].items():
            z = sp.expand(r.get(w, 0) - a * x)
            if z:
                r[w] = z
            elif w in r:
                del r[w]

    for col in f.basis(q, K):
        r = {k: sp.expand(x["evaluate"](p, d)) for k, p in f.column(q, col).items()}
        while r:
            top = max(r, key=lambda u: (remainder(u), u))
            if remainder(top) < remainder(col):
                break
            if top in piv:
                remove(r, top)
            else:
                assert r[top].is_number
                piv[top] = {w: sp.expand(c / r[top]) for w, c in r.items()}
                r = None
                break
        if r is not None:
            rest.append((col, r))
    rr = [r for r in rows if r not in piv]
    for _, r in rest:
        for w in sorted(piv, key=lambda u: (remainder(u), u), reverse=True):
            if w in r:
                remove(r, w)
    return (
        len(piv),
        rr,
        [c for c, _ in rest],
        sp.Matrix([[r.get(w, 0) for c, r in rest] for w in rr]),
    )


def eliminate(seq, threshold):
    # A simultaneous zero forces the gcd of the univariate resultants to vanish.
    common = 0
    for h in seq[1:]:
        common = sp.gcd(sp.resultant(seq[0], h, A), common)
    assert common
    check = []
    for g in sorted(sp.ground_roots(common, G)):
        if not g.is_integer or g < threshold:
            continue
        h = sp.gcd_list([f.subs(G, g) for f in seq])
        assert h
        roots = sorted(a for a in sp.ground_roots(h, A) if a.is_integer)
        assert all(a > -4 for a in roots)
        check.append((int(g), tuple(map(int, roots))))
    print("Possible integral roots", check)


def variable():
    first = Transfer((A, 1), (6, 4), (2,))
    n, rows, cols, mat = symbolic(first, 2, 10, G - 2 * A - 5)
    assert (n, len(rows), len(cols)) == (6, 13, 4)
    # Two pairs of residual rows give the same six factors up to scalar.
    factors = []
    for i, divisor in [
        (1, A * G + 24 * A + 3 * G**2 + 8 * G - 24),
        (3, 6 * A + G**2 + 3 * G - 6),
    ]:
        seq = []
        for k, j in combinations(range(mat.cols), 2):
            det = mat[i, k] * mat[5, j] - mat[i, j] * mat[5, k]
            z = sp.Poly(sp.cancel(det / divisor), A, G, domain=sp.QQ)
            seq.append(z.monic().as_expr())
        if factors:
            assert factors == seq
        factors = seq
    a = 6 * A + G**2 + 3 * G - 6
    b = A * G + 24 * A + 3 * G**2 + 8 * G - 24
    assert sp.factor(sp.resultant(a, b, A) + G * (G + 3) * (G + 6)) == 0
    print("Two pairs and one tail, constant rank", n)
    eliminate(factors, -3)
    second = Transfer((A, 1, 1), (8, 4, 4), (2, 2))
    n, rows, cols, mat = symbolic(second, 1, 6, G - 2 * A - 7)
    assert (n, len(rows), len(cols)) == (11, 1, 4)
    print("Two pairs and two tails, constant rank", n)
    eliminate(list(mat), -6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    fixed()
    variable()
    univariate()
