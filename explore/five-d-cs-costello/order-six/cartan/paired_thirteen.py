"""Exact branch catalogue after twelve integrations on core 64."""

from collections import Counter
from functools import cache
from itertools import product
import json
import sympy as S

a, b, s, i, k = S.symbols("a b s i k", positive=True)
M = i * k + i + k
A = M / k
B = M
C = M / i
x = b + k
y = a + i
h = C * b / (C + b)
g = A * a / (A + a)


@cache
def factors(q):
    num, den = S.cancel(q).as_numer_denom()
    if num == 0:
        return None
    return frozenset(
        f
        for p in (num, den)
        for f, n in S.factor_list(p)[1]
        if n % 2 and (f.has(a) or f.has(b))
    )


def ext():
    rows = set()
    for r, L in enumerate([A * a * s, s + a]):
        for j, R in enumerate([C * b * (B - s), b, B - s + b, C + b]):
            P = L * R
            sites = [0, -a, -g, B, None]
            if not j:
                sites += [B + b, B + h]
            for z in sites:
                v = factors(P.subs(s, z) if z is not None else S.Poly(P, s).LC())
                if v is not None:
                    rows.add(v)
    return rows


def inn():
    rows = set()
    for p in [S.S.One, y, y + 1, y - 1, x + y, x + 1, x * y]:
        # The lower limit and infinity are included.
        sites = [0, 1, -1, -x, None]
        if p not in (y, y - 1):
            sites.append(-x / (1 + x))
        for t in sites:
            v = factors(p if t is None else p.subs(a, t - i))
            if v is not None:
                rows.add(v)
        v = factors(S.Poly(p, a).LC())
        rows.add(v)
    return rows


def degree(row, v):
    return sum(int(S.degree(f, v)) for f in row)


def catalogue():
    out = ext()
    inside = inn()
    assert all(degree(v, a) <= 1 and degree(v, b) <= 1 for v in out | inside)
    assert all(not f.has(a) for u, v in product(out, inside) for f in u & v)
    poles = (
        [0, -A]
        + [u for v in (B, B + b, B + h) for u in (-v, -A * v / (A + v))]
        + [t - i for t in (0, 1, -1, -x, -x / (1 + x))]
    )
    poles = list(dict.fromkeys(S.factor(p) for p in poles)) + [None]
    for p in poles[:-1]:
        assert all(S.degree(z, b) <= 1 for z in S.cancel(p).as_numer_denom())
    for row in out | inside:
        if degree(row, a):
            f = S.prod(row)
            assert S.factor(-f.subs(a, 0) / f.diff(a)) in poles

    # Pole and endpoint evaluations, also allowing the leading coefficient in odd degree.
    @cache
    def value(q, p):
        return factors(q.subs(a, p) if p is not None else S.Poly(q, a).LC())

    classes = set()
    records = Counter()
    for l, r, p in product(out, inside, poles):
        z = frozenset()
        for f in l ^ r:
            v = value(f, p)
            if v is None:
                break
            z = z ^ v
        else:
            degree_b = degree(z, b)
            assert degree_b <= 4
            records[degree_b] += 1
            classes.add(z)

    def encode(rows):
        return sorted(str(S.prod(sorted(t, key=str))) for t in rows)

    return dict(
        exterior=encode(out),
        inner=encode(inside),
        poles=list(map(str, poles)),
        tests=dict(sorted(records.items())),
        degree=dict(sorted(Counter(degree(t, b) for t in classes).items())),
        quartic=encode(t for t in classes if degree(t, b) == 4),
    )


def control():
    m, v, t = S.symbols("m v t", positive=True)
    den = S.sqrt(m + v**2)
    F = v * den + 2 * m * v / den - 3 * m * S.asinh(v / S.sqrt(m))
    G = (v * den * (2 * v**2 - 3 * m) + 3 * m**2 * S.asinh(v / S.sqrt(m))) / 2
    assert S.simplify(G.diff(v) - 4 * v**4 / den) == 0
    assert S.simplify(G.diff(m) + F) == 0
    # The three elementary moments follow by the antiderivatives on the unit interval.
    tests = [
        (S.atanh(t) / t**2 - 1 / t, -S.atanh(t) / t - S.log(1 - t**2) / 2),
        (S.atanh(t), t * S.atanh(t) + S.log(1 - t**2) / 2),
        (t**2 * S.atanh(t), t**3 * S.atanh(t) / 3 + t**2 / 6 + S.log(1 - t**2) / 6),
    ]
    vals = []
    for r, f in tests:
        assert S.cancel(f.diff(t) - r) == 0
        vals.append(S.simplify(S.limit(f, t, 1, dir="-") - S.limit(f, t, 0, dir="+")))
    I = S.expand_log(5 + 6 * (vals[0] - 2 * vals[1] + vals[2]), force=True)
    assert S.expand(I - 12 + 16 * S.log(2)) == 0
    return dict(moments=list(map(str, vals)), full="pi^3*(3-4*log(2))/67200")


if __name__ == "__main__":
    print(json.dumps(dict(catalogue=catalogue(), control=control()), indent=2))
