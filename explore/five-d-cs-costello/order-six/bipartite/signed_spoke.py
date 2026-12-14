"""Doubly vacant spokes 04 and 15. The signed angular edge has no lower cutoff."""

from collections import Counter
from functools import cache
from fractions import Fraction as F
from itertools import product
from hashlib import sha256
import json
from flint import fmpq as Q, fmpq_mat
from spoke import one, mzero, gamma, OTHER, intervals
from one import poles, beta, add, shuffle, trig, coef, tidy, letter
from reduce import E, EDGES
import reduce


def norm_signed(bet, gam):
    f = bet[-1]
    assert not f % 2 and f > 0 and all(v % 2 for v in bet[:-1])
    C = [
        sum(26 - 2 * gam[i] - bet[i - 1] - bet[i] for i in range(j + 1))
        for j in range(len(bet))
    ]
    assert C[-1] == 0
    D = [(11 - v) // 2 for v in bet[:-1]]
    h = 13 - f
    poles = []
    for sgn in (1, -1):
        P = []
        for i, k in enumerate(D):
            z, rem = divmod(f - bet[i] + sgn * C[i], 2)
            assert not rem and k >= 0
            P.extend(z - 2 * j for j in range(k + 1))
        assert max(Counter(P).values()) <= 2
        poles.append(tuple(sorted(P)))
    A, B = poles
    assert f > max(A) and f > max(B), (bet, gam, A, B)
    assert all(
        A.count(r) == B.count(u) == 1 and (r + u) % 2 for r in A for u in B if r + u >= f
    )
    assert 2 * sum(D) + 11 - f > 5
    return h, *sorted(poles)


@cache
def outer_signed(p, q, w):
    if q >= -1:
        return one.outer(p, q, w)
    g, h = trig(p, q)
    out = Counter()
    for k, c in h:
        out[k + w] += c
    for (a, b), c in g:
        assert w in ("", "x"), (p, q, w, a, b)
        out[w] += coef(a, "", -b) * c
        if w:
            out[""] -= coef(a, "x", -b) * c
        out[""] -= coef(b, w, -a) * c
        if w:
            i, j = letter[w[0]]
            add(out, outer_signed(a + i, b + j, w[1:]), -c)
    return tidy(out)


@cache
def pair_signed(h, r, i, u, j):
    if r + u <= 12 - h:
        return one.pair(h, r, i, u, j)
    assert i == j == 1 and (r + u) % 2
    val = Counter()
    for (a, b, w), x in beta(h, r, i):
        for (c, d, v), y in beta(h, u, j):
            k = 12 - h - r - u + b + d
            for k2 in (k, k + 2):
                for word, m in shuffle(w, v):
                    add(val, outer_signed(-23 + a + c, k2, word), 2 * m * x * y)
    return tidy(val)


@cache
def exchange_signed(h, P, U):
    v = Counter()
    for r, i, x in poles(P):
        for u, j, y in poles(U):
            add(v, pair_signed(h, r, i, u, j), x * y)
    return tidy(v)


def signed_mix(rim, hub, coeff):
    h, P, U = norm_signed(rim, hub)
    out = dict(exchange_signed(h, P, U))
    u, y, z, o = map(lambda k: F(out.get(k, 0)), ["", "xx", "tc", "lcc"])
    k = out.get("sxtc", 0)
    assert out.get("cc", 0) == -z
    assert (
        out.get("sctx", 0) == k and out.get("stcx", 0) == 2 * k and out.get("stxc", 0) == 2 * k
    )
    assert out.get("lxx", 0) == -o and 2 * out.get("xtx", 0) == o
    assert not set(out) - set(
        ["", "xx", "tc", "cc", "lcc", "lxx", "xtx", "sxtc", "sctx", "stcx", "stxc"]
    )
    fac = coeff * gamma(13) / gamma(h) ** 2
    for i in rim:
        fac *= gamma(13 - i) / gamma(i)
    return tuple(
        fac * Q(v.numerator, v.denominator) for v in (u, y / 8 - z / 24, 21 * o / 16, -o / 8, k)
    )


def enumerate_all():
    for a in range(-9, 12, 2):
        for e, f in product(range(2, 13, 2), repeat=2):
            for u, y, m in product(range(2, 13, 2), repeat=3):
                b = 26 - a - y - f
                d = 26 - a - u - e
                c = m + y + u + a - 26
                if max(b, c, d) > 11:
                    continue
                for z in range(2, 13, 2):
                    w = 26 - m - y - z
                    v = 26 - b - c - e - z
                    t = 26 - c - d - f - w
                    if min(w, v, t) < 2 or max(w, v, t) > 12:
                        continue
                    p = (a, b, c, d, e, f, 0, y, z, w, u, 0, v, t, m)
                    if any(p[i] + p[j] + p[k] >= 26 for i, j, k in reduce.TRIS):
                        continue
                    yield reduce.canonical(p)


def sides(p):
    return sorted({f(p) for f in reduce.ACT if f(p)[6] == f(p)[11] == 0})


def route(q):
    z = tuple(q[E[i]] for i in OTHER)
    z, coeff, k = mzero.flip(z, 4, 1, 2)
    assert k == 4
    a = tuple(z[OTHER.index(e)] for e in EDGES)
    r = (0, 1, 4, 5)
    b = tuple(a[E[i, j]] for i, j in zip(r, r[1:] + r[:1]))
    g = tuple(a[E[i, 2]] for i in r)
    return signed_mix(b, g, coeff)


def period(p):
    reduce.check(p)
    assert min(p[4:]) == 0 and p.count(0) == 2
    v = route(sides(p)[0])
    z = Q(0)
    return (z, v[0], v[1], z, z, z, z, *v[2:])


def verify():
    iv = intervals()
    digest = sha256()
    stats = Counter()
    labelled = 0
    d = sorted(set(enumerate_all()))
    vals = {}
    neg = set()
    mins = None
    pws = []
    pvi = []
    for p in d:
        ss = sides(p)
        labelled += len({f(p) for f in reduce.ACT})
        stats[ss[0][0]] += 1
        if ss[0][0] < 0:
            neg.add(p)
        v = route(ss[0])
        if len(ss) > 1:
            assert v == route(ss[1]), (p, v, route(ss[1]))
        assert 2 * v[2] + 21 * v[3] == 0
        u = (v[0], v[1], 0, *v[2:])
        low = sum(a * (z if a < 0 else y) for a, (y, z) in zip(u, iv, strict=True))
        assert low > 0, (p, v, low)
        if mins is None or low < mins:
            mins = low
        vals[p] = v
        digest.update((str(p) + str(v) + "\n").encode())
        if p in neg and len(pws) < 4:
            w = [v[0], v[1], v[2], v[4]]
            if fmpq_mat(pvi + [w]).rank() > len(pws):
                pws.append(p)
                pvi.append(w)
    assert len(pws) == 4 and fmpq_mat(pvi).det()
    eq = Counter()
    seen = set()
    for p in d:
        q = sides(p)[0]
        for x in (0, 1, 4, 5):
            try:
                rr = Counter()
                for r, c in reduce.identity(q, x, 2, 3):
                    k = reduce.canonical(r)
                    rr[k] += c
                if not rr.keys() <= vals.keys():
                    continue
            except AssertionError:
                # Only use additional checks with strict exponents throughout.
                continue
            rr = {t: c for t, c in rr.items() if c}
            if not rr:
                continue
            for i in range(5):
                assert not sum(c * vals[t][i] for t, c in rr.items()), (p, x, rr)
            meets = rr.keys() & neg
            eq[bool(meets)] += 1
            seen.update(meets)
    return dict(
        orbits=len(d),
        labelled=labelled,
        angular_edge=dict(sorted(stats.items())),
        sha256=digest.hexdigest(),
        floor_minimum_1e30=int(mins * 10**30),
        signed_orbits=len(neg),
        checked_signed_orbits=len(seen),
        additional_equations=sum(eq.values()),
        signed_equations=eq[True],
        witnesses=pws,
        values=[list(map(str, r)) for r in pvi],
        determinant=str(fmpq_mat(pvi).det()),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
