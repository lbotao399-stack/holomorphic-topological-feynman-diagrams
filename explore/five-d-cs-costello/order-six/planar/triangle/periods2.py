"""Quadratic-weight grounded periods in dimension 15."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache, cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
from flint import fmpq as R
from periods import margins, options, panel, tri, period, twoleg, LO, HI, gamma

Q = F(15, 2)
HERE = Path(__file__).resolve().parent


@cache
def ga(a):
    if not a:
        return R(1)
    v = gamma(a)[0]
    return R(v.numerator, v.denominator)


@cache
def poly(s):
    return tuple(
        (a, b, c, R(w.numerator, w.denominator)) for (a, b, c), w in panel(s, Q).items()
    )


@cache
def measure(a, b, c):
    return tuple(R(v.numerator, v.denominator) for v in tri._with_measure(a, b, c, Q))


@lru_cache(8192)
def product(u, v):
    d = Counter()
    for a, b, c, x in poly(u):
        for i, j, k, y in poly(v):
            d[a + i, b + j, c + k] += x * y
    return tuple((a, b, c, w) for (a, b, c), w in d.items() if w)


@lru_cache(30000)
def raw(u, v, d1, d2):
    p = q = R(0)
    for a, b, c, w in product(u, v):
        x, y = measure(a - 2 * d1, b - 2 * d2, c)
        p += x * w
        q += y * w
    return p, q


def eval_pair(u, v, d):
    u, v = sorted((u, v))
    p, q = raw(u, v, d[1], d[2])
    norm = ga(d[0]) * ga(d[1]) * ga(d[2])
    return p * norm, q * norm


def verified(edges, a):
    assert all(type(x) == int and x > 0 for x in a) and sum(a) == 30 and len(a) == len(edges)
    assert all(2 * sum(a[i] for i in ids) < 15 * r for ids, r in margins(edges))

    def fill(row):
        return tuple(a[i] if i is not None else 0 for i in row)

    answer = None
    for pair, d in options(edges):
        u, v = map(fill, pair)
        y = eval_pair(u, v, fill(d))
        if answer is None:
            answer = y
        else:
            assert y == answer
    return answer


def reroute(e, alpha):
    stars, ds = options(e)[0]
    s, t = (tuple(0 if i is None else alpha[i] for i in ix) for ix in stars)
    d = tuple(0 if j is None else alpha[j] for j in ds)
    a = dict(zip(combinations(range(3), 2), d))
    for i in range(3):
        a[i, 3] = 15 - s[i] - t[i] - sum(c for (j, k), c in a.items() if k != 3 and i in (j, k))
    if max(sum(s), sum(t)) > 15:
        return
    norm = R(1)
    for x in alpha:
        norm *= ga(x)
    for omit in range(3):
        sel = [i for i in range(4) if i != omit]

        def transform(row):
            aug = (*row, 15 - sum(row))
            return tuple(aug[i] for i in sel)

        u, v = transform(s), transform(t)
        dnew = tuple(a[p] for p in combinations(sel, 2))
        assert all(min(r) >= 0 and max(r) < Q and sum(r) > Q for r in (u, v))
        assert max(dnew) < Q and sum(u) + sum(v) + sum(dnew) == 30
        m = norm
        for x in u + v:
            m /= ga(x)
        p, q = raw(*sorted((u, v)), dnew[1], dnew[2])
        yield p * m, q * m


def replay(data):
    total = [R(0), R(0)]
    lo, hi = [R(v.numerator, v.denominator) for v in (LO, HI)]
    groups = []
    for line in data.splitlines():
        edges, rows = json.loads(line)
        e = tuple(map(tuple, edges))
        partial = [R(0), R(0)]
        n = 0
        two = 0
        inv = 0
        control = 0
        least = None
        digest = sha256()
        for a, c in rows:
            v = verified(e, a)
            if (
                not n % 199
                or max(sum(a[i] for i in star if i is not None) for star in options(e)[0][0])
                > 15
            ):
                assert v == tuple(R(x.numerator, x.denominator) for x in period(e, a, Q))
                control += 1
            for j, x in enumerate(v):
                partial[j] += x * R(c)
            n += 1
            f = v[0] + v[1] * (lo if v[1] > 0 else hi)
            assert f > 0
            if least is None or f < least:
                least = f
            for other in reroute(e, a):
                assert other == v
                inv += 1
            if len(e) == 8:
                assert v == tuple(R(x.numerator, x.denominator) for x in twoleg(e, a, Q))
                two += 1
            digest.update((str((a, v)) + "\n").encode())
        if not n:
            continue
        groups.append(
            dict(
                edges=edges,
                rows=n,
                inversions=inv,
                two_leg=two,
                original=control,
                floor_min_1e25=int(least * 10**25),
                value=list(map(str, partial)),
                sha256=digest.hexdigest(),
            )
        )
        for j in (0, 1):
            total[j] += partial[j]
    return dict(groups=groups, total=list(map(str, total)))


if __name__ == "__main__":
    import square

    support, data = square.run_cpp()
    print(
        json.dumps(
            dict(
                input_sha256=sha256(data.encode()).hexdigest(), support=support, **replay(data)
            ),
            indent=2,
        )
    )
