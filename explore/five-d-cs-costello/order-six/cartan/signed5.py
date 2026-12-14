"""Certified signed five-length sum on the marked core-one control."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
from math import prod, comb
from pathlib import Path
from tempfile import TemporaryDirectory
import json
from flint import arb, arb_poly, ctx as arbctx, fmpq as Q, fmpq_mpoly_ctx
import lift
import periods5 as p5
import poles

here = Path(__file__).resolve().parent
pencils = json.loads((here / "periods5.json").read_text())["pencils"]
parts, degree = 12, 76
bound = 10**28
radius = Q(1, 8)
circle = Q(1, 20)
scale_u, scale_v = Q(1047, 298), Q(864, 149)


def read(path, cache):
    ref = json.loads((here / "lift.json").read_text())
    den, b, _ = lift.modulus_data(pencils)
    assert den == ref["denominator"] and b == ref["bound"]
    streams = []
    for p in lift.PRIMES:
        target = cache / ("lift-" + str(p))
        if not target.exists():
            lift.stream(path, p, target)
        raw = target.read_bytes()
        assert sha256(raw).hexdigest() == ref["streams"][str(p)]
        streams.append([tuple(map(int, line.split())) for line in raw.splitlines()])
    vals = [lift.crt([[t[i] for t in col] for col in streams], den, b) for i in (0, 1)]
    return lift.exact_grid([u + v for u, v in zip(*vals, strict=True)])


# Algebraic coefficient of each sharp tripod moment. Seven exponents
# index the three reciprocal arms, their sum and the three pair sums.
zero = (0,) * 7


def linear(*terms):
    o = defaultdict(Q)
    for q, k, d in terms:
        for z, w in d.items():
            o[tuple(a + b for a, b in zip(k, z))] += q * w
    return {k: v for k, v in o.items() if v}


def powers(*pairs):
    e = [0] * 7
    for i, m in pairs:
        e[i] = m
    return tuple(e)


@cache
def edge(k, n, p):
    if n:
        return linear(
            (Q(2 * n - 1, 2 * p - 1), zero, edge(k, n - 1, p - 1)),
            (-Q(1, 2 * p - 1), powers((k, n - 1), (3, 1 - p)), {zero: 1}),
        )
    if p == 0:
        return {}
    if p < 0:
        return linear(
            (-Q(1, 2 * p), powers((3, -p)), {zero: 1}),
            (Q(2 * p + 1, 2 * p), powers((k + 4, 1)), edge(k, 0, p + 1)),
        )
    return linear(
        (Q(1, 2 * p - 1), powers((k + 4, -1), (3, 1 - p)), {zero: 1}),
        (Q(2 * p - 2, 2 * p - 1), powers((k + 4, -1)), edge(k, 0, p - 1)),
    )


@cache
def face(i, m, n, p):
    j, k = (i + 1) % 3, (i + 2) % 3
    if m:
        return linear(
            (Q(2 * m - 1, 2 * p - 1), zero, face(i, m - 1, n, p - 1)),
            (-Q(1, 2 * p - 1), powers((j, m - 1)), edge(k, n, p - 1)),
        )
    if n:
        return linear(
            (Q(2 * n - 1, 2 * p - 1), zero, face(i, m, n - 1, p - 1)),
            (-Q(1, 2 * p - 1), powers((k, n - 1)), edge(j, 0, p - 1)),
        )
    if p == 1:
        return {}
    if p < 1:
        return linear(
            *[(Q(1, 1 - 2 * p), zero, edge(x, 0, p)) for x in (j, k)],
            (-Q(2 * p + 1, 1 - 2 * p), powers((i, 1)), face(i, 0, 0, p + 1))
        )
    return linear(
        *[(Q(1, 2 * p - 1), powers((i, -1)), edge(x, 0, p - 1)) for x in (j, k)],
        (Q(2 * p - 3, 2 * p - 1), powers((i, -1)), face(i, 0, 0, p - 1))
    )


@cache
def moment(b):
    m = [6 - z for z in b]
    return linear(
        *[
            (
                Q(4, 12 - sum(b)),
                powers((i, m[i])),
                face(i, m[(i + 1) % 3], m[(i + 2) % 3], 7),
            )
            for i in range(3)
        ]
    )


@cache
def translation(k):
    return [
        (
            prod((-1) ** (a - b) * comb(a, b) for a, b in zip(k, q)),
            tuple(b - a for a, b in zip(k, q)) + (0,) * 4,
            q,
        )
        for q in product(*(range(i + 1) for i in k))
    ]


def exponent(z):
    # A/B_i, S=A²C/B1B2B3, Di=A(Bj+Bk)/(BjBk)
    *h, s, i, j, k = z
    d = (i, j, k)
    return (
        sum(h) + 2 * s + sum(d),
        s,
        *[-h[t] - s - sum(d) + d[t] for t in range(3)],
        *d,
    )


def rational(k):
    h = linear(*[(v, i, moment(q)) for v, i, q in translation(k)])
    return {exponent(z): w for z, w in h.items()}


ctx = fmpq_mpoly_ctx.get(["x", "y"])
x, y = ctx.gens()


def polynomial(row):
    return ctx.from_dict(
        {(i, j): c for i, p in enumerate(row) for j, c in enumerate(p.coeffs()) if c}
    )


def angle(k, i):
    d = defaultdict(Q)
    for v, e, q in translation(k):
        t = list(exponent(e))
        t[0] += 12 - sum(q) - 8
        t[i + 2] += sum(q) - 12
        b = tuple(q[(j + i) % 3] for j in range(3))
        d[tuple(t)] += v * lift.beta(b)
    return {k: v for k, v in d.items() if v}


pens = [a + b * y + c * x + d * x * y for a, b, c, d in pencils]
pens.extend([pens[2 + (i + 1) % 3] + pens[2 + (i + 2) % 3] for i in range(3)])


def poly(coeff, ang=0):
    o = {
        m: (angle(m, ang - 1) if ang else rational(m))
        for m, v in zip(p5.GRID, coeff)
        if any(v)
    }
    p = {m: polynomial(v) for m, v in zip(p5.GRID, coeff) if any(v)}
    den = [max(0, -min(z)) for z in zip(*(k for d in o.values() for k in d))]
    f = {}
    for m, terms in o.items():
        for k, v in terms.items():
            if k in f:
                f[k] += v * p[m]
            else:
                f[k] = v * p[m]
    order = [5, 6, 7, 1, 0, 2, 3, 4]
    # group outer order, then reverse
    for i in reversed(order):
        g = defaultdict(dict)
        for k, v in f.items():
            g[k[:i] + (0,) + k[i + 1 :]][k[i] + den[i]] = v
        f = {}
        for k, row in g.items():
            e = max(row)
            val = row[e]
            for u0 in reversed(range(e)):
                val *= pens[i]
                if u0 in row:
                    val += row[u0]
            if val:
                f[k] = val
    num = next(iter(f.values()))
    if not ang:
        den[0] += 7
    for i, m in enumerate(den):
        for _ in range(m):
            v, r = divmod(num, pens[i])
            if r:
                break
            num = v
            den[i] -= 1
    return den, num


def check(coeff, rows):
    # Direct contraction with the earlier, higher-order tripod moments.
    tests = []
    for r, t in [(1, 1), (1, 2), (2, 1), (2, 2), (8, 9)]:
        A, C, *B = [u + v * t + w * r + z * r * t for u, v, w, z in pencils]
        a = [Q(v, A) for v in B]
        p = [A, C, *B, *(sum(B) - v for v in B)]
        moments = poles.reduced_moments(a)
        totals = [Q(0)] * 4
        for n, f in zip(poles.GRID, coeff):
            val = sum(c(t) * r**d for d, c in enumerate(f))
            if not val:
                continue
            for j in product(*(range(v + 1) for v in n)):
                factor = val * prod(
                    comb(k, l) * (-u) ** (k - l) for u, k, l in zip(a, n, j)
                )
                for i, c in enumerate(moments[j]):
                    totals[i] += factor * c
        for i, (den, num) in enumerate(rows):
            assert num(r, t) / prod(v**d for v, d in zip(p, den)) == totals[
                i
            ] / A ** (7 + int(i != 0))
        tests.append([r, t])
    return tests


def compact(z, e):
    X, Y = [int(n) for n in z.degrees()]
    T = int(z.total_degree())
    u, v = scale_u, scale_v
    # x,y symbols here for r²,q²
    s, t = (x, x * y) if e else (x * y, x)
    f = sum(
        (
            d
            * u ** int(i)
            * v ** int(j)
            * (1 - s) ** int(i)
            * (1 - t) ** int(j)
            * x ** (T - int(i + j))
            * y ** int((Y - j) if e else (X - i))
            for (i, j), d in z.to_dict().items()
        ),
        ctx.constant(0),
    )
    return f, T, (Y if e else X)


def norm(P):
    return sum(
        abs(q) * (1 + radius) ** (2 * int(i + j)) for (i, j), q in P.to_dict().items()
    )


def rate(F):
    # One axis on its disk, or q on its disk while r runs around zero.
    n = 64

    def f(r, q):
        return F(r * r, q * q)

    R = Q(0)
    for j in range(n):
        q = Q(j, n)
        h = Q(1, n)
        R = max(R, (f(circle, q + h + radius) - f(0, q + h)) / f(0, q))
        for l in range(n):
            r = Q(l, n)
            for k in range(2):
                a, b = (r + h, q + h)
                R = max(
                    R, (f(a + radius * (1 - k), b + radius * k) - f(a, b)) / f(r, q)
                )
    assert R < Q(3, 10)
    return R


def bound_data(e, rows):
    ps = [compact(z, e) for z in pens]
    assert all(min(z[0].to_dict().values()) >= 0 for z in ps)
    maximum = max(rate(z[0]) for z in ps)
    lo = [Q(7, 10) * z[0](0, 0) for z in ps]
    hi = [Q(13, 10) * z[0](1, 1) for z in ps]
    assert hi[0] * hi[1] < 36 * lo[2] ** 2
    assert max(hi[3], hi[4]) ** 2 < 36 * lo[0] * lo[1]
    assert hi[0] < 120**2 and lo[1] > 1
    assert 1 - 2 * Q(3, 10) ** 2 - 6 * radius > Q(1, 16)
    mag = 0
    numerators = []
    for i, (den, N) in enumerate(rows):
        f, T, V = compact(N, e)
        numerators.append(f)
        denT = sum(d * t for d, (j, t, v) in zip(den, ps))
        denV = sum(d * v for d, (j, t, v) in zip(den, ps))
        r = 2 * (denT - T) - 5 + (2 if not i else -1)
        q = 2 * (denV - V) - 3 + (1 if not i else -1)
        assert r == [-9, 2, -10, -10][i] and q == 2
        mag += (
            norm(f)
            * 4
            * scale_u
            * scale_v
            * (1 + radius) ** q
            * (circle**r if r < 0 else (1 + radius) ** r)
            * (120 * 9 if i else 1)
            / prod(l**d for l, d in zip(lo, den))
        )
    assert mag < bound
    return [z[0] for z in ps[:5]] + numerators, maximum


def nodes(parts, n):
    z = [arb.legendre_p_root(n, k, weight=True) for k in range(n)]
    return [
        ((2 * i + 1 + x) / (2 * parts), w / (2 * parts))
        for i in range(parts)
        for x, w in z
    ]


def horner(f):
    ydim = int(f.degrees()[1]) + 1
    a = int(f.degrees()[0]) + 1
    rows = [[arb(0)] * a for j in range(ydim)]
    for (i, j), c in f.to_dict().items():
        rows[int(j)][int(i)] = arb(c)
    return [arb_poly(row) for row in rows]


def integrate(grid, pts):
    hs = [horner(f) for f in grid]
    pi2 = arb.pi() / 2
    result = arb(0)
    for r, w in pts:
        r2 = r * r
        V = [arb_poly([p(r2) for p in row]) for row in hs]
        for q, dq in pts:
            q2 = q * q
            A, C, B, F, G, f0, f1, f2, f3 = (p(q2) for p in V)
            a, c = A.sqrt(), C.sqrt()
            ac = a * c
            R0 = (
                f0
                * r
                / (
                    c
                    * (F + G) ** 4
                    * (B + r2 * G) ** 2
                    * (B + r2 * F) ** 4
                    * (B * F * G) ** 9
                    * A**4
                    * C**2
                )
            )
            R1 = f1 * r**12 * (pi2 - (r * ac / B).atan()) / B**10
            R2 = f2 * (r * F / ac).atan() / F**10
            R3 = f3 * (r * G / ac).atan() / G**10
            result += w * dq * q2 / r**10 * (R0 + (R1 + R2 + R3) * a / A**5)
    return result * 4 * scale_u * scale_v


def enclosure(value):
    m = 10**40
    lower = int((value * m).lower().floor().unique_fmpz())
    assert value > arb(Q(lower, m)) and value < arb(Q(lower + 1, m))
    return [lower, lower + 1]


def main(path, cache):
    coeff = read(path, cache)
    rows = [poly(coeff, i) for i in range(4)]
    assert [d for d, _ in rows] == [
        [4, 2, 9, 9, 9, 4, 2, 4],
        [5, 0, 10, 0, 0, 0, 0, 0],
        [5, 0, 0, 10, 0, 0, 0, 0],
        [5, 0, 0, 0, 10, 0, 0, 0],
    ]
    checks = check(coeff, rows)
    records = []
    for den, f in rows:
        raw = json.dumps(
            sorted((int(i), int(j), str(q)) for (i, j), q in f.to_dict().items())
        )
        records.append(
            dict(
                denominator=den,
                degrees=list(map(int, f.degrees())),
                degree=int(f.total_degree()),
                terms=len(f),
                sha256=sha256(raw.encode()).hexdigest(),
            )
        )
    ratio = 1 / (2 * parts * radius)
    error = 8 * bound * ratio ** (2 * degree) / (1 - ratio)
    assert error < Q(1, 10**43)
    arbctx.prec = 320
    pts = nodes(parts, degree)
    assert all(w > 0 for x, w in pts)
    sectors = []
    rates = []
    for e in (0, 1):
        grid, maximum = bound_data(e, rows)
        rates.append(str(maximum))
        sectors.append(integrate(grid, pts))
    value = sum(sectors) + arb(0, arb(error))
    assert value < 0
    return dict(
        coefficients=records,
        points=checks,
        rates=rates,
        parts=parts,
        nodes=degree,
        error=str(error),
        denominator=10**40,
        sectors=[enclosure(z + arb(0, arb(error / 2))) for z in sectors],
        without_pi=enclosure(value),
        with_pi=enclosure(value * arb.pi()),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(parents=True, exist_ok=True)
        print(json.dumps(main(args.path, folder), indent=2))
