"""Direct radial simplexes, exact angular transfers and tangent residues for graph 383."""

from collections import Counter, defaultdict
from functools import lru_cache, cache
from hashlib import sha256
from itertools import product, combinations
from math import comb, factorial, prod
from pathlib import Path
import json

from flint import fmpq as Q, fmpq_poly as Poly

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "explore/five-d-cs-costello/order-six"
t = Poly([0, 1])
one = Poly([1])
nu = Q(11, 2)
dim = 2 * t * prod(t + j - nu for j in range(1, 11)) / factorial(11)
verts = range(4)
pairs = list(combinations(verts, 2))


def geometry(p):
    # The rows are cut out by original edges shared by adjacent faces.
    a, b, c, d, e, f, g, h, i = p
    rim = [a, 26 - a - c - h, 26 - b - e - i, b]
    sp = [d, c, 26 - c - i - d - g, i]
    h = (a + b + d + f - 26) // 2
    tilt = [13 - sp[k] - (rim[k - 1] + rim[k]) // 2 + h * (k % 2 == 0) for k in verts]
    assert sum(tilt) == 0 and h >= 0
    ds = [(11 - r) // 2 for r in rim]
    assert all(r % 2 and -1 <= r <= 11 for r in rim)
    mins = []
    for m in range(1, 15):
        inside = lambda j: m >> (j % 4) & 1
        q = sum(r for j, r in enumerate(rim) if inside(j) != inside(j + 1))
        q -= 2 * abs(sum(d for j, d in enumerate(tilt) if inside(j)))
        q -= 2 * h * (inside(0) != inside(2))
        assert q > 0
        mins.append(q)
    return rim, ds, tilt, h, mins


def total(terms):
    a, b = Poly([]), one
    for c, d in terms:
        g = b.gcd(d)
        a, b = a * (d // g) + c * (b // g), b * (d // g)
    g = a.gcd(b)
    return a // g, b // g


@cache
def transfer(h):
    # Choose l angular factors. Enumerate all up/down paths directly.
    coeff = defaultdict(list)
    for l in range(h + 1):
        for steps in product([-1, 1], repeat=l):
            a, b = one, one
            k = 0
            for eps in steps:
                a, b = -a * (t + k + eps * nu), b * (t + k)
                k += eps
            for m in range(h - l + 1):
                coeff[k, 2 * m - h + l].append((a * comb(h, l) * comb(h - l, m), b))
    return [(k, j, *total(w)) for (k, j), w in coeff.items()]


@lru_cache(8000)
def simplex(off, tilt):
    # The two largest radial logarithms determine a pair i,j.
    # off[e]+t is the exponent on the edge e to e+1.
    rates = [t + b for b in off]
    hi = [rates[i - 1] + rates[i] - tilt[i] for i in verts]
    lo = [hi[i] + 2 * tilt[i] for i in verts]
    terms = []
    for i, j in pairs:
        k, l = [v for v in verts if v not in (i, j)]
        den = hi[i] * hi[j] * lo[k] * lo[l]
        if j == i + 2:
            # No internal edge makes this cut cost additive.
            terms.append((lo[k] + lo[l], den))
        else:
            center = rates[3] if j == i + 3 else rates[i]
            terms.append(((hi[i] + hi[j]) * (lo[k] + lo[l]), den * (hi[i] + hi[j] - 2 * center)))
    return total(terms)


def summand(ds, tilt, h):
    terms = []
    for shift, j, a, b in transfer(h):
        w = (tilt[0] + j, tilt[1], tilt[2] - j, tilt[3])
        # Gegenbauer coefficient on each rim edge, with Γ(q)/Γ(β) stripped off.
        for k in product(*(range(d + 1) for d in ds)):
            num = (-1) ** sum(k) * prod(comb(d, i) for d, i in zip(ds, k))
            off = tuple(2 * i - d + shift * (e >= 2) for e, (d, i) in enumerate(zip(ds, k)))
            den = prod(
                (t + off[e] - r + v for e, (d, r) in enumerate(zip(ds, k)) for v in range(d + 1)),
                start=one,
            )
            x, y = simplex(off, w)
            terms.append((a * x * num, b * y * den))
    u, v = total(terms)
    u = u * dim
    g = u.gcd(v)
    u, v = u // g, v // g
    assert v.degree() >= u.degree() + 2 and u(-t) * v == u * v(-t)
    assert all(not u(Q(j, 2)) and v(Q(j, 2)) for j in range(1, 11, 2))
    return u, v, len(terms)


@cache
def tangent(k):
    if not k:
        return Q(0)
    return (int(k == 1) + sum(tangent(j) * tangent(k - 1 - j) for j in range(k))) / Q(k)


def residues(u, v, stats):
    result = Counter()
    count = 0
    for z, m in v.roots():
        assert int(z) == z
        count += m
        stats["highest_pole"] = max(stats["highest_pole"], m)
        # Taylor division after translating this pole to the origin.
        p = u(t + z)
        q = v(t + z) // (t**m)
        for d in range(m - 1):
            coeff = p[d] / q[0]
            p -= coeff * q * t**d
            result[m - 1 - d] += coeff * tangent(m - 1 - d) / 2
    assert count == v.degree()
    return dict((i, x) for i, x in sorted(result.items()) if x)


@cache
def gamma(v):
    # Γ(v/2) with square-root pi suppressed for odd v, by recursion.
    if v < 0:
        return 2 * gamma(v + 2) / v
    if v <= 2:
        return Q(1)
    return gamma(v - 2) * (v - 2) / 2


def verify_coefficients(scalars, src):
    report = json.loads((BASE / "aligned/evaluate.json").read_text())
    shrink = json.loads((BASE / "paired-extra/shift.json").read_text())
    paired = json.loads((BASE / "paired/contacts.json").read_text())
    channels = (1, 3, 5)

    def read(row):
        return [Q(v) for v in row]

    old = defaultdict(Counter)
    shifted = defaultdict(Counter)
    raw = defaultdict(Counter)
    for p, *r in src["rows"]:
        for j, c in enumerate(r[-1]):
            for z in channels:
                old[2 * j][z] += Q(c) * scalars[tuple(p)].get(z, 0) / 64
    for dst, source in [(shifted, shrink), (raw, paired)]:
        for p, r in source["mixed"]["383"]:
            for j, c in r:
                for z in channels:
                    dst[j][z] += Q(c) * scalars[tuple(p)].get(z, 0)
    for i in (383, 384, 385):
        pred = {(a, b): read(v) for a, b, *v in report["polynomial"][str(i)]}
        for j, (a, b) in enumerate(src["basis"]):
            row = [
                sum(Q(r[i - 382][j]) * scalars[tuple(r[0])].get(z, 0) for r in src["rows"])
                for z in channels
            ]
            assert row == pred.get((a, b), [0, 0, 0])
    for d in (0, 2, 4, 6):
        assert [old[d][z] for z in channels] == read(report["original_divided_by_64"][str(d)])
        assert [raw[d][z] for z in channels] == read(report["paired_divided_by_two"][str(d)])
        if d:
            total = [shifted[d][z] + Q(q) for z, q in zip(channels, shrink["finite"][str(d)])]
            assert total == read(report["shifted_finite"][str(d)])

    def arctan(j, n):
        return sum(Q((-1) ** i, (2 * i + 1) * j ** (2 * i + 1)) for i in range(n))

    lo, hi = [4 * (arctan(2, n) + arctan(3, n)) for n in (56, 57)]
    assert all(
        sum(min(c * lo**k, c * hi**k) for k, c in row.items()) > 0 for row in scalars.values()
    )
    assert all(sum(max(c * lo**k, c * hi**k) for k, c in row.items()) < 0 for row in old.values())
    return {d: [str(shifted[d][z]) for z in channels] for d in (2, 4, 6)}


def run():
    src = json.loads((BASE / "six-core/two.json").read_text())["383"]
    assert src["edges"] == [[8, 1], [7, 2], [1, 3], [1, 7], [2, 6], [2, 8], [3, 6], [3, 8], [6, 7]]
    rows = list(map(json.loads, (BASE / "aligned/wheel.jsonl").read_text().splitlines()))
    stats = Counter()
    degrees = Counter()
    margins = Counter()
    channels = Counter()
    record = sha256()
    scalars = {}
    for (p, *_), (z, r) in zip(src["rows"], rows, strict=True):
        assert p == z
        rim, ds, w, h, mins = geometry(p)
        margins.update(mins)
        u, v, count = summand(ds, w, h)
        degrees[v.degree() - u.degree()] += 1
        stats["cases"] += 1
        stats["summands"] += count
        if min(rim) < 0:
            stats["negative_leg"] += 1
        if sum(rim) == 40:
            stats["critical"] += 1
        c = 8 * prod(map(gamma, p)) / prod(map(gamma, rim))
        actual = {k: c * x for k, x in residues(u, v, stats).items()}
        assert actual == {k: Q(x) for k, x in r}, (p, actual, r)
        channels[",".join(map(str, actual))] += 1
        scalars[tuple(p)] = actual
        record.update((str(u) + "/" + str(v) + "\n").encode())
    return dict(
        stats=dict(stats),
        twice_margins=dict(sorted(margins.items())),
        decay=dict(sorted(degrees.items())),
        channels=dict(channels),
        rational_digest=record.hexdigest(),
        shifted_increment=verify_coefficients(scalars, src),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
