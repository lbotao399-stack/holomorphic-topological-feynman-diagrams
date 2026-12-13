"""Certified lattice sums for the sixth-order physical determinant."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, prod
from pathlib import Path
import json

from sample import HERE, ORDER, RANKS, REAL, original, read

STRIP = REAL * Q(8, 7) ** 90
CHAMBERS = Q(factorial(19) * 2**18, 6**6)


def radius(n):
    assert isinstance(n, int) and n >= 1
    return 2 * n * n - 2


def nodes(n):
    r = radius(n)
    return (r + 1) ** 19 - r**19


def lattice(n):
    """Select the unique representative with minimum index zero, without sorting the other 18."""
    r = radius(n)
    powers = [Q((n + 1) ** (2 * j) * n ** (2 * (r - j))) for j in range(r + 1)]
    for first in range(19):
        for left in product(range(1, r + 1), repeat=first):
            for right in product(range(r + 1), repeat=18 - first):
                yield tuple(powers[k] for k in left + (0,) + right)


def shell(r):
    assert r >= 1
    return (r + 1) ** 19 - 2 * r**19 + (r - 1) ** 19


def errors(n):
    """Fourier aliases and omitted lattice samples, before colour factors."""
    r = radius(n)
    s = Q(1, 4**n)
    fourier = STRIP * CHAMBERS * (((1 + s) / (1 - s)) ** 18 - 1)
    # The polynomial shell count has degree 17. Use the exact forward differences.
    a = [shell(r + 1 + j) for j in range(18)]
    g = 0
    for j in range(18):
        g += a[0] * n**j * (n + 1)
        a = [y - x for x, y in zip(a, a[1:])]
    omitted = REAL * Q(2, n) ** 18 * 2 * s * g
    return fourier, omitted


def sufficient_index(bits, mass):
    """Guarantee the two analytic errors at most 2^(-bits) in all normalized channels."""
    n = 1
    while sum(errors(n)) * max(mass) > Q(64 * 27, 2**bits):
        n += 1
    return n


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    values = [a * b for a in x for b in y]
    return min(values), max(values)


def scale(x, c):
    return mul(x, (c, c))


def constants(n, terms):
    a = Q(1, 2 * n + 1)
    h = 4 * sum(a ** (2 * k + 1) / (2 * k + 1) for k in range(terms))
    dh = 4 * a ** (2 * terms + 1) / ((2 * terms + 1) * (1 - a * a))

    def atan(d):
        t = sum(Q((-1) ** k, (2 * k + 1) * d ** (2 * k + 1)) for k in range(terms))
        step = Q((-1) ** terms, (2 * terms + 1) * d ** (2 * terms + 1))
        return tuple(sorted((t, t + step)))

    pi = add(scale(atan(5), 16), scale(atan(239), -4))
    assert 3 < pi[0] < pi[1] < 4
    return (h**18, (h + dh) ** 18), pi


def finite(meta, pi):
    x = mul(pi, pi)
    out = []
    for rank in RANKS:
        a, b, c = map(Q, meta["finite_channels"][str(rank)])
        out.append(add((a, a), mul(x, add((b, b), scale(x, c)))))
    return out


def radical(x, d, bits):
    """Dyadic bounds, returned as numerators, on x divided by sqrt(d)."""
    a, b = x.numerator, x.denominator
    z = isqrt((a * a << (2 * bits)) // (b * b * d))
    y = z + int(z * z * b * b * d != a * a << (2 * bits))
    return (z, y) if a >= 0 else (-y, -z)


def point(i, orders, t):
    """At one integer length tuple return the four rational numerators and common radical."""
    edges = [(a, b) for path in original.GRAPHS[i]["chains"] for a, b in zip(path, path[1:])]
    volume = prod(t)
    out = [Q(0)] * 4
    u = None
    for p, weights in orders.items():
        value, d = original.density(edges, t, [original.P[j] for j in p])
        assert d == int(d) > 0 and u in (None, int(d))
        u = int(d)
        for rank, w in weights.items():
            out[rank // 2] += w * value * volume
    return u, out


def raw_nodes(n, rows):
    for i, orders in sorted(rows.items()):
        for t in lattice(n):
            yield point(i, orders, t)
        original.net_and_cycles.cache_clear()


def rounded_sum(seq, bits):
    acc = [(0, 0)] * 4
    for d, row in seq:
        acc = [add(a, radical(x, d, bits)) for a, x in zip(acc, row, strict=True)]
    return [(Q(a, 2**bits), Q(b, 2**bits)) for a, b in acc]


def enclose(n, total, mass, meta, terms):
    """Add the already integrated graphs, analytic error and geometric absolute bound."""
    h, pi = constants(n, terms)
    denom = Q(1, 64) / pi[1] ** 3, Q(1, 64) / pi[0] ** 3
    finite_values = finite(meta, pi)
    err = sum(errors(n))
    records = []
    for known, value, w in zip(finite_values, total, mass, strict=True):
        level = mul(h, value)
        term = mul(denom, level)
        lo, hi = mul(denom, add(level, (-err * w, err * w)))
        clipped = max(lo, -w), min(hi, w)
        assert clipped[0] <= clipped[1]
        records.append(dict(finite=known, sampled_residual=term, full=add(known, clipped)))
    return records


def interval(stream, n, bits=96):
    """Compute level n from the actual stream. Work grows as the number of lattice nodes."""
    rows, meta = read(stream)
    mass = [sum(abs(w.get(k, 0)) for r in rows.values() for w in r.values()) for k in RANKS]
    precision = bits + 2 * n + (len(rows) * nodes(n)).bit_length()
    total = rounded_sum(raw_nodes(n, rows), precision)
    return enclose(n, total, mass, meta, bits + n)


def round_out(pair, places):
    power = 10**places
    return [pair[0] * power // 1, -((-pair[1] * power) // 1)]


def summary():
    data = json.loads((HERE / "sample.json").read_text())
    meta = json.loads((ORDER / "links" / "repeated.json").read_text())
    assert data["source_sha256"] == meta["remaining_sha256"]
    mass = list(map(Q, data["mass"]))
    central = rounded_sum(((d, list(map(Q, row))) for d, *row in data["radicals"]), 220)
    first = enclose(1, central, mass, meta, 90)
    records = {}
    for k, item in zip(RANKS, first):
        records[k] = {key: round_out(val, 24) for key, val in item.items()}
        assert prod(item["sampled_residual"]) > 0
    thresholds = {}
    for bits in (0, 16, 64, 128):
        n = sufficient_index(bits, mass)
        thresholds[bits] = dict(n=n, radius=radius(n), nodes=nodes(n))
    return dict(
        scaled_by=10**24, unit_sample=records, analytic_errors_below_inverse_powers_of_two=thresholds
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    f = HERE / "grid.json"
    out = summary()
    text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    if args.write:
        f.write_text(text)
    else:
        assert f.read_text() == text
    print(text, end="")
