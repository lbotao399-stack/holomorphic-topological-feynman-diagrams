"""The minimum face on core 41 by iterated angular differences."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial as fact, prod
import json
from flint import fmpz_mpoly_ctx

import mixed_wheel as m
from mixed_wheel import (
    w,
    Q,
    X,
    LAMBDA,
    M,
    transfers,
    shifts,
    ratio,
    fused,
    panel,
    pi_bounds,
    Core,
    GRAPHS,
    LABELS,
    IDX,
    endpoints,
)

LINKS = [
    (0, 2),
    (1, 2),
    (0, 1),
    (3, 4),
    (0, 4),
    (0, 3),
    (1, 3),
    (2, 3),
    (1, 5),
    (4, 5),
    (1, 4),
    (3, 5),
]
WEIGHTS = [3, 0, 0, 3, 0, 0, 0, 0, 0, 3, 3, -4, -4, 0, -4]
MINIMUM = -56


def face(c, labels):
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    oldlinks, oldminimum = m.LINKS, m.MINIMUM
    try:
        m.LINKS, m.MINIMUM = LINKS, MINIMUM
        m.check_tree(c)
        return m.tied(c, panel(c, labels), WEIGHTS, z)
    finally:
        m.LINKS, m.MINIMUM = oldlinks, oldminimum


def spectral(rim, hub, h):
    assert h >= 0 and all(1 <= b <= 13 and b % 2 for b in rim)
    ds = [(13 - b) // 2 for b in rim]
    margin = min(w.margin(rim, shifts(rim, hub, h, j)) for j in {-h, h})
    assert margin > 0 and sum(ds) + h >= 4
    out = {}
    peak = Q(-100)
    for (delta, j), (a, b) in transfers(h).items():
        left, right = [], []
        for i, (center, d) in enumerate(zip(shifts(rim, hub, h, j), ds)):
            shift = delta if i >= 2 else 0
            left.extend(range(center - d - shift, center + d - shift + 1, 2))
            right.extend(range(center - d + shift, center + d + shift + 1, 2))
        low = min(left + right)
        # The parity of every node is common for integer spokes.
        l, r = [tuple(sorted(Q(t - low, 2) for t in col)) for col in (left, right)]
        assert all(int(z) == z for z in l + r)
        peak = max(peak, max(l) - min(r))
        u, v = w.radial(l, r)
        w.combine(out, 0, a * u, b * v)
    assert peak < LAMBDA
    u, v = out[0]
    u *= M
    g = u.gcd(v)
    u, v = u // g, v // g
    assert u.degree() + 2 <= v.degree()
    assert u(-X) * v == u * v(-X)
    return u, v, margin, int(2 * peak)


def sum_series(num, den):
    result = Counter()
    coeff = Counter()
    total = 0
    for node, power in den.roots():
        total += power
        j = 2 * node
        assert int(node) == node and power <= 7 and abs(j) <= 12
        factor = (den // ((X - node) ** power))(X + node)
        top = num(X + node)
        a = []
        for t in range(power):
            v = (top[t] - sum(a[l] * factor[t - l] for l in range(t))) / factor[0]
            a.append(v)
            k = power - t
            m = 13 - int(j)
            coeff[k, m % 2] += v
            result[0] -= v * sum(Q(2, r) ** k for r in range(1 if m % 2 else 2, m, 2))
    assert total == den.degree()
    for (k, odd), v in coeff.items():
        if v:
            assert k % 2 == 0
            zeta = (-1) ** (k // 2 + 1) * 2 ** (k - 1) * w.bernoulli(k) / fact(k)
            result[k] += v * zeta * ((2**k - 1) if odd else 1)
    assert result[0] == 0
    return tuple(Fraction(str(result[i])) for i in [2, 4, 6])


def angular(tip, split):
    p, r, t, u = tip
    j, k, l = split
    mult = 2 // prod(fact(2 - b) for b in split)
    A, B, C = 5 + 2 * j, 5 + 2 * k, 2 * r + 5 + 2 * l
    merge = ratio([2, 2, 2 * r, A - 2, B - 2, C - 2 * r], [A, B, C], 0)
    residual = ratio([13, 2, 2, 2 * p, 2 * t, 2 * u, A, B, C], [], 4)
    swap = ratio([2, 13, 2, 13], [13, 2, 13, 2], 0)
    rim = (A, C, 13, 13)
    hub = (2 * p, 2 * t, 2 * u, 2)
    H = 3 - k
    num, den, margin, peak = spectral(rim, hub, H)
    row = sum_series(num, den)
    coeff = Fraction(
        str(
            mult
            * merge
            * residual
            * swap
            * prod(Q(fact((13 - b) // 2)) / w.gamma(b) for b in rim)
        )
    )
    vals = [coeff * v for v in row]
    return (
        dict(
            tip=tip,
            split=split,
            rim=rim,
            spokes=hub,
            diagonal=H,
            margin=margin,
            twice_max_gap=peak,
            max_order=max(n for _, n in den.roots()),
            coefficient=str(coeff),
            value=list(map(str, vals)),
        ),
        vals,
    )


def check_factors(target, groups):
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    x, y, r, t, u = z[1], z[2], z[6], z[7], z[8]
    p = z[4]
    T = p * u * (p + t + u) ** 2 * (r * (p + t + u) + 3 * p * u + t * u)
    F = (
        x
        * y**3
        * z[11] ** 4
        * z[12] ** 5
        * z[14] ** 5
        * (x * y + x * z[5] + y * z[5]) ** 3
        * T
    )

    def check(poly, table, denominator):
        coeff = {tuple(map(int, k)): int(v) for k, v in poly.to_dict().items()}
        assert set(coeff) == set(table)
        for k, v in coeff.items():
            a, b, c = table[k]
            assert denominator * a == v and a == 4 * b and c == 0

    check(
        F,
        {
            tuple(e - 1 for e in t["powers"]): list(map(Fraction, t["weights"]))
            for t in target
        },
        36,
    )
    check(
        T,
        {
            (0, 0, 0, 0, p - 1, 0, r - 1, t - 1, u - 1, 0, 0, 0, 0, 0, 0): [
                w[j] for j in [2, 4, 6]
            ]
            for (p, r, t, u), w in groups.items()
        },
        792,
    )


def run():
    labels = [v for v in LABELS if GRAPHS[v[0]]["core"] == 41]
    c = Core(endpoints(303))
    assert len(labels) == 32 and all(endpoints(i) == c.edges for i, t, q in labels)
    ans, blocks = face(c, labels)
    assert len(blocks) == 8
    all_terms = sorted(set().union(*(set(v) for v in blocks.values())))
    assert len(all_terms) == 190
    target = []
    groups = {}
    for u in all_terms:
        assert sum(i * j for i, j in zip(u, WEIGHTS)) == MINIMUM and sum(u) == 30
        a = tuple(i + 1 for i in u)
        assert tuple(a[i] for i in [0, 3, 9, 10, 11, 12, 13, 14]) == (
            1,
            1,
            1,
            1,
            5,
            6,
            1,
            6,
        )
        tip = a[4], a[6], a[7], a[8]
        r, d = fused(a)
        assert r == 13 and sum(tip) == 10
        val = Counter()
        for i, t, q in labels:
            v = blocks.get((i, tuple(t)), {}).get(u, 0)
            for j, z in q:
                val[j] += v * Fraction(z)
        target.append(
            dict(powers=a, fusion=str(d), weights=[str(val[i]) for i in [2, 4, 6]])
        )
        V = groups.setdefault(tip, Counter())
        for j, v in val.items():
            V[j] += v * d
    assert len(groups) == 19
    check_factors(target, groups)
    rows = []
    result = [[Fraction(0) for _ in range(3)] for j in range(3)]
    for tip, V in sorted(groups.items()):
        for split in product(range(3), repeat=3):
            if sum(split) != 4:
                continue
            row, v = angular(tip, split)
            rows.append(row)
            for i, k in enumerate([2, 4, 6]):
                for j, x in enumerate(v):
                    result[i][j] += V[k] * x
    lo, hi = pi_bounds()

    def enclose(row):
        if not any(row):
            return None
        a, b, c = row
        left = a + min(b * lo**2, b * hi**2) + min(c * lo**4, c * hi**4)
        right = a + max(b * lo**2, b * hi**2) + max(c * lo**4, c * hi**4)
        n = 10**40 * left // 1
        assert n < 10**40 * left and 10**40 * right < n + 1 and n not in (-1, 0)
        return n

    return dict(
        cotrees=c.U,
        costs=[
            [i, t, *ans[i, tuple(t)], len(blocks.get((i, tuple(t)), {}))]
            for i, t, q in labels
        ],
        terms=target,
        groups=[
            [list(k), *[str(v[i]) for i in [2, 4, 6]]]
            for k, v in sorted(groups.items())
        ],
        wheels=rows,
        coefficients=[list(map(str, v)) for v in result],
        floor40=list(map(enclose, result)),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
