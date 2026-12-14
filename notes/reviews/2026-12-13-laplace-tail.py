"""Recompute rank and continuation data via endpoint parity spans and inclusion sets."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import prod, factorial, isqrt
from pathlib import Path
import sys

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/planar/triangle"
    ),
)
from tri import tri, diags
import json

S = 2**48


def ceil(x):
    return -((-x.numerator) // x.denominator)


def sqrt_unit(n):
    y = isqrt(S * S // n)
    return Q(y + (n * y * y < S * S), S)


def q_up(x):
    return Q(ceil(S * x), S)


def power(g):
    for n in range(1, len(g) + 1):
        yield from combinations(g, n)


def run(n):
    freq = Counter()
    for t in tri(n):
        g = tuple(
            sorted((1 << (i - 3)) | (1 << (j - 3)) for i, j in diags(t) if i >= 3)
        )
        freq.update(power(g))

    @cache
    def span(g):
        if not g:
            return frozenset({0})
        tail = span(g[1:])
        return tail | frozenset(v ^ g[0] for v in tail)

    @cache
    def rate(g):
        v = 0
        for e in g:
            v |= e
        rank = len(span(g)).bit_length() - 1
        k = v.bit_count() + 4 * rank - len(g) - 5
        return sqrt_unit(1 << k)

    @cache
    def future(g):
        if len(g) == 1:
            return Q(1)
        t = sum(rate(h) * future(h) for h in power(g) if len(h) < len(g))
        return max(Q(1), q_up(t / (1 - rate(g))))

    hist = Counter()
    factors = Counter()
    for g, f in freq.items():
        if (1 << n) - 1 not in span(g):
            continue
        d = [sum((e >> i) & 1 for e in g) for i in range(n)]
        bad = sum((1 << i) for i, k in enumerate(d) if not k % 2)
        val = 0
        for h in power(g):
            if bad not in span(h):
                continue
            free = prod(x for i, x in enumerate(d) if all(not (e >> i) & 1 for e in h))
            val += q_up(rate(h) * future(h) * sqrt_unit(free) / len(span(h)))
        sizes = Counter()
        for i in range(n):
            a = min(j for j in range(n) if ((1 << i) ^ (1 << j)) in span(g))
            sizes[a] += 1
        tol = prod(3 * k - 2 for k in sizes.values())
        m = len(g)
        factors[m] += (
            f
            * val
            * 20 ** (n - len(sizes))
            * prod(2 * x if x > 1 else 1 for x in d)
            / tol
        )
        hist[m] += f
    final = {
        k: v * factorial(n) * Q(4, 3) ** n * Q(2, 5) ** k
        for k, v in sorted(factors.items())
    }
    x = sum(final.values())
    cut = 1
    while (4 * 10**6 * x) ** 2 >= 9 * 32**cut:
        cut += 1
    return dict(
        interior=n,
        disks=len(list(tri(n))),
        subgraphs=len(freq),
        supports=dict(sorted(hist.items())),
        ceilings={k: ceil(v) for k, v in final.items()},
        constant=str(x),
        cutoff_for_1e6=cut,
    )


if __name__ == "__main__":
    print(json.dumps([run(n) for n in (2, 4, 6)], indent=2))
