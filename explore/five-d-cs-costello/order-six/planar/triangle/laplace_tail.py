"""Dyadic tail certificate in the six-point Hermite expansion."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, isqrt, prod
from tri import diags, tri
import json

S = 1 << 48


def ceil(n, d):
    return (n + d - 1) // d


def powerset(mask, start=None):
    if start is None:
        start = mask
    while mask:
        yield mask
        mask = (mask - 1) & start


def run(n):
    edges = list(combinations(range(n), 2))
    bits = {e: 1 << i for i, e in enumerate(edges)}
    masks = [sum(bits[a - 3, b - 3] for a, b in diags(T) if a >= 3) for T in tri(n)]
    freq = Counter()
    for g, c in Counter(masks).items():
        for h in powerset(g):
            freq[h] += c
    needed = sorted(freq)
    # Each mask stores its nontrivial components, as vertex masks.
    groups = {}
    rate = {}
    continuation = {}
    rank = {}
    degrees = {}
    for m in needed:
        adj = [0] * n
        for i, (x, y) in enumerate(edges):
            if (m >> i) & 1:
                adj[x] |= 1 << y
                adj[y] |= 1 << x
        d = tuple(a.bit_count() for a in adj)
        degrees[m] = d
        seen = 0
        comps = []
        for x, t in enumerate(adj):
            if not t or (seen >> x) & 1:
                continue
            todo = 1 << x
            block = 0
            while todo:
                u = todo & -todo
                block |= u
                todo = (todo | adj[u.bit_length() - 1]) & ~block
            comps.append(block)
            seen |= block
        groups[m] = tuple(comps)
        v = seen.bit_count()
        rank[m] = v - len(comps)
        w = 5 * v - m.bit_count() - 4 * len(comps)
        if m.bit_count() == 1:
            assert w == 5
            rate[m] = continuation[m] = S
        else:
            assert w >= 8
            p = 1 << (w - 5)
            rate[m] = isqrt((S * S - 1) // p) + 1
            rest = sum(rate[k] * continuation[k] for k in powerset((m - 1) & m, m))
            continuation[m] = max(S, ceil(rest, S - rate[m]))

    hist = Counter()
    weights = Counter()
    for m in needed:
        d = degrees[m]
        if min(d) == 0 or any(b.bit_count() % 2 for b in groups[m]):
            continue
        # The high edges can change parity only in pairs of endpoints.
        wrong = sum((1 << i) for i, x in enumerate(d) if x % 2 == 0)
        acc = 0
        for k in powerset(m):
            f = wrong
            low = (1 << n) - 1
            for block in groups[k]:
                if (block & wrong).bit_count() & 1:
                    break
                f &= ~block
                low ^= block
            else:
                if f:
                    continue
                # Keep the exact degree at vertices touching only low edges.
                scale = prod(x for i, x in enumerate(d) if (low >> i) & 1)
                upper = isqrt((S * S - 1) // scale) + 1
                acc += ceil(rate[k] * continuation[k] * upper, S * S * (1 << rank[k]))
        sizes = tuple(b.bit_count() for b in groups[m])
        factor = prod(1 if x == 1 else 2 * x for x in d)
        hist[m.bit_count()] += freq[m]
        weights[m.bit_count()] += Q(
            acc * freq[m] * factor * 20 ** rank[m], S * prod(3 * u - 2 for u in sizes)
        )

    pref = factorial(n) * Q(4, 3) ** n
    by_size = {m: pref * w * Q(2, 5) ** m for m, w in sorted(weights.items())}
    bound = sum(by_size.values())
    cut = 1
    while (bound * 10**6) ** 2 >= 2 ** (5 * cut) * (1 - Q(1, 2**2)) ** 2:
        cut += 1
    return dict(
        interior=n,
        disks=len(masks),
        subgraphs=len(needed),
        supports=dict(sorted(hist.items())),
        ceilings={m: ceil(b.numerator, b.denominator) for m, b in by_size.items()},
        constant=str(bound),
        cutoff_for_1e6=cut,
    )


if __name__ == "__main__":
    print(json.dumps([run(n) for n in (2, 4, 6)], indent=2))
