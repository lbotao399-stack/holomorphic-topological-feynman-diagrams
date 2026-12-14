"""Exact deterministic determinant bounds on binary edge multiplicities."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import factorial, prod
import json

from flint import fmpq, fmpz_mat
from tri import tri, diags


@cache
def parity_lists(edges, bad):
    """Enumerate the subsets with the specified odd-degree vertices."""
    if not edges:
        return [()] if bad == 0 else []
    i, j = e = edges[0]
    tail = edges[1:]
    return parity_lists(tail, bad) + [
        (e, *r) for r in parity_lists(tail, bad ^ ((1 << i) | (1 << j)))
    ]


def ceiling(x):
    return int(-((-x.numerator) // x.denominator))


def run(h):
    parity_lists.cache_clear()
    freq = Counter()
    for t in tri(h):
        edges = tuple((a - 3, b - 3) for a, b in diags(t) if a >= 3)
        for n in range(h // 2, len(edges) + 1):
            freq.update(combinations(edges, n))
    count = Counter()
    record = Counter()
    terms = 0
    for edges, disks in freq.items():
        s = [sum(i in e for e in edges) for i in range(h)]
        if not min(s):
            continue
        factor = prod(1 if x == 1 else 2 * x for x in s)
        for odd in parity_lists(edges, (1 << h) - 1):
            o = len(odd)
            m = len(edges)
            terms += 1
            count[o] += disks
            L = [[0] * h for _ in range(h)]
            for i, j in edges:
                weight = 1 if (i, j) in odd else 2
                L[i][j] = L[j][i] = -weight
                L[i][i] += weight
                L[j][j] += weight
            den = prod(L[i][i] for i in range(h))
            H = fmpz_mat(L)
            for _ in range(2):
                for i in range(h):
                    H[i, i] += 2
                den *= int(H.det())
            record[o, den] += factor * disks * 2 ** (m - o)
    numerators = Counter()
    for (o, den), weight in record.items():
        numerators[o] += fmpq(weight * 8**h * factorial(h), den)
    total = sum(
        fmpq(200000, 314159) ** (h - o) * x if o <= h else fmpq(355, 226) ** (o - h) * x
        for o, x in numerators.items()
    )
    return dict(
        interior=h,
        distinct_terms=terms,
        terms_with_disk_repetition_by_odd_edges=dict(sorted(count.items())),
        coefficient_ceilings_1e12={
            o: ceiling(x * 10**12) for o, x in sorted(numerators.items())
        },
        upper_ceil_1e12=ceiling(total * 10**12),
    )


if __name__ == "__main__":
    print(json.dumps([run(h) for h in (2, 4, 6)], indent=2))
