"""Check each admissible spectator identity as a formal triangle polynomial."""

from collections import Counter
from functools import cache
from itertools import product
import json

from terminal import A, B, D, ep, pure, zero
from blocks import check


@cache
def common(charges):
    """Clear A^7 B^7 D^6 with anchors j=0, i=1, m=z, l at infinity."""
    check(sum(charges) == 16 and max(charges) <= 7, charges)
    if min(charges) > 0:
        p, a, b, d = ep.star.star(8, *charges[:3])
        return p * A ** (7 - a) * B ** (7 - b) * D ** (6 - d)
    return sum(c * A ** (7 - a) * B ** (7 - b) for _, a, b, c in pure(charges)) * D**6


def main():
    counts = Counter()
    for j, i, m in product(range(-5, 8), range(-5, 7), range(-5, 7)):
        l = 16 - j - i - m
        if l >= 8:
            continue
        t = (j, i, m, l)
        result = (l - j) * common(t)
        if i:
            result += i * (common((j, i + 1, m, l - 1)) - common((j - 1, i + 1, m, l)))
        if m:
            result += m * (
                A * common((j, i, m + 1, l - 1)) - common((j - 1, i, m + 1, l))
            )
        check(result == zero, t)
        counts[min(t)] += 1
    return dict(
        identities=sum(counts.values()),
        by_minimum=dict(sorted(counts.items())),
        triangles=common.cache_info().currsize,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
