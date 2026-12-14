"""Split one variable at a time before the finite-part reduction."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import groupby
from math import comb, lcm
from plane import choose, split


def right(a, b, r):
    # Ordinary z-parts and diagonal Taylor coefficients.
    power = a + b
    for t in range(r if power < 0 else min(r, power + 1)):
        yield 0, 0, power - t, r - t, choose(power, t)
    for t in range(-power):
        yield (power + t if not b else 0), (power + t if b else 0), -r - t, 0, (
            -1
        ) ** r * comb(r - 1 + t, t)
    for t in range(power - r + 1):
        yield (power - r - t if not b else 0), (power - r - t if b else 0), t, 0, comb(
            r - 1 + t, t
        )


def prepare(batch):
    block = [(*r[:5], Q(r[-1])) for r in batch]
    den = lcm(*(u.denominator for *_, u in block))
    primary = defaultdict(int)
    for i, j, k, l, r, v in block:
        c = v.numerator * (den // v.denominator)
        if r <= 0:
            for t in range(1 - r):
                for a, b, h in split(i - r - t, j):
                    primary[a, b, k + t, l, 0] += c * (-1) ** t * comb(-r, t) * h
        else:
            for a, b, h in split(i, j):
                primary[a, b, k, l, r] += c * h
    secondary = defaultdict(int)
    for (a, b, k, l, r), c in primary.items():
        if not c:
            continue
        if not r:
            secondary[a, b, k, l, r] += c
        else:
            for i, j, t, s, w in right(a, b, r):
                secondary[i, j, k + (t if not b else 0), l + (t if b else 0), s] += (
                    w * c
                )
    result = defaultdict(int)
    for (i, j, k, l, r), c in secondary.items():
        if c:
            for u, v, w in split(k, l):
                result[i, j, u, v, r] += c * w
    return den, result


def reduced(rows):
    for key, rs in groupby(rows, lambda r: tuple(r[5:9])):
        den, group = prepare(rs)
        for slot, c in group.items():
            if c:
                yield (*slot, *key, Q(c, den))


def check():
    from plane import divisions

    # Small batches retaining every combination of the two polynomial ends,
    # two finite poles and three possible diagonal reductions.
    count = 0
    for j in range(-3, 4):
        for l in range(-3, 4):
            for r in range(-2, 6):
                packet = []
                reference = defaultdict(int)
                for i in range(-2, 5):
                    for k in range(-3, 4):
                        c = Q(1 + i * k, 2 + i * i + k * k)
                        packet.append([i, j, k, l, r, 0, 0, 0, "", str(c)])
                        for key, v in divisions(i, j, k, l, r):
                            reference[key] += v * c
                        count += 1
                expected = {key: v for key, v in reference.items() if v}
                assert {row[:5]: row[-1] for row in reduced(packet)} == expected
                divisions.cache_clear()
    return count


if __name__ == "__main__":
    print(check())
