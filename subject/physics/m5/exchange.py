"""First appearances, exchange powers and transposition from the Miura roots."""

import sys
from collections import Counter
from fractions import Fraction
from math import factorial, gcd, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fusion


def shapes(r):
    v = fusion.sheets(r)
    return tuple(x for x in v if x > 0), tuple(-x for x in reversed(v) if x < 0)


def transpose(rows):
    return tuple(sum(l > j for l in rows) for j in range(max(rows, default=0)))


def tableaux(rows):
    hooks = prod(
        l - j + h - i - 1
        for i, l in enumerate(rows)
        for j, h in enumerate(transpose(rows)[:l])
    )
    return factorial(sum(rows)) // hooks


def theta_pair(N, M):
    t = Fraction(N, N + M)
    h = N * t - N + 1
    assert N * (1 - t) > 1
    out = {}

    def record(left, right, exponent, copies=1):
        v = left + (0,) * (N - len(left) - len(right)) + tuple(-i for i in right[::-1])
        r = fusion.partial(v)
        assert fusion.h(M, r) - 2 * h == exponent and r not in out
        out[r] = copies

    record((), (), -2 * h)
    record((1,), (1,), -h, 1 + (min(N, M) > 2))
    if M >= 4:
        record((2,), (2,), 2 * t)
    if min(N, M) > 2:
        record((2,), (1, 1), 1)
        record((1, 1), (2,), 1)
    if N >= 4:
        record((1, 1), (1, 1), 2 * (1 - t))
    assert out == fusion.adjoint(M, (1,) * (N - 1))
    return sum(out.values())


def check(N, M):
    partners = fusion.labels(N, M)
    start = (0,) * (N - 1)
    frontier = Counter({start: 1})
    seen = set()
    depth = 0
    t = Fraction(N, N + M)
    total = 0
    while frontier:
        next_layer = Counter()
        seen.update(frontier)
        for r, n in frontier.items():
            P, Q = shapes(r)
            assert depth == max(r) == sum(P) == sum(Q)
            assert n == tableaux(P) * tableaux(Q)
            assert shapes(partners[r]) == (transpose(P), transpose(Q))
            weight = depth * (N * t - N + 1) + sum(
                t * j + (1 - t) * i
                for part in (P, Q)
                for i, l in enumerate(part)
                for j in range(l)
            )
            assert weight == fusion.h(M, r) == fusion.h(N, partners[r])
            for target, a in fusion.adjoint(M, r).items():
                if target not in seen:
                    assert a == 1
                    next_layer[target] += a * n
        total += sum(frontier.values())
        frontier = next_layer
        depth += 1
    assert seen == partners.keys()
    return len(seen), total, depth - 1


def main():
    totals = Counter()
    for N in range(2, 13):
        for M in range(2, 15 - N):
            if gcd(N, M) > 1:
                continue
            totals["rank pairs"] += 1
            totals["exchanges"] += theta_pair(N, M)
            count, histories, depth = check(N, M)
            totals["sectors"] += count
            totals["shortest trees"] += histories
            if (N, M) in ((2, 3), (3, 4), (4, 5), (5, 7), (5, 9)):
                print(
                    "ranks",
                    N,
                    M,
                    "sectors",
                    count,
                    "total first multiplicities",
                    histories,
                    "max steps",
                    depth,
                )
    print("N+M through 14", sorted(totals.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
