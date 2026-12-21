"""Finite branches for the action and residual at every order k>=3."""

from itertools import combinations_with_replacement, product


def possible(d, u, a, drop):
    # In the non-exceptional branch i=1. The selected second index is j.
    j = a - drop + 2
    if not 2 <= j <= 5 or u < drop:
        return []
    ks = [z for z in range(2, 6) if z != j]
    solutions = []
    for x in combinations_with_replacement(range(u - drop + 1), 3):
        row = (0, *reversed(x), 0, 0)
        if row[1] + row[j] != u - drop:
            continue
        if all(row[k] + h + 2 - k - row[h] == d - u for h, k in enumerate(ks, start=1)):
            solutions.append(row[1:4])
    return solutions


def branches():
    print("D u a trace drop | partitions at i=1 | minimum size")
    count = 0
    for d in range(4):
        for u in range(3 * d // 2 + 1):
            a = 3 * d - 2 * u
            if a > 6:
                continue
            for drop in (0, 1):
                for partition in possible(d, u, a, drop):
                    lower = 3 + d + 1 - drop
                    assert sum(partition) < lower
                    count += 1
                    print(d, u, a, drop, partition, lower)
    assert count == 12


def degrees():
    # T=3 minimizes r and the required normal size in every branch.
    for delta, s in product((6, 7), (0, 1)):
        for n, j in product(range(7), range(3)):
            d = delta - 1 - s - n - j
            if d < 0:
                continue
            for u in range(3 * d // 2 + 1):
                a = 3 * d - 2 * u
                if a > 6:
                    continue
                r = 6 + d - u - j
                assert r > 1
                if n == 2 and j == 0:
                    assert u + min(a, 6 - a) < r + 4
                if n >= 3 and j == 0:
                    assert d <= 3
                    if a == 6 and u == 0:
                        assert d == 2
                        print(
                            "m-T", delta, "shift", s, "planar", n, "normal-T", delta - n
                        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    branches()
    degrees()
