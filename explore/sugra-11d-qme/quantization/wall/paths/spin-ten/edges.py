"""Bounds on the two ends of the symbol complex, and the odd replacement."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

words = run_path(str(Path(__file__).with_name("first.py")))["words"]


@cache
def paths(e, start=0):
    if e == 0:
        return {((), 0, 0, 0)}
    return {
        (
            (k,) + ks,
            t + (i == 0) + (j == 0),
            i1 + (i == 1) + (j == 1),
            i2 + (i == 2) + (j == 2),
        )
        for index, (k, i, j) in enumerate(words[start:], start)
        if k <= e + 1
        for ks, t, i1, i2 in paths(e + 1 - k, index)
    }


def allowed(N, cols, known, strips):
    unknown = 5 * N - sum(cols) - sum(known)
    if max(known, default=0) > N or unknown < 0 or unknown > strips * N:
        return False
    for z in range(strips + 1):
        for drop in range(len(known) + 1):
            rows = 5 - strips + z - drop
            if rows <= 0:
                continue
            if (
                sum(min(rows, k) for k in cols)
                + sum(sorted(known, reverse=True)[drop:])
                + min(unknown, z * N)
                < rows * N
            ):
                return False
    return True


def artificial():
    rows = Counter()
    for h in range(6):
        N = 10 + h
        for i in (0, 1):
            for m in range(-8, 0):
                for s in range(5):
                    for r in range(3):
                        for ks, tau, i1, i2 in paths(7 + m - h - 2 * s - 4 * r + i):
                            n = (32 - 2 * m + tau - i1 - i2) // 2
                            for a in range(6):
                                for b in range(6):
                                    c = n - a - b
                                    v = 16 - 2 * m - i2 - b - 2 * c
                                    if not 0 <= c <= 5 or v < 0:
                                        continue
                                    for u in range(N + 1):
                                        t = u + v + tau - 1
                                        if t < 0 or (i == 1 and 2 * m + 1 + t > 0):
                                            continue
                                        assert 2 * a + b + u + i1 == 17 + t
                                        cols = (
                                            ks + (a, b, c) + (2,) * s + (4,) * (h + r)
                                        )
                                        if not allowed(N, cols, (u, v), 1 + h + s + r):
                                            continue
                                        # Count current momenta and the spin momentum as extra strips.
                                        width = (
                                            len(ks)
                                            + sum(x > 0 for x in (a, b, c))
                                            + s
                                            + r
                                        )
                                        tests = []
                                        for x, y in ((u, v), (u, 0), (0, v), (0, 0)):
                                            base = width + x + y
                                            free = h + s + r + 1 + (x != u) + (y != v)
                                            if free <= 5 and base <= 7:
                                                tests.append(0)
                                            elif free <= 5 and base == 8 and h >= 3:
                                                tests.append(1)
                                            elif free == 6 and base <= 7 and h >= 3:
                                                tests.append(2)
                                        assert h >= 2 and tests, (
                                            h,
                                            m,
                                            i,
                                            ks,
                                            a,
                                            b,
                                            c,
                                            u,
                                            v,
                                            s,
                                            r,
                                        )
                                        if h == 2:
                                            assert not allowed(
                                                N, cols, (u, v, 2, 2), 1 + s + r
                                            )
                                        rows[h, m, i, min(tests)] += 1
    for k, v in sorted(rows.items()):
        print("artificial", k, v)


def high():
    for h in range(6):
        for m in range(9, 12):
            for x in range(6):
                for c in range(2):
                    b = m - x - c
                    for s in range(4):
                        for r in range(2):
                            if 23 - h != x + 3 * b + 5 * c + 2 * s + 4 * r:
                                continue
                            width = (x > 0) + b + c + s + r
                            free = h + 1 + s + r
                            if width < 10 and free < 5:
                                continue
                            print("high", h, m, x, b, c, s, r)
                            assert h >= 2 and (
                                free == 5
                                and width <= 7
                                or free == 6
                                and width <= 7
                                and h >= 3
                            )
                            if h == 2:
                                assert 4 + 2 * (width - s - r) + s + 3 * r < 20


def odd():
    for m in (6, 7):
        t = 15 - 2 * m
        for h in range(6):
            N = 10 + h
            for s in range(4):
                for r in range(2):
                    for ks, tau, i1, i2 in paths(6 + m - h - 2 * s - 4 * r):
                        if tau or i2:
                            continue
                        a = (17 + t - i1) // 2
                        if not 0 <= a <= 5:
                            continue
                        for j in range(1, N - t):
                            if not (m - j) % 2 or m - j > 5:
                                continue
                            if not allowed(
                                N,
                                ks + (a,) + (2,) * s + (4,) * (r + h),
                                (t + 1 + j,),
                                s + r + h,
                            ):
                                continue
                            print("odd", m, h, s, r, j)
                            assert m == 7 and a == 5 and ks == (3,) * 4 and r == 0
                            assert (h, s) in ((3, 1), (5, 0))


if __name__ == "__main__":
    assert __debug__
    artificial()
    high()
    odd()
