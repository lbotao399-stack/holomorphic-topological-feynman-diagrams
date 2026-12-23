"""Formal transverse slices and first toric coefficients at cyclic resonances."""

import sys
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add, linear
from resonances import dimensions, split_table, support, terms


def partitions(n):
    count = [1] + [0] * n
    for i in range(1, n + 1):
        for j in range(i, n + 1):
            count[j] += count[j - i]
    return count


def slice_test():
    cap = 36
    total = 0
    for n in range(2, cap + 3):
        modes = {
            (i, w + 2 - i)
            for w in range(1, 2 * cap + 1)
            for i in range(w + 3)
            if (2 * i - w - 2) % n == 0
        }
        hit = {
            (i + n - 1, j - 1) for i, j in modes if j > 0 and i + j + n - 4 <= 2 * cap
        }
        assert hit <= modes
        rest = modes - hit
        if n == 2:
            assert rest == {(0, 2 * j + 2) for j in range(1, cap + 1)}
            continue
        rest.remove((n, 0))
        seen = []
        for i, j in rest:
            assert 0 <= i <= n - 2 and i <= j
            a = (j - i) // n
            r = i - 1 + a * (n - 1)
            assert 2 * r == i + j - 2 + a * (n - 2)
            if r <= cap:
                seen.append(r)
        assert sorted(seen) == list(range(1, cap + 1))
        total += len(hit)
    print("Cyclic transverse sections through N", cap + 2, "bracket images", total)
    p = partitions(12)
    for r in range(1, 10):
        for n in range(2, r + 3):
            dims, toric, ranks = dimensions(n, r, 2)
            assert toric[1] == sum(dims[1].values()) - ranks[1] == p[r]
    print("Dimensions in exterior degree one, R=1 through 12", p[1:])


def scalar(j):
    return j * (j + 1) * (j + 2)


def shifts():
    def c(x):
        return x**3 - x

    count = 0
    for d in range(1, 8):
        for p in range(1, 9):
            for r in range((p + 1) * d + 1, (p + 1) * d + 6):
                a = d - Q(r, 2)
                b = Q(d, 2)

                def poly(x, a=a, b=b, p=p):
                    return c(x + a) * (x + b) ** (2 * p - 2) - c(x - a) * (x - b) ** (
                        2 * p - 2
                    )

                for j in range(1, 6):
                    x = j + 1 + Q(r, 2)
                    assert poly(x) == poly(-x)
                    assert poly(x) == scalar(j + d) * (x + b) ** (2 * p - 2) - scalar(
                        j + r - d
                    ) * (x - b) ** (2 * p - 2)
                top = sum(
                    (-1) ** i * comb(2 * p, i) * poly(i) for i in range(2 * p + 1)
                )
                for i in range(1, 2 * p + 1):
                    top /= i
                assert top == (2 * p + 4) * d - 3 * r < 0
                count += 1
    print("Shift commutators, even degrees and leading coefficients", count)


def leading(n, r, h, m):
    # Homogeneous degree m counts both nonlinear letters and the parameter.
    # Test gamma=H P of exterior degree h+1, with zero shorter toric terms.
    modes, weights, charges, occupied = support(n, r)
    blocks = split_table(modes)
    rows = {}
    for diagonal in (False, True):
        count = 0
        old = len(rows)
        for w in occupied:
            length = sum(w)
            if length > m or (diagonal and length < m):
                continue
            indices = [i for i, k in enumerate(w) if k]
            if len(indices) < h + 1:
                continue
            if all(not charges[i] for i in indices) != diagonal:
                continue
            bracket = terms(w, indices, h + 1, weights, blocks)
            parameter = linear(w, indices, h + 1, weights, modes, 0)
            for col, (_, extra) in zip(bracket, parameter, strict=True):
                data = Counter(col)
                data.update(extra)
                add(rows, data, 1009)
                count += 1
    # This is a finite-field check on the combined matrix.
    return count, count + old - len(rows)


def finite():
    for n in (3, 4, 5):
        counts = [0, 0, 0]
        for r in range(1, 6):
            for h in range(3):
                for m in range(h + 1, r + 1):
                    if m + comb(h + 1, 2) > r:
                        continue
                    t, u = leading(n, r, h, m)
                    counts[0] += t
                    d = n - 3
                    limit = d * (m + comb(h + 1, 2)) + h * (h + 3) // 2
                    if d == 0 or r > limit or (h == 1 and r > 1 + 2 * d * (m - 1)):
                        counts[1] += t
                        counts[2] += u
                        assert u == 0
        print("N", n, "through R=5, toric / excluded / surviving mod 1009", *counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    slice_test()
    shifts()
    finite()
