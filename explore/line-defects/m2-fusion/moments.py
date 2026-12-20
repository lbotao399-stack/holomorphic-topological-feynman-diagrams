"""Exact independent moment checks for polynomial tests on the M2 lines."""

from fractions import Fraction as F
from functools import cache
from math import comb


@cache
def triangle(i, j, k, l):
    # a^i (1-a)^j b^k (1-b)^l, 0 < a < b < 1.
    return sum(
        F((-1) ** (m + n) * comb(j, m) * comb(l, n), (i + 1 + m) * (i + k + 2 + m + n))
        for m in range(j + 1)
        for n in range(l + 1)
    )


def check_ghosts(bound):
    checked = 0
    for m in range(bound + 1):
        for n in range(1, bound - m + 1):
            deg = m + n - 1
            for i in range(deg + 1):
                # Vertex U has z*w^m, V has w^n. Compare the two placements
                # of the nonconstant derivative with both divided differences.
                for flip in (False, True):
                    direct = F()
                    for k in range(m + 1):
                        l = i - k
                        if not 0 <= l < n:
                            continue
                        data = (m - k, k, n - 1 - l, l)
                        if flip:
                            data = data[2:] + data[:2]
                        direct += n * comb(m, k) * comb(n - 1, l) * triangle(*data)
                    # Division by p-r. Accumulate numerator powers above i.
                    whole = F(deg + 1 - i, deg + 2)
                    if flip:
                        want = F(min(m + 1, deg + 1 - i), m + 1) - whole
                    else:
                        want = whole - F(max(0, m - i), m + 1)
                    assert direct == want and direct > 0, (m, n, i, flip, direct, want)
                    checked += 1
    print("ghost triangle coefficients, both assignments", checked)


@cache
def weighted(degree, i):
    # Integral of theta times [p^i r^(degree-i)] (r+theta*(p-r))^degree.
    return comb(degree, i) * sum(
        F((-1) ** m * comb(degree - i, m), i + 2 + m) for m in range(degree - i + 1)
    )


def check_fusion(bound):
    checked = 0
    for d in range(bound + 1):
        # h=w^d. In each case extract p^i r^(n-i) q^(d-2-n).
        for n in range(bound + 1):
            for i in range(n + 1):
                raw = F()
                # Triangular moment of the output mean to the power d.
                for j in range(min(d, n - i) + 1):
                    for k in range(min(d - j, n - j) + 1):
                        raw -= 2 * (n - j - k + 1) * weighted(n - j, i)
                raw /= (d + 1) * (d + 2)
                # Independent commutator (2) of profiles.md.
                want = -F((i + 1) * min(d + 2, n + 1 - i), (d + 1) * (d + 2))
                if n >= d:
                    want += F(n - d + 1, d + 1) * (
                        F(min(d + 2, n + 1 - i), d + 2) - F(n + 1 - i, n + 2)
                    )
                assert raw == want and raw < 0, (d, n, i, raw, want)
                checked += 1
    print("exterior w powers on z^2, bilateral Laurent coefficients", checked)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_ghosts(18)
    check_fusion(24)
