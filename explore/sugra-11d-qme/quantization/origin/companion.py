"""Checks for the nonlinear normal-form restriction at the two lowest orders."""

import re
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd
from pathlib import Path


def sign(indices):
    if len(set(indices)) != len(indices):
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(indices) for y in indices[i + 1 :])


def mixed_form():
    # A=i_Y nu_3 and the mixed term dK wedge gamma with basis values.
    count = 0
    for i, j, k in product(range(3), range(3), (3, 4)):
        normal = [x for x in range(3) if x != i]
        vector_axis = 7 - k
        actual = (-1) ** i * sign([vector_axis, *normal, k, j])
        assert actual == int(i == j) * (1 if k == 4 else -1)
        count += 1
    print("mixed wedge tests", count)
    count = area = 0
    for a, b, c, d in product(range(8), repeat=4):
        n, m = a + b, c + d
        if not n or not m:
            continue
        bracket = b * c - a * d
        # Twice K acts on a homogeneous Hamiltonian by 2 minus its degree.
        # The constant term of DH is zero.
        dh = -bracket if n + m > 2 else 0
        dk = (4 - n - m) * dh
        xk = (2 - m + 2 - n) * bracket
        assert dk + xk == (2 * bracket if n + m == 2 else 0)
        count += 1
        area += bool(dk + xk)
    print("planar pairs", count, "nonzero area", area)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def resonances(r):
    lines = set()
    for n in range(3, r + 3):
        for l in range(1, n):
            if gcd(n, l) != 1:
                continue
            lam = n - l, -n, l
            alpha = -1, l - 1, n - 1
            beta = tuple(r - a for a in alpha)
            u = 1 - F(r + 2, n), 0, F(r + 2, n)
            assert len(set(lam)) == 3 and all(lam) and sum(lam) == 0
            assert dot(lam, alpha) == dot(lam, beta) == 0
            assert min(sum(alpha), sum(beta)) >= 1
            assert beta[0] >= 0 and beta[1] >= 0 and beta[2] >= -1
            if beta[2] == -1:
                assert u == (0, 0, 1)
            assert sum(u) == 1 and dot(beta, u) == -1
            v = 1, 0, 0
            direction = tuple(ui - vi for ui, vi in zip(u, v))
            bracket = tuple(
                dot(v, beta) * ui - dot(u, alpha) * vi for ui, vi in zip(u, v)
            )
            assert bracket == tuple((r + 1) * w for w in direction)
            assert dot(alpha, direction) == r + 2
            lines.update(permutations(lam))

            # Eigenvectors and the variation of b at fixed c.
            b = sum(x * x for x in lam) // 2
            c = -lam[0] * lam[1] * lam[2]
            for x in lam:
                assert -F(c, x) + b == x * x
            delta = tuple(F(x, 3 * x * x - b) for x in lam)
            assert sum(delta) == 0 and dot(lam, delta) == 1
            assert sum(dx / x for dx, x in zip(delta, lam)) == 0
    expected = 3 * sum(gcd(n, l) == 1 for n in range(3, r + 3) for l in range(1, n))
    assert len(lines) == expected
    return expected


def relative(prime):
    root = Path(__file__).resolve().parents[2] / "further-twist" / "coherence"
    log = root / "translations" / f"ranks{prime}.log"
    tests = re.findall(
        r"cap 2 weight (\d+) degree (\d+) dimensions (\d+) \d+ rank (\d+)",
        log.read_text(),
    )
    result = {}
    for w in (18, 20, 22, 24):
        data = {int(n): (int(d), int(r)) for t, n, d, r in tests if int(t) == w}
        assert sorted(data) == list(range(min(data), max(data) + 1))
        residual = {n: d - r - data.get(n + 1, (0, 0))[1] for n, (d, r) in data.items()}
        result[w] = {n: v for n, v in residual.items() if v}
        assert result[w] == ({9: 1} if w == 22 else {})
    print("relative upper bounds from", prime, result)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    mixed_form()
    lines = {r: resonances(r) for r in range(1, 16)}
    print("primitive zero lines by largest index", *lines.values())
    groups = relative(251)
    assert groups == relative(239)
    for t in (11, 13):
        candidates = []
        for total in range(1, (t + 3) // 2 + 1):
            for length in range(1, total + 1):
                for r in range(1, total + 1):
                    if not r + length - 1 <= total <= length * r:
                        continue
                    weight = t - 2 * total + 3 - 2 * length
                    if weight < lines[r]:
                        continue
                    candidates.append((total, length, r, weight))
                    for a, offset in product((0, 3, 5, 8), (0, 3)):
                        n = 6 + 2 * total - a - offset
                        assert n not in groups[2 * (t - total)]
        print("T", t, "(R, length, largest index, degree)", candidates)
        assert [p[0] for p in candidates] == [1, 2]
        print("planar tests left", 0)


if __name__ == "__main__":
    main()
