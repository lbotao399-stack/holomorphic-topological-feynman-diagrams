"""Exact endpoint pairing in comparison-map.md, ordinary tangent jets."""

import json
from math import factorial as fac, comb
from fractions import Fraction as F
from itertools import combinations, product


def inv(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def derivative(s):
    # prod_j(theta_j - theta'_j), primes ordered before unprimed variables.
    labels = tuple(i if i in s else i + 3 for i in range(3))
    return (-1) ** len(s) * inv(labels), tuple(i for i in range(3) if i not in s)


def raw_theta(mask):
    s = tuple(i for i in range(3) if mask >> i & 1)
    first, t = derivative(s)
    second, u = derivative(t)
    assert u == s
    ans = first * second * inv(t + u)
    assert ans == -inv(s + t)
    return ans


def triangle(i, j):
    # Opposite momenta on the ghosts. Integrate the two triangle
    # transfers independently by expanding (1-u-v)^i (1-u-v)^j.
    d = i + j
    result = 0
    for left in (1, -1):
        m = F()
        for a in range(i + 1):
            for b in range(j + 1):
                term = comb(i, a) * comb(j, b) * (-1) ** (a + b)
                # integral of (u+v)^(a+b)
                m += F(term, a + b + 2)
        result += left**i * (-left) ** j * m
    if d % 2:
        assert result == 0
    else:
        assert result == (-1) ** i * F(2, (d + 1) * (d + 2))
    return result


def det(a):
    # Integral fraction-free elimination.
    b = [row[:] for row in a]
    last = sign = 1
    for j in range(len(b) - 1):
        if b[j][j] == 0:
            k = next(i for i in range(j + 1, len(b)) if b[i][j])
            b[j], b[k] = b[k], b[j]
            sign *= -1
        for i in range(j + 1, len(b)):
            for k in range(j + 1, len(b)):
                num = b[j][j] * b[i][k] - b[i][j] * b[j][k]
                b[i][k], rem = divmod(num, last)
                assert rem == 0
        last = b[j][j]
    return sign * b[-1][-1]


def roots(n):
    # Twice the derivative matrix on the n-1 adjacent Pauli columns.
    h = [2 * i - n + 1 for i in range(n)]
    a = [[h[j] ** p - h[j + 1] ** p for j in range(n - 1)] for p in range(1, n)]
    b = [[x**p for x in h] for p in range(n)]
    assert abs(det(a)) == abs(det(b)) > 0
    return abs(det(a))


def rank_test(n, d):
    # Independent paired coordinate matrix, after deleting the two
    # relative exceptions. Color columns are invertible by roots(n).
    entries = {}
    for s, i, r in product(range(8), range(d + 1), range(n - 1)):
        if (s, i) in ((0, 0), (7, d)):
            continue
        value = raw_theta(s) * triangle(i, d - i) * F(fac(d + 1), 1)
        if value:
            entries[(s, i, r)] = ((7 - s, d - i, r), value)
    for key, (dual, value) in entries.items():
        assert entries[dual] == (key, value)
    rank = len(entries)
    assert rank == (8 * d + 6) * (n - 1)
    return rank


def gram(m):
    # After multiplying out the jet factorials on indices 2,4,...,2m.
    # Test strict positivity of every successive Schur pivot.
    a = [
        [F(fac(2 * i + 2 * j), 2 * i + 2 * j + 2) for i in range(1, m + 1)]
        for j in range(1, m + 1)
    ]
    for j in range(m):
        assert a[j][j] > 0
        for i, k in product(range(j + 1, m), repeat=2):
            a[i][k] -= a[i][j] * a[j][k] / a[j][j]
    return str(a[-1][-1])


def main():
    raw = [raw_theta(i) for i in range(8)]
    for d in range(33):
        for i in range(d + 1):
            triangle(i, d - i)
    print(
        json.dumps(
            {
                "raw_odd_signs": raw,
                "derivative_transfer_checks": sum(range(1, 34)),
                "doubled_adjacent_color_determinants": [
                    str(roots(n)) for n in range(2, 13)
                ],
                "ring_pair_ranks_N_2_to_7_D_4_to_16_even": [
                    [rank_test(n, d) for d in range(4, 17, 2)] for n in range(2, 8)
                ],
                "positive_even_tail_pivots": 24,
                "last_even_tail_pivot": gram(24),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
