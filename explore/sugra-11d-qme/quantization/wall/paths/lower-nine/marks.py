"""Exhaust the low two-spinor terms and mark weights in determinant nine."""

from collections import Counter
from itertools import combinations, product


def method(h, b, c, s, r):
    if b == 1 and not c:
        return "coupled"
    if c and not b and h == 3:
        return "quintuple"
    if h == 1 and not r and s:
        return "scaling"
    if s + r + h <= 5 and b + c + s + r + 2 < 9:
        return "width"
    if h == 1 and r == 1 and s:
        assert 46 - 2 * s - 4 - 3 * b - 5 * c - 2 - 10 > b + c + 4
        return "spectator"
    if h == 1 and (b, c, s, r) == (0, 1, 3, 2):
        return "five rows"
    if h == 3 and (b, c, s, r) == (3, 0, 2, 1):
        return "relative"
    if h == 3 and (b, c, s, r) in {(3, 0, 4, 0), (2, 1, 3, 0)}:
        return "poles"
    raise ValueError((h, b, c, s, r))


def poles(b, c, s):
    cases = Counter()
    degrees = Counter()
    for triples in combinations(combinations(range(5), 3), b):
        marks = triples + (tuple(range(5)),) * c
        f = Counter(i for mark in marks for i in mark)
        if f[0] < f[1]:
            continue
        a = f[2] + f[3] + f[4]
        w = 5 * f[1] - f[2] + f[3] + 3 * f[4]
        for n in range(18 - s - f[0]):
            k = 3 * n - a
            if k < 0:
                continue
            for R in range(18 - s - f[0] - n):
                first = 17 - s - n - R - f[0]
                second = 17 - s - n - R - f[1]
                A = first + second
                M = 11 + 2 * n - a - R
                assert 3 * (M + R) - 2 * (k + 3) + a == 27
                assert A - 2 * M + 2 * (k + 3) + f[0] + f[1] == 18 - 2 * s
                for ell in range(A + R + 1):
                    L = 9 + k + w + 3 * R - 4 * ell - second - (72 - 5 * s)
                    powers = [
                        (i, j)
                        for i in range(1 + L // 4)
                        for j in range(1 + L // 6)
                        if 4 * i + 6 * j == L
                    ]
                    if not powers:
                        continue
                    assert len(powers) == 1 and L in (0, 4, 6)
                    degrees[L] += 1
                    if R > ell:
                        continue
                    d = A + 2 * R + 1
                    assert n - b - c >= 2 * d
                    cases[n, R, A, d, n - b - c - 2 * d] += 1
    print("b c s", b, c, s, "companion", sorted(degrees.items()))
    print("n R A maximum_power minimum_slack count")
    for key in sorted(cases):
        print(*key, cases[key])


if __name__ == "__main__":
    assert __debug__
    print("h b c s r test")
    for h, b, c, s, r in product(range(5), range(7), range(2), range(10), range(5)):
        if h + 2 + 3 * b + 5 * c + 2 * s + 4 * r == 22 and (b + c) % 2:
            print(h, b, c, s, r, method(h, b, c, s, r))
    poles(3, 0, 4)
    poles(2, 1, 3)
