"""Charge enumeration and alternating forms at mass five."""

from fractions import Fraction
from itertools import permutations, product
from math import comb
import json


def rows():
    for l, r, t in product(range(6), range(6), range(2)):
        if l != r and {l, r} != {0, 5}:
            continue
        for D in range(15):
            if 3 * (D - l) != 5 + r + 2 * t:
                continue
            terms = []
            for w in range(D + 1):
                k2 = D + w - (7 * l + 3 * r + 5 * t) // 5
                if k2 % 2:
                    continue
                k = k2 // 2
                h = 5 * k + D - 2 * w
                assert 2 * h - D - w + l + r + t == 10
                assert 5 * (D + w - 2 * k) - 7 * l - 3 * r - 5 * t == 0
                if l == r == 5:
                    assert D - l == 4
                    if w > 4:
                        continue
                    k += 1
                    assert (w, k, h) in [(0, 0, 4), (2, 1, 5), (4, 2, 6)]
                elif w:
                    for b in range(min(D - w, w) + 1):
                        if D - w - b >= 5:
                            assert (D, w, k) == (7, 1, 0)
                            assert (5 - (D - w - b - 5)) * (k + 1) > w - b
                else:
                    assert (D, k) in [(4, 0), (5, 0)]
                terms.append((w, k, h))
            yield (l, r, t, D, terms)


def curvature(m):
    # Ordered translations V_i then Y_i=z_i^2/2 d_(i+1), indices cyclic.
    out = 0
    for sigma in permutations(range(2 * m)):
        x, y = sigma[::2], sigma[1::2]
        if any(i >= m or j != i + m for i, j in zip(x, y)):
            continue
        if any(i != (j + 1) % m for i, j in zip(x, x[1:] + x[:1])):
            continue
        sign = (-1) ** sum(i > j for h, i in enumerate(sigma) for j in sigma[h + 1 :])
        out += sign
    return out


def leading(m):
    # m * integral_0^1 (u*u-u)^(m-1) du
    return str(
        m * sum(Fraction((-1) ** (m - j - 1) * comb(m - 1, j), m + j) for j in range(m))
    )


def symmetrize():
    # The same sign from the two triples squares to one.
    groups = {}
    for i, j, k, l in permutations(range(4)):
        a = tuple(sorted((i, j)))
        b = tuple(sorted((k, l)))
        key = tuple(sorted((a, b)))
        groups[key] = groups.get(key, 0) + (-1) ** ((i > j) + (k > l))
    assert len(groups) == 3 and not any(groups.values())
    return sorted(groups.values())


if __name__ == "__main__":
    table = list(rows())
    values = [(i, curvature(i), leading(i)) for i in (2, 3)]
    assert len(table) == 5 and values == [(2, -2, "-1/3"), (3, -3, "1/10")]
    print(
        json.dumps(
            dict(exterior=table, traces=values, four_forms=symmetrize()), indent=2
        )
    )
