"""Exact checks of the low polynomial spaces and the three high constraints."""

import runpy
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd, prod
from pathlib import Path

from flint import fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent


def monomials(r, marked, weight):
    # b_i, y_i and marked quadratic labels in increasing order.
    for b in combinations(range(4), r):
        for y in combinations_with_replacement(range(3), 8 - r - marked):
            for m in combinations(range(3), marked):
                if 16 + r - 2 * sum(b + y + m) == weight:
                    yield b, y, m


def move(word, i, j):
    return word[:i] + (j,) + word[i + 1 :]


def operators(mon, ntest):
    b, y, m = mon
    for d in range(ntest):
        for i, j in enumerate(y):
            if j + d in b:
                continue
            sign = (-1) ** sum(x < j + d for x in b)
            t = tuple(sorted(b + (j + d,))), y[:i] + y[i + 1 :], m
            yield (d, t), sign
    # Raising x_0 d/dx_1 acts on the three kinds of factors.
    for s, labels in enumerate(mon):
        for i, j in enumerate(labels):
            if j and (s == 1 or j - 1 not in labels):
                t = tuple(sorted(move(labels, i, j - 1)))
                yield (2, move(mon, s, t)), j


def kernel(r, marked, weight, ntest):
    basis = list(monomials(r, marked, weight))
    cols = []
    for t in basis:
        col = Counter()
        for u, a in operators(t, ntest):
            col[u] += a
        cols.append(col)
    rows = sorted(set().union(*cols))
    A = fmpz_mat([[c[t] for c in cols] for t in rows])
    B, nullity = A.nullspace()
    print(
        "r marked weight columns rank nullity",
        r,
        marked,
        weight,
        len(cols),
        A.rank(),
        nullity,
    )
    if not nullity:
        return {}
    assert nullity == 1
    nums = [int(B[i, 0]) for i in range(len(cols))]
    scale = gcd(*nums)
    if next(x for x in nums if x) < 0:
        scale = -scale
    return {key: c // scale for key, c in zip(basis, nums) if c}


def value(K, low):
    # Polarize with the full signed sum on the three cubics and
    # full unsigned sum on the five quadratics.
    def powers(x, d):
        return [x[0] ** (d - j) * x[1] ** j for j in range(d + 1)]

    b = [powers(x, 3) for x in low[:3]]
    y = [powers(x, 2) for x in low[3:]]
    total = 0
    for (i, j, m), c in K.items():
        assert not m
        a = fmpz_mat([[row[t] for t in i] for row in b]).det()
        s = sum(prod(row[t] for row, t in zip(y, p)) for p in permutations(j))
        total += int(a) * s * c
    return total


def low_checks():
    # K and the excluded V_1, followed by M((1,0)).
    K = kernel(3, 0, 3, 2)
    assert K and not kernel(3, 0, 1, 2) and not kernel(1, 2, 1, 1)
    print("primitive K at v=(1,0)")
    for (b, y, _), n in K.items():
        print(*b, " ", *y, " ", n)
    low = [(1, 0), (0, 2), (1, 1), (1, 0), (0, 1), (1, 0), (0, 1), (-4, -5)]
    assert all(sum(col) == 0 for col in zip(*low))
    inserted = sum(value(K, [low[i]] + low[:i] + low[i + 1 :]) for i in range(2, 8))
    print("balanced list", low)
    print("K and IK", value(K, low), inserted)
    assert inserted
    shifted = low[:-1] + [(-5, -5)]
    # At v=(1,t), K is K at v=(1,0) evaluated at (x_0+t*x_1, x_1).
    # The coefficient of t^2 is -3 times the polarization on e_0,e_1,-e_1.
    a, b, c = [value(K, [(x + t * y, y) for x, y in shifted]) for t in (-1, 0, 1)]
    assert (2 * b - a - c) % 6 == 0 and 2 * b - a - c
    print("shifted polarized K", (2 * b - a - c) // 6)


def sextics(z, i):
    x, y, w = (t - z[i] for j, t in enumerate(z) if i != j)
    a, b, c = x + y + w, x * y + y * w + w * x, x * y * w
    values = [a**4 * b, a**2 * b**2, b**3, a**3 * c, a * b * c]
    return [q - scale * c**2 for q, scale in zip(values, (243, 81, 27, 27, 9))]


def high_checks():
    rows = []
    for z, power in [((0, 0, 1, 1), 0), ((0, 0, 1, 2), 0), ((0, 0, 1, 2), 1)]:
        B = fmpz_mat([sextics(z, i) for i in range(4)])
        rows.extend((fmpz_mat([[w**power for w in z]]) * B).tolist())
    print("high equations")
    for row in rows:
        print(*row)
    delta = fmpz_mat([r[:3] for r in rows]).det()
    assert delta == 12672
    print("first three columns determinant", delta)

    replay = runpy.run_path(str(HERE / "tangent.py"))
    p = replay["P"]

    def area(a, b):
        return a[0] * b[1] - b[0] * a[1]

    def sample(h):
        z = [area(h[1], h[2]), area(h[2], h[0]), area(h[0], h[1]), 0]
        d = sum(a * b[2] for a, b in zip(z, h))
        return [d * area(h[2], h[3]) * x for x in sextics(z, 3)]

    H = nmod_mat(list(map(sample, replay["HIGH3"])), p)
    table = (HERE / "tangent.log").read_text().splitlines()
    T = [list(map(int, s.split())) for s in table[:-1]]
    N, dim = nmod_mat(T[:9], p).nullspace()
    assert dim == 2
    W = nmod_mat(T[9:], p) * nmod_mat([r[:dim] for r in N.tolist()], p)
    C = nmod_mat(rows, p) * H.inv() * W
    assert W.rank() == 2 and C.rank() == 0
    print(
        "modulo",
        p,
        "sextic determinant",
        int(H.det()),
        "projected rank",
        W.rank(),
        "constraint rank on replay",
        C.rank(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    low_checks()
    high_checks()
