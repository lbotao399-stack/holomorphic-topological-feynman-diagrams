"""Check the quartic presentation and the noncube shear lower bound."""

from collections import Counter
from functools import cache
from itertools import combinations

import sympy as sp


def presentation():
    a, b, c, d, y, t = sp.symbols("a b c d y t")
    cubic = a * y**3 + b * y**2 * t + c * y * t**2 + d * t**3
    primitive = sp.integrate(cubic.diff(y), t)
    gauges = (
        y * cubic - y**2 * cubic.diff(y) + 2 * y * t * cubic.diff(t),
        y**2 * cubic.diff(t),
        cubic.diff(y) * primitive.diff(t) - cubic.diff(t) * primitive.diff(y),
    )
    # Increasing y powers. The last row takes the opposite sign of the
    # V potential variation, immaterial for its annihilator.
    M = sp.Matrix(
        [[sp.expand(g.subs(t, 1)).coeff(y, i) for i in range(5)] for g in gauges]
    )
    y4 = sp.symbols("Y0:5")

    def shear(f):
        return sp.expand(
            -b * f.diff(a)
            - 2 * c * f.diff(b)
            - 3 * d * f.diff(c)
            - sum((5 - i) * y4[i - 1] * f.diff(y4[i]) for i in range(1, 5))
        )

    u = (180 * a * d - 48 * b * c, -9 * b * d + 24 * c**2, -42 * c * d, 63 * d**2, 0)
    w = (
        -96 * a**2 * c + 60 * a * b**2,
        -12 * a * b * c - 3 * b**3,
        8 * a * c**2 + 2 * b**2 * c,
        -12 * a * c * d + 21 * b**2 * d - 8 * b * c**2,
        16 * c**3 - 48 * b * c * d,
    )
    u, w = (sp.Matrix(f).dot(sp.Matrix(y4)) for f in (u, w))
    v = shear(w)
    assert not shear(u)
    assert not sp.expand(shear(v) + 4 * b * u)
    assert not sp.expand(3 * d * w + c * v - b * b * u)
    for f, degree, weight in ((u, 2, -4), (v, 3, -1), (w, 3, 1)):
        for i, z in enumerate(y4):
            for exponents in sp.Poly(f.coeff(z), a, b, c, d).monoms():
                if not any(exponents):
                    continue
                assert sum(exponents) == degree
                assert (
                    sum((3 - 2 * j) * m for j, m in enumerate(exponents)) + 2 * i - 4
                    == weight
                )
    rows = sp.Matrix([[f.coeff(z) for z in y4] for f in (u, v, w)])
    assert (M * rows.T).applyfunc(sp.expand) == sp.zeros(3)
    n = 0
    for i, j in combinations(range(5), 2):
        other = [z for z in range(5) if z not in (i, j)]
        cofactor = (-1) ** (i + j - 1) * M.extract(range(3), other).det()
        for pair, scale in (((0, 1), -144 * d), ((0, 2), 48 * c), ((1, 2), 48 * b * b)):
            assert not sp.expand(rows.extract(pair, [i, j]).det() - scale * cofactor)
            n += 1
    print("quartic gauge pairings", 9, "complementary minors", n)
    p = 3 * a * c - b * b
    q = 27 * a * d * d - 6 * b * c * d + c**3
    assert not sp.expand(3 * a * q - (9 * a * d - b * c) ** 2 - c * c * p)
    assert not sp.expand(shear(p) - (b * c - 9 * a * d))
    assert not sp.expand(shear(q) - 3 * d * (c * c - 3 * b * d))
    print("two principal opens and shear derivatives checked")


@cache
def symmetric_cubic(n):
    # Weight character of Sym^n(Sym^3).
    levels = [Counter() for _ in range(n + 1)]
    levels[0][0] = 1
    for weight in (-3, -1, 1, 3):
        for j in range(1, n + 1):
            for i, c in levels[j - 1].items():
                levels[j][i + weight] += c
    return levels[n]


def cg(i, j, k):
    """Multiplicity of highest weight k in the tensor product at i,j."""
    return int(abs(i - j) <= k <= i + j and (i + j - k) % 2 == 0)


@cache
def multiplicity(m, k):
    """Highest weight k in the degree m part of H^1(U,O)."""
    total = 0
    if m <= -4:
        weights = symmetric_cubic(-m - 4)
        total = weights[k] - weights[k + 2]
    for j in range(max(0, (k - 3 * m - 10) // 4 + 1)):
        p = 3 * m + 5 * j + 10
        if p >= 0:
            total += cg(j, p, k)
        elif p <= -2:
            total -= cg(j, -p - 2, k)
    assert total >= 0
    return total


def with_string(m, k, r):
    if k < 0:
        return 0
    return sum(multiplicity(m, j) for j in range(abs(r - k), r + k + 1, 2))


def lower_bound():
    target = sum(with_string(-100 + j, 4 * j - 5, 25 - j) for j in range(26))
    incoming = with_string(-100, 3, 25)
    relation = sum(with_string(-101 + j, 4 * j - 3, 24 - j) for j in range(25))
    print("target cokernels", target, "source kernels", incoming, "relations", relation)
    assert (target, incoming, relation) == (3426, 35, 3240)
    print("lower bound on the 25-quartic symbol", target - incoming - relation)


if __name__ == "__main__":
    presentation()
    lower_bound()
