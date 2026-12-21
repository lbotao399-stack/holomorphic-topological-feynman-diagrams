"""Genuine E8 modules with zero primitive octic, using only integer arithmetic."""

from collections import Counter
from fractions import Fraction
from math import prod


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y, scale=1):
    return tuple(a + scale * b for a, b in zip(x, y))


def div(n, d):
    q, r = divmod(n, d)
    assert not r
    return q


def orbit(v):
    seen = {v}
    queue = [v]
    while queue:
        w = queue.pop()
        for root in simple:
            image = add(w, root, -div(dot(root, w), 4))
            if image not in seen:
                seen.add(image)
                queue.append(image)
    return seen


def determinant(rows):
    a = [list(r) for r in rows]
    n = len(a)
    sign = prev = 1
    for i in range(n - 1):
        j = next((j for j in range(i, n) if a[j][i]), None)
        if j is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                a[j][k] = div(pivot * a[j][k] - a[j][i] * a[i][k], prev)
        prev = pivot
    return sign * a[-1][-1]


# Doubled Bourbaki simple roots and weights.
unit = [tuple(int(i == j) for i in range(8)) for j in range(8)]
simple = [(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)]
simple.extend(
    tuple(2 * (int(j == i + 1) - int(j == i)) for j in range(8)) for i in range(6)
)
theta = (0, 0, 0, 0, 0, 0, 2, 2)
highest = (0, 0, 0, 0, 0, 0, 0, 4)
rho = (0, 2, 4, 6, 8, 10, 12, 46)
assert [dot(rho, r) for r in simple] == [4] * 8
assert [dot(highest, r) for r in simple] == [4, 0, 0, 0, 0, 0, 0, 0]
assert [dot(theta, r) for r in simple] == [0, 0, 0, 0, 0, 0, 0, 4]
roots = orbit(theta)
shell = orbit(highest)
assert (len(roots), len(shell)) == (240, 2160)
assert all(dot(w, w) == 8 for w in roots) and all(dot(w, w) == 16 for w in shell)
positive = [r for r in roots if dot(r, rho) > 0]
assert len(positive) == 120
# The coefficient of each simple root in a positive root by Cramer's rule.
basis_det = determinant(simple)
coeff = [
    [div(determinant(simple[:j] + [r] + simple[j + 1 :]), basis_det) for j in range(8)]
    for r in positive
]
assert all(
    min(row) >= 0 and 4 * sum(row) == dot(r, rho) for row, r in zip(coeff, positive)
)


def dimension(labels):
    return prod(Fraction(sum(c) + dot(c, labels), sum(c)) for c in coeff)


dims = list(map(dimension, unit))
assert all(d.denominator == 1 for d in dims)
print("fundamental dimensions", *map(int, dims))
assert dims[0] == 3875 and dims[-1] == 248
print("two-adjoint highest weight", dimension(add(unit[-1], unit[-1])))
perp = sum(dot(theta, r) == 0 for r in positive)
assert perp == 63


def casimir(w):
    return div(dot(w, add(w, rho, 2)), 4)


assert (casimir(highest), casimir(theta)) == (96, 60)
mult = div(2 * perp * 2, casimir(highest) - casimir(theta))
assert mult == 7 and 3875 - len(shell) - mult * len(roots) == 35
print(
    "3875 squared lengths and multiplicities",
    [(4, 2160, 1), (2, 240, mult), (0, 1, 35)],
)

# Ratios of primitive traces. Uniformly doubled coordinates cancel
# between corresponding columns in the numerator and denominator.
degrees = (2, 8, 12, 14, 18, 20, 24, 30)


def gradients(weights, x):
    values = [(w, dot(w, x)) for w in weights]
    out = []
    for d in degrees:
        row = [0] * 8
        for w, y in values:
            power = d * y ** (d - 1)
            for j, z in enumerate(w):
                row[j] += z * power
        out.append(row)
    return out


def indices(x):
    g = gradients(roots, x)
    h = gradients(shell, x)
    base = determinant(g)
    assert base
    return [Fraction(determinant(g[:j] + [h[j]] + g[j + 1 :]), base) for j in range(8)]


a = indices((1, 2, 4, 8, 16, 32, 64, 128))
b = indices((7, -2, 17, 11, -5, 41, 31, 53))
assert a == b
print("degree, shell, 3875, 3875+17 adjoints")
for m, s in zip(degrees, a):
    print(m, s, s + mult, s + mult + 17)

assert tuple(u + mult + 17 for u in a) == (
    42,
    0,
    240,
    -504,
    -264,
    Fraction(720720, 41),
    Fraction(-8535360, 199),
    Fraction(107371176, 61),
)
small = [j for j, d in enumerate(dims) if d <= 119722]
assert small == [0, 6, 7]
for i in small:
    for j in small:
        assert dimension(add(unit[i], unit[j])) > 119722 or i == j == 7
assert dimension(add(unit[7], unit[7], 2)) == 1763125
# Charges along the highest root, where Tr_ad X^2/60=2.
cm = Counter(div(dot(w, theta), 4) for w in shell)
cm.update({q: 24 * n for q, n in Counter(div(dot(w, theta), 4) for w in roots).items()})
cm[0] += 35 + 17 * 8
assert sum(cm.values()) == 8091
trace_low = [
    div(sum(n * q**d for q, n in cm.items()), 2 ** (d // 2)) for d in (2, 4, 6, 8)
]
assert trace_low == [2520, 2160, 2880, 5040]
print("8091 trace coefficients on powers of a", *trace_low)
assert 248 * (248 + 1) // 2 == 1 + 3875 + 27000
assert 248 * (248 - 1) // 2 == 248 + 30380
assert (248 + 128) - (-17) == 393 and (248 - 128) - 1 == 119
assert 248 * 17 + 3875 == 8091 and 2 * 8091 < 248**2
print("minimum E8", 8091, "faithful pair", 2 * 8091)

# Require at least one mixed summand. Every possible one below the
# candidate bound is adjoint times adjoint, of index 248 on each side.
bound = 181226
assert bound < 248 * 3875
options = []
for n in range(1, bound // 248**2 + 1):
    budget = bound - n * 248**2
    assert budget <= 119722
    singles = []
    for n2 in range(budget // 3875 + 1):
        for n3 in range(budget // 27000 + 1):
            for n4 in range(budget // 30380 + 1):
                n1 = 17 * n2 - 393 * n3 - 119 * n4 - 248 * n
                if n1 < 0:
                    continue
                cost = 248 * n1 + 3875 * n2 + 27000 * n3 + 30380 * n4
                if cost <= budget:
                    singles.append((cost, n1, n2, n3, n4))
    if singles:
        best = min(singles)
        options.append((248**2 * n + 2 * best[0], n, best[1:]))
assert min(options) == (181226, 1, (7, 15, 0, 0))
print(
    "at least one mixed summand: dimension, adjoint pairs, singles per side",
    min(options),
)


# Stronger condition: every irreducible summand is mixed. Enumerate all
# feasible products except the smallest, whose multiplicity follows by index.
bound = 16052544
single = [(248, 1), (3875, -17), (27000, 393), (30380, 119)]
assert bound // 248 <= 119722
products = [
    (x * y, y * a, x * b) for x, a in single for y, b in single if x * y <= bound
]
assert len(products) == 8 and products[0] == (61504, 248, 248)
answers = []


def mixed(pos, cost, left, right, counts):
    if pos == len(products):
        if left == right and left <= 0 and left % 248 == 0:
            n = -left // 248
            total = cost + n * 248**2
            if 0 < total <= bound:
                answers.append((total, (n, *counts)))
        return
    dim, i, j = products[pos]
    for m in range((bound - cost) // dim + 1):
        mixed(pos + 1, cost + m * dim, left + m * i, right + m * j, (*counts, m))


mixed(1, 0, 0, 0, ())
assert answers == [(bound, (11, 8, 0, 0, 8, 0, 0, 0))]
print("every summand mixed: dimension and multiplicities", answers[0])
