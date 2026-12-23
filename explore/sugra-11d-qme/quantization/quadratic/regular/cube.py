"""Horizontal scalar torus curvature in the three-square frame, over Q."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations


def letter(kind, i, j):
    return kind, i, j


def canonical(word):
    odd = [g for g in word if g[0] != "Y"]
    if len(set(odd)) < len(odd):
        return (), 0
    return tuple(sorted(word)), (-1) ** sum(i > j for i, j in combinations(odd, 2))


def collect(terms):
    result = Counter()
    for word, value in terms:
        key, sign = canonical(word)
        result[key] += sign * value
    return {k: v for k, v in result.items() if v}


def times(a, b):
    return collect((x + y, p * q) for x, p in a.items() for y, q in b.items())


def vector(g):
    # Negative of the lifted bracket, with the torus input projected out.
    kind, p, q = g
    for i in range(p + 2):
        for j in range(q + 1):
            k, h = p + 1 - i, q - j
            a, b = ("A", i, j), (kind, k, h)
            if torus in (a, b):
                continue
            if kind == "A" and a < b:
                yield (a, b), (q + 1) * (Q(i, j + 1) - Q(k, h + 1))
            if kind == "D":
                yield (a, b), Q(i * (2 * h + 1), 2 * (j + 1)) - k
    for i in range(p + 1):
        for k in range(p + 1 - i):
            yield (("D", i, 0), (kind, k, q + 1), ("Y", p - i - k, 1)), (
                -q - 1 - Q(kind == "D", 2)
            )


def variation(g):
    if g[0] != "Y":
        yield from vector(g)
        return
    # The coefficients of y and zy in the potential equation.
    assert g in (f, l)
    p = g[1]
    for i in range(p + 2):
        if i != 1:
            yield (("A", i, 0), ("Y", p + 1 - i, 1)), -p - 1 - Q(i, 2)
    for i in range(p + 1):
        yield (("D", i, 0), ("Y", p - i, 2)), -2
        for j in range(p - i + 1):
            yield (("D", i, 1), ("Y", j, 1), ("Y", p - i - j, 1)), Q(-3, 2)


def differential(poly):
    def terms():
        for word, c in poly.items():
            for i, g in enumerate(word):
                for part, a in variation(g):
                    yield word[:i] + part + word[i + 1 :], c * a
                if g[0] != "Y":
                    c = -c

    return collect(terms())


def check(poly, excess):
    for word in poly:
        n = sum(k != "Y" for k, i, j in word)
        b = sum(k == "D" for k, i, j in word)
        m = sum(j for k, i, j in word if k != "Y")
        L = len(word) - n
        V = sum(i for k, i, j in word)
        W = sum(j for k, i, j in word if k == "Y")
        assert 2 * V == 3 * n - 2 * b + excess
        assert V + W == n and 4 * (m - L) == n + excess


x, torus, a01, a11, a20, a30 = (
    letter("A", *ij) for ij in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (3, 0)]
)
y, c, v = (letter("D", *ij) for ij in [(0, 0), (1, 0), (0, 1)])
f, l = ("Y", 0, 1), ("Y", 1, 1)
curvature = differential({(torus,): 1})
assert curvature == collect([
    ((x, a20), -2), ((f, a11, y), 1), ((l, a01, y), 1), ((f, a01, c), 1)
])
assert differential(curvature) == {}
cube = times(times(curvature, curvature), curvature)
assert cube == collect([((f, f, x, a01, a11, a20, y, c), -12)])
assert not times(curvature, cube)
primitive = collect([
    ((f, l, x, a01, a11, y, c), -4),
    ((f, f, x, a01, a30, y, v), 12),
    ((f, f, f, a01, a11, y, v, c), 6),
])
check(curvature, -2)
check(primitive, -5)
check(cube, -6)
assert differential(primitive) == cube
print("curvature, square, cube, fourth power:", len(curvature),
      len(times(curvature, curvature)), len(cube), 0)
for word, c in primitive.items():
    print(c, *(k + str(i) + str(j) for k, i, j in word))
for word, c in cube.items():
    print("differential", c, *(k + str(i) + str(j) for k, i, j in word))
