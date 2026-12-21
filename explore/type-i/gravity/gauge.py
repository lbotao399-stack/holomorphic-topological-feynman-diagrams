"""Root-polynomial checks for the six-input gauge constraint, over the rationals."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import prod

import sympy as sp


def candidates():
    dims = {"E6": 78, "E7": 133, "E8": 248, "G2": 14, "F4": 52}
    for r in range(1, 23):
        dims[f"A{r}"] = r * (r + 2)
        if r >= 2:
            dims[f"B{r}"] = r * (2 * r + 1)
        if r >= 3:
            dims[f"C{r}"] = r * (2 * r + 1)
        if r >= 4:
            dims[f"D{r}"] = r * (2 * r - 1)
    single = [i for i, v in dims.items() if v == 496]
    pairs = [
        (i, j)
        for i, j in combinations_with_replacement(sorted(dims), 2)
        if dims[i] + dims[j] == 496
    ]
    assert single == ["D16"] and set(pairs) == {
        ("E8", "E8"),
        ("A18", "B8"),
        ("A18", "C8"),
        ("B9", "D13"),
        ("C9", "D13"),
    }
    print("dimension candidates", single, sorted(pairs))
    for family in ("A18", "D13"):
        if family == "A18":
            coords = [1, -1] + [0] * 17
            charges = [
                x - y
                for i, x in enumerate(coords)
                for j, y in enumerate(coords)
                if i != j
            ]
        else:
            coords = [1] + [0] * 12
            charges = [
                a * x + b * y
                for x, y in combinations(coords, 2)
                for a, b in product((-1, 1), repeat=2)
            ]
        ratio = F(sum(q**4 for q in charges), sum(q * q for q in charges) ** 2)
        assert ratio != F(1, 100)
        print(family, "quartic test", ratio)


def e8():
    # Work with twice the roots to keep the complete moment contraction integral.
    roots = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            row = [0] * 8
            row[i], row[j] = a, b
            roots.append(tuple(row))
    roots.extend(s for s in product((-1, 1), repeat=8) if prod(s) == 1)
    assert len(set(roots)) == len(roots) == 240
    for k, coeff in ((2, 60), (4, 36), (6, 30)):
        matches = 0
        for word in combinations_with_replacement(range(8), k):
            actual = sum(prod(v[i] for i in word) for v in roots)
            counts = [word.count(i) for i in range(8)]
            if any(m % 2 for m in counts):
                expected = 0
            else:
                # Polarization of (x.x)^(k/2) by the uniform pairings.
                ways = prod(prod(range(1, m, 2)) for m in counts)
                expected = F(2**k * coeff * ways, prod(range(1, k, 2)))
            assert actual == expected
            matches += 1
        print("E8 degree", k, "symmetric components", matches, "coefficient", coeff)
    a, b = sp.symbols("a b")
    c2 = 60 * (a + b)
    c4 = 36 * (a * a + b * b)
    c6 = 30 * (a**3 + b**3)
    assert sp.expand(c6 - c2 * c4 / 48 + c2**3 / 14400) == 0
    print("E8 pair quartic gauge factor", sp.factor(c4 / 96 - c2**2 / 28800))


def orthogonal():
    f2, f4 = sp.symbols("f2 f4")
    c2 = 30 * f2
    c4 = 24 * f4 + 3 * f2**2
    c6 = 15 * f2 * f4
    assert sp.expand(c6 - c2 * c4 / 48 + c2**3 / 14400) == 0
    print("D16 quartic gauge factor", sp.factor(c4 / 96 - c2**2 / 28800))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    candidates()
    e8()
    orthogonal()
