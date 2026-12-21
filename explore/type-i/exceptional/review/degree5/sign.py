"""Independent sign checks for the top-primary disk at zero closed momentum."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial


# In a trace A and dA are both coefficient-odd. Only dA has form degree one.
# A generic word in the two letters is cyclically ordered with both signs.
def cyclic(word):
    signs = {}
    for i in range(len(word)):
        u, v = word[:i], word[i:]
        sign = (-1) ** (len(u) * len(v) + u.count("d") * v.count("d"))
        if signs.setdefault(v + u, sign) != sign:
            return "", 0
    key = min(signs)
    return key, signs[key]


def sym_trace(slots, op):
    terms = Counter()
    for order in permutations(range(len(slots))):
        inversions = [(slots[i], slots[j]) for i, j in combinations(order, 2) if i > j]
        power = sum(
            len(i) * len(j) + i.count("d") * j.count("d") for i, j in inversions
        )
        word = "".join(slots[i] for i in order)
        if op == "id":
            changes = [(word, 1)]
        else:
            changes = []
            for i, letter in enumerate(word):
                if op == "Q":
                    sign = (-1) ** i
                    targets = ["AA"] if letter == "A" else ["dA", "Ad"]
                else:
                    assert op == "d"
                    sign = (-1) ** word[:i].count("d")
                    targets = ["d"] if letter == "A" else []
                for x in targets:
                    changes.append((word[:i] + x + word[i + 1 :], sign))
        for term, sign in changes:
            key, rot = cyclic(term)
            terms[key] += Fraction((-1) ** power * rot * sign, factorial(len(slots)))
    return {k: v for k, v in terms.items() if v}


def signs(r):
    jet = ("A",) + ("d",) * r
    primitive = ("A", "AA") + ("d",) * (r - 1)
    square = ("AA",) + ("d",) * r
    basis = sym_trace(square, "id")
    assert len(basis) == 1
    qjet, dprim = sym_trace(jet, "Q"), sym_trace(primitive, "d")
    assert qjet == {k: -v for k, v in basis.items()}
    assert dprim == {k: v * Fraction(r + 2, r) for k, v in basis.items()}
    assert sym_trace(jet, "d") == {"d" * (r + 1): 1}
    print(r, "QJ", qjet, "dT", dprim, "dJ", sym_trace(jet, "d"))


def reflect(x):
    return [v - Fraction(sum(x), 4) for v in x]


def monomials(x):
    return sum(v**2 for v in x) * sum(v**4 for v in x), sum(v**6 for v in x)


def sextics():
    rows = []
    for k in [1, 2]:
        x = [1] * k + [0] * (8 - k)
        rows.append(tuple(i - j for i, j in zip(monomials(reflect(x)), monomials(x))))
    (a, b), (c, d) = rows
    print("half-root reflection", rows, "determinant", a * d - b * c)
    assert a * d - b * c == -Fraction(315, 256)


if __name__ == "__main__":
    for r in [1, 3, 5]:
        signs(r)
    sextics()
