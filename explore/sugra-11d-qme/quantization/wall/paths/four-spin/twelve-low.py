"""Exact checks on the low coefficients of the eleventh projection."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

assert __debug__
counts = run_path(str(Path(__file__).parents[1] / "spin-ten" / "endpoint.py"))["counts"]


def marks():
    # p counts the coefficient form degree. The corresponding trace
    # contains p-1 brackets and 5-p first jets.
    coefficients = [(-1) ** (p - 1) * comb(4, p - 1) for p in range(1, 5)]
    assert coefficients == [1, -4, 6, -4]
    for p in range(1, 4):
        left, right = coefficients[p - 1 : p + 1]
        delta = left * (-1) ** (9 - p) * Fraction(5 - p, p) * (-1) ** (p + 1)
        sigma = right * (-1) ** (8 - p) * Fraction(p, 5 - p) * (-1) ** (p + 2)
        assert (delta, sigma) == (-right, -left)
        print("p, bracket after parts, tree contraction", p, delta, sigma)
    for n, pmax in ((9, 4), (10, 3), (11, 2)):
        s = 2 * n - 13
        rows = []
        for p in range(1, pmax + 1):
            h = 27 - 2 * n - p
            assert h + 2 * s + 2 * (p - 1) + (5 - p) == 2 * n + 4
            rows.append((h, s, 5 - p))
        print("determinant, (vectors, old currents, marked first jets)", n, rows)


def reduce_word(word):
    # The odd vector substitution A commutes with spatial P and I.
    if word.count("A") > 1:
        return None
    base = word.replace("A", "")
    if "PP" in base or "II" in base:
        return None
    return base + "A" * word.count("A")


def transport(n, p, word=""):
    """Expand nabla on the indicated coefficient, including the scalar."""
    if word:
        first, rest = word[0], word[1:]
        if first == "A":
            # nabla A + A nabla = Lie derivative.
            yield 1, "IP" + rest, n, p
            yield 1, "PI" + rest, n, p
        for sign, w, k, j in transport(n, p, rest):
            yield (-sign if first == "A" else sign), first + w, k, j
        return
    if p:
        yield 1, "P", n, p - 1
    if n > 9:
        yield -1, "A", n - 1, p
        yield 1, "I", n - 1, p + 1


def square():
    for n in range(9, 12):
        values = []
        for p in range(14 - n):
            terms = Counter()
            for sign, w, k, j in transport(n, p):
                assert 0 <= j <= 13 - k
                for s, v, u, r in transport(k, j, w):
                    word = reduce_word(v)
                    if word is not None and not (
                        r == 0 and word.replace("A", "").endswith("I")
                    ):
                        terms[(word, u, r)] += sign * s
            assert not any(terms.values()), (n, p, terms)
            values.append(p)
        print("square zero at determinant and form degrees", n, values)


def gauge():
    high, ordinary = [], []
    for q in range(16, 26):
        for x, b, c, s, r in counts(q):
            if r:
                continue
            m = x + b + c
            if not x and m % 2 and 2 * s + m > 17:
                ordinary.append((q, b, c, s, 2 * s + m))
            for l in range(m - 6):
                level = 2 * s + m + l
                if (m - l) % 2 and level > 17:
                    assert level <= q + x - b - 3 * c - 7 <= q - 4
                    high.append((q, x, b, c, s, l, level))
    assert all(q >= 23 and s and 1 + b + c + l <= 7 for q, x, b, c, s, l, _ in high)
    assert len(high) == 6
    assert [row for row in ordinary if row[0] <= 24] == [
        (21, 1, 0, 9, 19),
        (23, 0, 1, 9, 19),
        (23, 1, 0, 10, 21),
    ]
    print("high error q, x, b, c, s, l, L", high)
    print("uncut q, b, c, s, L", [row for row in ordinary if row[0] <= 24])
    # At L=17 all higher open Lie degrees have been removed.
    assert all(17 - 2 * a > 0 for a in range(9))
    for x, l in product(range(6), range(18)):
        if x + l <= 17 and (x + l) % 2:
            assert x - l < 7 and x + l > 0


def cancellation():
    # Ordered coefficients of the two possible terms A w and i_R eta.
    descent = Counter()
    for sign, word, n, p in transport(11, 2):
        if word != "P":
            descent[word, n, p] -= sign
    assert descent == {("A", 10, 2): 1, ("I", 10, 3): -1}
    changes = [
        (descent["A", 10, 2], descent["I", 10, 3]),
        (0, 1),
        (-1, 0),
    ]
    assert tuple(map(sum, zip(*changes))) == (0, 0)
    assert 2 * (6 + 2) + 1 == 17
    assert 6 + 2 + 2 == 10
    assert 2 * 5 + 2 + 4 == 16
    assert 2 * 5 + 4 + 1 == 15
    print("pair, inverse tangent, varied primitive", changes)


if __name__ == "__main__":
    marks()
    square()
    gauge()
    cancellation()
