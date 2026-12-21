"""Two rotation triples on one exceptional wall or on opposite walls."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from index import E4, ROOTS, add, homogeneous, mul, partitions, scale


def parity(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


# The components 0,1,2 are T,Y,Z respectively in each rotation triple.
def commutator(x, y):
    i, u = x
    j, v = y
    if i != j or u == v:
        return 0, None
    return (1 if (u + 1) % 3 == v else -1), (i, 3 - u - v)


@cache
def polarize(colours):
    # Return the coefficient of each invariant monomial a1^j a2^(4-j)
    # in the polarized disk. The rotation coordinates have a minus sign
    # in each quadratic, hence a plus in the degree-eight expression.
    powers = Counter(colours)
    if any(n % 2 for n in powers.values()):
        return None
    j = sum(n for (i, _), n in powers.items() if i == 0) // 2
    norm = F(factorial(j) * factorial(4 - j), factorial(8))
    return j, norm * prod(factorial(n) // factorial(n // 2) for n in powers.values())


def evaluate(r):
    # Use the five coordinate momenta and their negative sum in the
    # first six slots. The last two pairs are constant.
    colour = [(0, 0)] * r + [(1, 0)] * (6 - r) + [(0, 1), (0, 2), (1, 1), (1, 2)]
    result = [Counter() for _ in colour]
    for omit in range(6):
        diff = [k for k in range(6) if k != omit]
        det = (-1) ** omit
        for s, i, j, k, l in permutations([omit, 6, 7, 8, 9]):
            x, u = commutator(colour[i], colour[j])
            y, v = commutator(colour[k], colour[l])
            if not x * y:
                continue
            p = polarize(tuple(sorted([colour[s], *(colour[t] for t in diff), u, v])))
            if not p:
                continue
            m, value = p
            # Both orders of each bracket and both bracket positions are kept.
            sign = parity((s, *diff, i, j, k, l)) * x * y * det
            result[s][m] += F(factorial(5) * sign, 4 * 86400) * value
    return result


def test():
    rows = []
    for r in (1, 2, 3, 4, 5):
        by_slot = evaluate(r)
        if r % 2 == 0:
            assert all(not row for row in by_slot)
            print("r", r, "zero")
            continue
        j = (r + 1) // 2
        assert all(row == {j: F(1, 360 * comb(8, 2 * j))} for row in by_slot)
        row = sum(value[j] for value in by_slot)
        cross = comb(8, 2 * j) * sum(
            w[0] ** (2 * j) * w[1] ** (8 - 2 * j) for w in ROOTS
        )
        assert cross == F(9, 2) * comb(8, 2 * j)
        pure = row * comb(4, j)
        single = row * cross
        mixed = (
            row
            * comb(8, 2 * j)
            * prod(sum(w[0] ** k for w in ROOTS) for k in (2 * j, 8 - 2 * j))
        )
        print(
            "r",
            r,
            "ten equal spectators",
            by_slot[0][j],
            "pure fourth power",
            pure,
            "adjoint",
            single,
            "opposite walls",
            mixed,
        )
        rows.append((pure, single, mixed))
    assert rows[0] == rows[2] == (F(1, 252), F(1, 8), 50)
    assert rows[1] == (F(1, 420), F(1, 8), 36)
    assert tuple(20 * v - 12 * u for u, v in zip(rows[0], rows[1])) == (0, 1, 120)

    # Oscillator-resolved readings in the three independent directions
    # left over after subtracting the primitive trace.
    osc = partitions(24)
    radial = add(mul(mul(homogeneous(4), E4), osc), scale(-30, (0, *E4[:-1])))
    adj = (0, *E4[:-1])
    a, b = (add(scale(c, radial), scale(F(1, 8), adj)) for c in (F(1, 252), F(1, 420)))
    assert add(scale(20, b), scale(-12, a)) == adj
    for row in (a, b):
        print("one wall q^0 to q^3", *row[1:5])
    for j in (1, 2):
        row = scale(F(1, 36), mul(mul(homogeneous(j), homogeneous(4 - j)), osc))
        assert row[1] == 0 and row[2] == rows[j - 1][2]
        assert all(c.denominator == 1 for c in row)
        print("opposite walls q^0 to q^3", *row[1:5])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test()
