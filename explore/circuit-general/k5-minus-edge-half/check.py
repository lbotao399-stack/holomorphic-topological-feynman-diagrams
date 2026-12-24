"""Replay the half-integral K5-minus-edge scalar statements."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "cores"))
from odd_three_point import _position_integral, integrate

PRISM = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))
DUAL = ((0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
MASK = (1 << len(PRISM)) - 1


def nullities(edges):
    result = []
    for selected in range(MASK + 1):
        parents = list(range(6))

        def find(i):
            while parents[i] != i:
                i = parents[i]
            return i

        nullity = 0
        for k, (i, j) in enumerate(edges):
            if selected >> k & 1:
                i, j = find(i), find(j)
                if i == j:
                    nullity += 1
                else:
                    parents[i] = j
        result.append(nullity)
    return result


def converges(powers, q, graph_nullities):
    return (sum(powers) == q * graph_nullities[MASK]
            and all(sum(x for k, x in enumerate(powers) if subset >> k & 1)
                    > q * graph_nullities[subset] for subset in range(1, MASK)))


def rank_two(rows):
    a, b = rows
    return a[0] * b[1] - a[1] * b[0]


def main():
    prism_n, dual_n = nullities(PRISM), nullities(DUAL)
    assert prism_n[MASK] == 4 and dual_n[MASK] == 5
    cotrees = {i for i in range(MASK) if i.bit_count() == 4 and dual_n[i] == 0}
    trees = {i for i in range(MASK) if i.bit_count() == 5 and prism_n[i] == 0}
    assert cotrees == {MASK ^ i for i in trees}
    print("spanning-tree complementation:", len(trees), "terms")

    q = F(5, 2)
    for edge in range(9):
        a = tuple(1 + (k == edge) for k in range(9))
        dual_a = tuple(q - x for x in a)
        assert converges(a, q, prism_n) and converges(dual_a, q, dual_n)
        expected = (F(8, 3), F(-2, 9)) if edge < 6 else (F(4), F(-1, 3))
        assert integrate("prism", a, q) == expected
    print("uniform half-integral, pole 5/2: all 9 labelings; one channel")

    q7 = F(7, 2)
    a7 = ((1, 1, 2, 1, 1, 2, 1, 2, 3), (1, 1, 2, 1, 1, 2, 2, 1, 3))
    for a in a7:
        assert converges(tuple(q7-x for x in a), q7, dual_n)
    det = rank_two(tuple(integrate("prism", a, q7) for a in a7))
    assert det == F(-353, 38880)
    print("uniform half-integral, pole 7/2: channel determinant", det)

    counts = Counter()
    all_values = Counter()
    for edge in range(9):
        for h in (F(1, 2), F(3, 2)):
            for others in product((1, 2), repeat=8):
                a = others[:edge] + (h,) + others[edge:]
                if sum(a) != 5*q or not converges(a, q, dual_n):
                    continue
                counts[edge, h] += 1
                if edge >= 6:
                    b = tuple(q-x for x in a)
                    value = _position_integral((b[:3], b[3:6]), b[6:], q)
                    all_values[value] += 1
    for edge in range(9):
        for h, expected in ((F(1,2), (29,4)), (F(3,2), (33,22))):
            assert counts[edge, h] == expected[edge >= 6]
    assert sum(all_values.values()) == 78 and len(all_values) == 5
    assert all(a + b * 10 > 0 and a + b * F(49, 5) > 0 for a, b in all_values)
    print("single fractional index: terminal 78; uncomputed spoke 372")
    print("terminal channel multiplicities:", sorted(all_values.items()))

    a0 = ((1, 2, 1, 1, 2, 1, F(1,2), 2, 2), (1, 2, 1, 2, 1, 1, F(1,2), 2, 2))
    rows = []
    for a in a0:
        b = tuple(q-x for x in a)
        rows += [_position_integral((b[:3], b[3:6]), b[6:], q)]
    # Independent one-dimensional integration in README.md:
    # triangle moments are -3/2 + zeta(2), and 3/4 - 3*zeta(2)/8.
    assert rows == [(F(-32), F(32,9)), (F(16), F(-4,3))]
    assert rank_two(rows) == F(-128,9)
    for a in a0:
        for mask in trees:  # the prism trees are the dual cotrees
            shifted = tuple(x + (mask >> k & 1) for k, x in enumerate(a))
            assert converges(shifted, q+1, dual_n)
            assert [k for k, x in enumerate(shifted) if F(x).denominator == 2] == [6]
    print("terminal-fractional determinant", rank_two(rows),
          "; all cotree shifts converge and keep the fractional edge")


if __name__ == "__main__":
    main()
