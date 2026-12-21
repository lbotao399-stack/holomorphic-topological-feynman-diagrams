"""Constant level-two top disk on ten conserved E8 x E8 gauge waves."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import factorial

import numpy as np


def rotation(i, j, n=3):
    result = np.zeros((n, n), dtype=np.int64)
    result[i, j] = 1
    result[j, i] = -1
    return result


T, Y, Z = range(3)
VECTOR = [rotation(0, 1), rotation(0, 2), rotation(2, 1)]
# Twice each spin matrix in the quaternion basis (1,t,y,z).
SPIN = [rotation(i, 0, 4) + rotation((i + 1) % 3 + 1, i % 3 + 1, 4) for i in (1, 2, 3)]
for reps, k in [(VECTOR, 1), (SPIN, 2)]:
    for i in range(3):
        x, y, z = reps[i], reps[(i + 1) % 3], reps[(i + 2) % 3]
        assert np.array_equal(x @ y - y @ x, k * z)


@cache
def tr(word):
    def evaluate(reps):
        m = np.eye(len(reps[0]), dtype=np.int64)
        for i in word:
            m = m @ reps[i]
        return int(np.trace(m))

    return 14 * evaluate(VECTOR) + Fraction(32 * evaluate(SPIN), 2 ** len(word))


COLOUR = [(0, T)] + [(1, T)] * 5 + [(0, Y), (0, Z), (1, Y), (1, Z)]


def eps(row):
    return (-1) ** sum(i > j for i, j in combinations(row, 2))


def bracket(i, j):
    a, x = COLOUR[i]
    b, y = COLOUR[j]
    if a != b or x == y:
        return 0, None
    return (1 if (x + 1) % 3 == y else -1), (a, 3 - x - y)


def evaluate():
    # The five nonzero derivatives omit one of slots 0-5. All others
    # have zero wave momenta. One spectator and two A^2 blocks remain.
    result = [Fraction() for _ in range(10)]
    for i in range(6):
        diff = tuple(k for k in range(6) if k != i)
        # If i>0, p_0=-sum_j p_j replaces p_i at the left end.
        orientation = (-1) ** i
        orders = Counter(permutations(COLOUR[k] for k in diff))
        for s, j, k, l, m in permutations((i, 6, 7, 8, 9)):
            if j >= k or l >= m:
                continue
            sign1, c1 = bracket(j, k)
            sign2, c2 = bracket(l, m)
            if not (sign1 * sign2):
                continue
            sign = orientation * eps((s, *diff, j, k, l, m)) * sign1 * sign2
            for order, derivative_factor in orders.items():
                for first, second in combinations(range(7), 2):
                    # Permutations of the differentiated T slots cancel with
                    # the determinant sign. Keep both simple factors ordered.
                    colour = list(order)
                    colour.insert(first, c1)
                    colour.insert(second, c2)
                    colour.insert(0, COLOUR[s])
                    words = [
                        tuple(x for a, x in colour if a == factor) for factor in (0, 1)
                    ]
                    assert all(words)
                    result[s] += sign * derivative_factor * tr(words[0]) * tr(words[1])
    return [v * Fraction(2, factorial(10)) for v in result]


if __name__ == "__main__":
    print("adjoint powers", *[tr((T,) * i) for i in (2, 4, 6)])
    values = evaluate()
    print("spectators", *(str(v) for v in values))
    print("polarized", sum(values))
    assert values == [5] * 10
