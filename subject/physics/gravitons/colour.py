"""Sharpness for a single sl_N. Two independent colour evaluations.

Omit nonzero common factors of the symmetric trace derivatives, inverse trace
metric, the spatial determinant and the integral. Order the k contacts at the
first trace. Sum over positions of the short contact and all permutations at
the second trace. See sharp.md for the matrix-unit substitutions.
"""

from collections import Counter
from functools import lru_cache
from itertools import pairwise, permutations, product


def weight(i, j, active):
    # Traceless spectator. Index labels start at zero in this script.
    a = 1 if i < active else -active
    b = 1 if j < active else -active
    return a * a + a * b + b * b


def trails(edges, start, end):
    # Count labelled products of the matrix units, cyclic order fixed by Y.
    if len(edges) == 1:
        return int(edges[0] == (start, end))
    if not edges:
        return int(start == end)
    return sum(
        trails(edges[:i] + edges[i + 1 :], v, end)
        for i, (u, v) in enumerate(edges)
        if u == start
    )


def faces(k):
    # Glue first-trace edges (v_i,v_{i+1}) to reversed second-trace edges.
    # Work with forced equalities only, before any index values are assigned.
    d = 2 * k + k % 2
    total = 0
    for order in permutations(range(k)):
        v = list(range(k + 1))

        def glue(i, j, v=v):
            x, y = v[i], v[j]
            v[:] = [x if t == y else t for t in v]

        for i, j in pairwise(order):
            glue(i, j + 1)
        if k % 2:
            glue(k, order[0] + 1)
            glue(0, order[-1])
            mark = v[0]
            fixed = v[k]
        else:
            glue(0, k)
            glue(order[-1], order[0] + 1)
            mark = v[order[-1]]
            fixed = None
        if any((i == mark) == (j == mark) for i, j in pairwise(v)):
            continue
        signs = [1 if i == mark else -1 for i in v[:-1]]
        sign = (-1) ** signs.count(-1)
        assert sign == (-1) ** (k // 2)
        for short in range(k):
            multiplicities = Counter()
            for j, (left, right) in enumerate(pairwise(v)):
                multiplicities[left if right == mark else right] += int(j != short)
            coeff = sign
            for f, b in multiplicities.items():
                coeff *= 3**b if f == fixed else d * 3**b + (d * d - d + 1) ** b
            total += coeff
    assert total
    return total


def exterior(k):
    # chi=sum xi_j E_(j,j+1) on 2k consecutive rows. For coefficient of
    # xi_0...xi_(2k-2), disjoint intervals of lengths 1,2,...,2 tile this path.
    # A permutation of these blocks is even because only one has odd length.
    a = 2 * k
    d = a + k % 2

    @lru_cache(maxsize=65536)
    def possible(edges):
        return trails(edges, a if k % 2 else 0, a - 1)

    def visit(current, end, remaining, edges):
        if not remaining:
            return possible(tuple(sorted(edges))) if current == end else 0
        total = 0
        for n, (l, r) in enumerate(remaining):
            later = remaining[:n] + remaining[n + 1 :]
            # [E_lr,E_ij] tensor E_ji, evaluated without diagonalization.
            if current == l:
                for j in range(d + 1):
                    if not later and j != end:
                        continue
                    coeff = weight(r, j, d) if r - l == 2 else 1
                    total += coeff * visit(j, end, later, edges + [(j, r)])
            if later or r == end:
                coeff = weight(current, l, d) if r - l == 2 else 1
                total -= coeff * visit(r, end, later, edges + [(l, current)])
        return total

    result = 0
    for short in range(k):
        starts = [2 * i - int(i > short) for i in range(k + 1)]
        intervals = list(pairwise(starts))
        for first in [0] if k % 2 else range(d + 1):
            result += visit(first, a if k % 2 else first, intervals, [])
    possible.cache_clear()
    return result


def determinant_test():
    # For independent colour matrices X,Y, verify the two-ghost commutator
    # identity as a sparse operator on a matrix unit basis.
    import sympy as sp

    count = 0
    for N in (2, 3):
        d = N - 1
        z = sp.diag(*([1] * d + [-d]))
        units = [
            sp.eye(N)[:, i] * sp.eye(N)[j, :] for i, j in product(range(N), repeat=2)
        ]
        active = [m for m in units if m * z == z * m and m[-1, -1] == 0]

        def bracket(a, b):
            return a * b - b * a

        def leaf(x, z=z):
            return z * z * x + z * x * z + x * z * z

        for x, y, t in product(active, active, units):
            left = bracket(x, leaf(bracket(y, t))) - bracket(y, leaf(bracket(x, t)))
            right = leaf(bracket(bracket(x, y), t))
            assert left == right
            count += 1
    print("Two odd commutators with the polarized quartic trace", count)


if __name__ == "__main__":
    determinant_test()
    for k in range(1, 7):
        test = faces(k)
        direct = exterior(k)
        assert test == direct, (k, test, direct)
        print(
            "m",
            k + 1,
            "N",
            2 * k + (k % 2) + 1,
            "marked face = direct odd open chain",
            direct,
            flush=True,
        )
