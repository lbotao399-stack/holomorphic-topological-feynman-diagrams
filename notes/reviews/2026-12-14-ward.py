"""Conditional moments in a two-column unitary frame and local Hessian check."""

from fractions import Fraction as Q
from itertools import product, permutations
from math import prod, factorial
import json


def moment(indices):
    return Q(
        6 * prod(factorial(indices.count(i)) for i in range(4)),
        factorial(3 + len(indices)),
    )


def radial(i, j, left, right):
    # Left field = prod(p_a,a in left) times dbar p_i.
    # Each right Y or Ybar uses either c*X or s*U;
    # the final perpendicular component uses -s*Xbar or c*Ubar.
    args = (
        *((k, False) for k in right),
        (j, False),
        *((k, True) for k in right),
        (j, True),
    )
    coeff = {}
    for mask in product((0, 1), repeat=len(args)):
        rows = [k for ((k, bar), bit) in zip(args, mask) if bit and not bar]
        cols = [i] + [k for ((k, bar), bit) in zip(args, mask) if bit and bar]
        if len(rows) != len(cols):
            continue
        u = len(rows)
        idx = (
            list(left)
            + [i]
            + [k for ((k, bar), bit) in zip(args, mask) if not bit and not bar]
        )
        # Pairings against I-XX*. Each missing delta gives an extra X Xbar.
        value = Q()
        for p in permutations(cols):
            for keep in product((0, 1), repeat=u):
                if any(bit and a != b for bit, a, b in zip(keep, rows, p)):
                    continue
                value += (-1) ** (u - sum(keep)) * moment(
                    idx + [k for k, a in zip(rows, keep) if not a]
                )
        value *= Q(2 * mask[-1] - 1, prod(range(3, 3 + u)))
        sp = sum(mask[:-1]) + 1 - mask[-1]
        cp = len(args) - sp
        assert sp % 2 == cp % 2 == 0
        a, b = cp // 2, sp // 2
        coeff[a, b] = coeff.get((a, b), Q()) + value
    assert all(b or v == 0 for (a, b), v in coeff.items())
    # Integrate overlap monomials after division by -(1-x).
    return -sum(
        v * Q(factorial(a) * factorial(b - 1), 6 * factorial(a + b))
        for (a, b), v in coeff.items()
        if b
    )


def local(i, j):
    # Polarization of f^2=(p0 p1)^2 in the mixed Hessian formula.
    E = lambda *k: moment([0, 0, 1, 1] + list(k))
    e = int(i < 2)
    r = int(j < 2)
    return (
        e * (E() - 3 * E(j))
        - 2 * (E(i) - 3 * E(i, j))
        - int(i == j) * (r * E() - 2 * E(j))
        + r * E(i)
        - 2 * E(i, j)
    ) / 72


def main():
    C = [(0, 1)] * 4
    out = {}
    for name, fun in [
        ("angular", lambda i, j: radial(i, j, C[i], C[j])),
        ("local", local),
    ]:
        m = [[fun(i, j) for j in range(4)] for i in range(4)]
        assert all(sum(row) == 0 for row in m)
        assert all(m[i][j] == m[j][i] for i, j in product(range(4), repeat=2))
        out[name] = m
    out["sum"] = [
        [out["angular"][i][j] + out["local"][i][j] for j in range(4)] for i in range(4)
    ]
    # Arbitrary non-closed test on the right against dbar(p0 p1) on the left.
    exact = []
    for j in range(4):
        a = sum(radial(i, j, [1 - i], C[j]) for i in range(2))
        b = (int(j < 2) * moment([0, 0, 1, 1]) - 2 * moment([0, 0, 1, 1, j])) / 18
        assert a == b
        exact.append(a)
    out["exact"] = exact
    return out


print(json.dumps(main(), indent=2, default=str))
