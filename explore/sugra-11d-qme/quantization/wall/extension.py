"""Exact checks on the companion specialization, including the two resonance tests."""

from fractions import Fraction as F
from itertools import permutations
from math import factorial, prod


def det(rows):
    def sign(order):
        return (-1) ** sum(i > j for n, i in enumerate(order) for j in order[n + 1 :])

    return sum(
        sign(order) * prod(row[j] for row, j in zip(rows, order))
        for order in permutations(range(len(rows)))
    )


def apply(matrix, v):
    return tuple(sum(x * y for x, y in zip(row, v)) for row in matrix)


def solve(matrix, v):
    return tuple(
        F(
            det(
                [
                    [y if j == k else x for j, x in enumerate(row)]
                    for row, y in zip(matrix, v)
                ]
            ),
            det(matrix),
        )
        for k in range(len(matrix))
    )


def replay():
    ev = (2, 1, -3)
    b = F(sum(x * x for x in ev), 2)
    c = F(-sum(x**3 for x in ev), 3)
    B = ((0, -1, 0), (0, 0, 1), (c, b, 0))
    L = (tuple(F(-1, x) for x in ev), (1, 1, 1), ev)
    assert det(L) and det(B) == -c
    for x, v in zip(ev, zip(*L)):
        assert apply(B, v) == tuple(x * i for i in v)
    print("eigenvalues", *ev, "companion", b, c, "eigenframe determinant", det(L))
    d_b = solve(L, (0, 0, 1))
    d_g = solve(L, (1, 0, 0))
    assert sum(d_b) == sum(d_g) == 0

    def d3(v):
        return sum(3 * x * x * y for x, y in zip(ev, v))

    assert d3(d_b) == 0 and d3(d_g) == 3 * c
    resonance = (-1, 1, 0)
    assert d3(resonance) == -9
    print("trace-cube derivatives on b, g and e2-e1", d3(d_b), d3(d_g), d3(resonance))
    alpha = (-1, 2, 0)
    for r in range(1, 33):
        beta = tuple(r - x for x in alpha)

        def action(v, beta=beta, r=r):
            assert all(
                a >= 0
                for i, y in enumerate(v)
                if y
                for a in (beta[j] + (j == i) for j in range(3))
            )
            assert sum((x + 1) * y for x, y in zip(beta, v)) == 0
            out = tuple(
                (r + 1) * y - (j == 0) * sum(x * a for x, a in zip(alpha, v))
                for j, y in enumerate(v)
            )
            assert sum(out) == 0
            return out

        if r == 1:
            assert action((0, 1, 0)) == tuple(2 * x for x in resonance)
        else:
            v = action((1 - r, r + 2, 0))
            w = action((-r - 1, 0, r + 2))
            assert det([v, w, (1, 1, 1)])
        # Equal toric projections of the three resonant terms in Z2^(3r+1).
        assert (
            len(
                {
                    factorial(3 * r + 1)
                    // prod(factorial(r + (i == j)) for j in range(3))
                    for i in range(3)
                }
            )
            == 1
        )
    print("resonance ranks: 1 at mode 1, 2 at modes 2 through 32")
    monomials = {}
    for i in range(3):
        for j in range(2):
            s = 4 * i + 6 * j
            if s <= 10:
                assert s not in monomials
                monomials[s] = b**i * c**j
    assert all(monomials.values())
    print("weight and value:", *(f"{k}={monomials[k]}" for k in sorted(monomials)))
    total = 0
    for p in range(2, 65):
        for w in range(1, p + 7):
            if (p - w) % 2:
                continue
            k = (p + w) // 2
            for R in range(p + 2):
                for b_count in range(3):
                    N = 4 * (R - b_count) - 5 * p + w
                    assert N == 3 * R - 4 * b_count - (p + 1 - R) - (8 * (k + 1) - 5 * w - 9)
                    assert N <= 10
                    if N not in monomials:
                        continue
                    assert R > b_count
                    total += 1
        if p in (2, 3, 5, 7):
            w = p + 4
            weights = [
                (R, b_count, 4 * (R - b_count) - 5 * p + w)
                for R in range(p + 2)
                for b_count in range(3)
                if 4 * (R - b_count) - 5 * p + w in monomials
            ]
            print("P", 5 * p, "w", w, "(mode sum, b slots, weight)", weights)
    print("admissible weights tested at p=2 through 64:", total)


if __name__ == "__main__":
    replay()
