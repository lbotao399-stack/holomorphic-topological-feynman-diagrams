"""Three-sheet modes on charged ground states. No choice of Heisenberg units."""

import sys
from itertools import product
from pathlib import Path

from sympy import Rational, cancel, factor, prod, symbols

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spin3

p, u, v = symbols("p u v")
d = spin3.shift
K = p * (d + p)
t = p / (d + p)
T, W = spin3.miura()
creators = [symbols("x1 x2"), symbols("y1 y2")]


def mode(field, index, charges, state=1):
    # At levels 0,1,2 all participating current modes have |n|<=2.
    out = 0
    for coeff, word in spin3.monomials(field):
        for modes in product(range(-2, 3), repeat=len(word)):
            if sum(modes) != index:
                continue
            value = Rational(1) * state
            for (j, h), n in zip(word, modes, strict=True):
                value *= prod(-n - r for r in range(1, h + 1))
                if n == 0:
                    value *= charges[j]
                if n > 0:
                    value = (
                        n
                        * K
                        * sum(
                            (int(i == j) - Rational(1, 3)) * value.diff(creator)
                            for i, creator in enumerate(creators[n - 1])
                        )
                    )
            for (j, _), n in zip(word, modes, strict=True):
                if n < 0:
                    value *= creators[-n - 1][j]
            out += coeff.subs(spin3.level, K) * value
    return factor(out)


def same(a, b):
    assert cancel(a - b) == 0, (a, b, factor(a - b))


def main():
    h = 3 * t - 2
    theta = (p, 0)
    for r, s in [(1, 1), (2, 2), (1, 2), (2, 1), (0, 0)]:
        charges = (p * r, p * (s - r))
        weight = mode(T, 0, charges)
        eigen = mode(W, 0, charges)
        same(weight, t * (r * r + s * s - r * s) - (1 - t) * (r + s))
        print(
            "out", r, s, "weight", weight, "W0", eigen, "power", factor(weight - 2 * h)
        )
    same(mode(T, 0, (2 * d - p, 0)), h)
    same(mode(W, 0, (2 * d - p, 0)), 0)
    same(mode(T, 0, (2 * d, 0)), 0)
    same(mode(W, 0, (2 * d, 0)), 0)
    same(2 * p * (2 * d - p) / K, -2 * h)
    w = mode(W, -1, theta)
    same(w, K * (1 - 3 * t) * creators[0][1] / 2)
    l = mode(T, -1, theta)
    same((h + 1) * mode(W, -2, theta), 2 * mode(T, -1, theta, w))
    square = mode(W, -1, theta, w)
    same(
        square,
        K**3
        * (1 - 3 * t)
        * (
            (2 - 3 * t) * mode(T, -2, theta) / 3
            + (t - 1) * mode(T, -1, theta, l) / (4 * t)
        ),
    )
    print("W[-1]", w, "both level-two nulls vanish in the charged Fock module")
    # Moving theta at 1, first root at u, second root at v.
    x1, x2 = creators[0]
    first = (p * ((1 - u) * (x1 - x2) + (1 - v) * (x1 + 2 * x2))) / K
    pair = mode(W, 1, theta, first)
    same(pair, p * (p - 2 * d) * (p - 3 * d / 2) * (v - u))
    print("outgoing W[1]", pair)
    same(mode(W, 1, theta, l), 0)
    same(
        mode(W, 1, theta, w), -(K**2) * (1 - 3 * t) * (p - 2 * d) * (p - 3 * d / 2) / 3
    )
    print("W[1] W[-1]", factor(mode(W, 1, theta, w)))
    # Ratio of the two S_2 integrals at gamma and gamma+1.
    alpha = 1 - t
    gamma = -(1 + t) / 2
    ratio = (
        (alpha + gamma) ** 2
        * (1 + 2 * gamma)
        * (2 + 2 * gamma)
        / (
            (1 + gamma)
            * (2 * alpha + gamma)
            * (2 * alpha + 2 * gamma)
            * (2 * alpha + 2 * gamma + 1)
        )
    )
    same(ratio, -t * (1 - 3 * t) / ((3 - 5 * t) * (2 - 3 * t)))
    same(p * (p - 2 * d) * (p - 3 * d / 2) * ratio, -p * K * (1 - 3 * t) / 2)
    print("Selberg shift", factor(ratio))
    # The five global W polynomial tests on three finite points.
    from sympy import Matrix

    points = [0, 1, -1]
    rows = Matrix(
        [
            [f for z in points for f in [z**m, (m * z ** (m - 1) if m else 0)]]
            for m in range(5)
        ]
    )
    for j in range(3):
        kept = [k for k in range(6) if k != 2 * j + 1]
        assert rows[:, kept].det() != 0
    print("three choices of surviving W[-1] give full rank")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
