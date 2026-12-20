"""Exact tests of shifted jets, with collinear emitted ghosts and opposite base momentum."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial


def simplex(a, b):
    """Integral of r^a s^b (1-r-s) over the two-loop projection."""
    return Fraction(factorial(a) * factorial(b), factorial(a + b + 3))


def expand_sum(result, coefficient, x, y, power):
    for j in range(power + 1):
        result[x + j, y + power - j] += coefficient * comb(power, j)


def transfer(poly):
    """Expand (X-rP)^a(Y-sP)^b P^2 in the first fan term of eq-product2A."""
    result = defaultdict(Fraction)
    for (a, b), coefficient in poly.items():
        for j, k in product(range(a + 1), range(b + 1)):
            val = coefficient * comb(a, j) * comb(b, k) * (-1) ** (j + k)
            expand_sum(result, val * simplex(j, k), a - j, b - k, 2 + j + k)
    return {k: v for k, v in result.items() if v}


def expected(k):
    result = defaultdict(Fraction)
    expand_sum(result, Fraction(1, 4 * factorial(2 * k + 1)), 1, 0, 2 * k)
    expand_sum(result, Fraction(-1, 4 * factorial(2 * k + 1)), 0, 1, 2 * k)
    expand_sum(result, Fraction(1, 2 * factorial(2 * k + 2)), 0, 0, 2 * k + 1)
    return {key: v for key, v in result.items() if v}


@cache
def distribute(degree, orders, d):
    """Each derivative hits one uncontracted slot. Evaluate d final slots at momentum one."""
    output = {orders: 1}
    for _ in range(degree):
        new = defaultdict(int)
        for word, value in output.items():
            new[word] += d * value
            for i in range(len(word)):
                choice = list(word)
                choice[i] += 1
                new[tuple(choice)] += value
        output = new
    return tuple(output.items())


def slots(k, *, wrong_sign=False, wrong_taylor=False):
    """Direct Leibniz expansion, preassigning the future X,Y contraction slots."""
    d = k + 1
    # Distribute the first triangle derivative over X slots only.
    states = {(0,) * (2 * k): Fraction(d, 2)}
    for i in range(k):
        states[(0,) * (2 * i) + (1,) + (0,) * (2 * k - 2 * i - 1)] = Fraction(1, 2)
    for _ in range(k):
        out = defaultdict(Fraction)
        for word, value in states.items():
            a, b = word[:2]
            # Contract a and b derivatives. The displaced functional derivatives
            # provide (-2)^(a+b) a! b!, cancelling the Taylor normalizations.
            weight = value * simplex(a, b)
            if not wrong_sign:
                weight *= (-1) ** (a + b)
            if wrong_taylor:
                weight /= factorial(a) * factorial(b)
            for nxt, count in distribute(2 + a + b, word[2:], d):
                out[nxt] += count * weight
        states = out
    return states[()]


def main():
    poly = {(1, 0): Fraction(1, 2)}
    for k in range(11):
        assert poly == expected(k)
        d = k + 1
        answer = Fraction((k + 2) * d ** (2 * k + 1), 2 * factorial(2 * k + 2))
        assert poly[2 * k + 1, 0] * d ** (2 * k + 1) == answer
        if k <= 5:
            assert slots(k) == answer
            if k:
                assert slots(k, wrong_sign=True) != answer
            if k >= 2:
                assert slots(k, wrong_taylor=True) != answer
            distribute.cache_clear()
        poly = transfer(poly)
    print("fan transfer with independent final X,Y momenta: m=2..12 passed")
    print(
        "individual derivative slots: m=2..7 passed, 5 sign and 4 factorial controls failed as required"
    )


if __name__ == "__main__":
    main()
