"""Rooted arity, operator order and the sign of the translation projection."""

from itertools import product
from math import comb, factorial, prod


def check_orders():
    cases = 0
    for r in range(1, 11):
        vertices, edges = 10 * r + 2, 12 * r + 1
        assert edges - vertices + 1 == 2 * r
        assert edges - (vertices - 2) == 2 * r + 1
        for m, N in product(range(9), range(1, 20)):
            j = 3 * r + m
            out = N + 3 * (vertices - 1) + 2 * m - 2 * edges
            weight = -5 * (vertices - 1) + 10 * m + 5 * edges + 20 * r
            assert out - N == 2 * j + 1
            assert weight == 10 * j
            cases += 1
    print("arity and principal weight cases", cases)
    print("two loops, maximal nonzero rooted order", 13 - 10)


def signs():
    n = 0
    for x, y in product(range(6), repeat=2):
        # x counts odd derivatives and y counts odd factors in their coefficient.
        if (x + y) % 2 != 1:
            continue
        for arity in range(5, 31):
            shifted = arity + y - x
            assert (-1) ** (5 * (x + y)) * (-1) ** shifted == (-1) ** arity
            n += 1
    print("signed projection cases", n)


def delta_tests():
    # Five independent holomorphic normal momenta. Multiply the unknown
    # polynomial by each differentiated delta and test on exp(sum p_i).
    exponents = sorted((t for t in product(range(6), repeat=5) if sum(t) <= 5), key=sum)
    data = {
        a: (-1) ** sum(a) * (3 + sum((i + 1) * k * k for i, k in enumerate(a)))
        for a in exponents
    }
    recovered = {}
    for b in exponents:

        def factor(a, b=b):
            return prod(comb(j, i) * factorial(i) for i, j in zip(a, b, strict=True))

        test = (-1) ** sum(b) * sum(value * factor(a) for a, value in data.items())
        residual = (-1) ** sum(b) * test - sum(
            value * factor(a) for a, value in recovered.items()
        )
        value, rem = divmod(residual, factor(b))
        assert not rem
        recovered[b] = value
    assert recovered == data
    print("five-dimensional normal polynomial coefficients recovered", len(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check_orders()
    signs()
    delta_tests()
