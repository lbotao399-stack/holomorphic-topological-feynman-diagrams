"""Exact matrix-unit tests in the complexification of su(N), with metric 2 tr."""

from fractions import Fraction
from itertools import product
from math import factorial

from odd import add, times, wedge


def unit(i, j):
    return {(i, j): 1}


def plus(*matrices):
    return add(*matrices)


def scale(a, x):
    return {k: a * v for k, v in x.items() if a * v}


def mul(x, y):
    result = {}
    for (i, j), v in x.items():
        for (k, l), w in y.items():
            if j == k:
                result[i, l] = result.get((i, l), 0) + v * w
    return {k: v for k, v in result.items() if v}


def commutator(x, y):
    return plus(mul(x, y), scale(-1, mul(y, x)))


def trace(x):
    return sum(v for (i, j), v in x.items() if i == j)


def dual(n):
    identity = plus(*(unit(i, i) for i in range(n)))
    for i, j in product(range(n), repeat=2):
        if i != j:
            yield unit(i, j), scale(Fraction(1, 2), unit(j, i))
    for i in range(n - 1):
        h = plus(unit(i, i), scale(-1, unit(n - 1, n - 1)))
        dual_h = plus(unit(i, i), scale(Fraction(-1, n), identity))
        yield h, scale(Fraction(1, 2), dual_h)


def base_tensor(x, letters):
    """Differentiate tr M^(2d), then set M=x. Independently sum ordered placements."""
    d = len(letters)
    mats = {0: plus(unit(0, 0), unit(1, 1))}
    for step in range(2 * d):
        nxt = {}
        for mask, v in mats.items():
            if step - mask.bit_count() < d:
                nxt[mask] = plus(nxt.get(mask, {}), mul(v, x))
            for j, y in enumerate(letters):
                flag = 1 << j
                if mask & flag:
                    continue
                key = mask | flag
                nxt[key] = plus(nxt.get(key, {}), mul(v, y))
        mats = nxt
    return trace(mats[(1 << d) - 1])


def check_alternation():
    h = plus(unit(0, 0), scale(-1, unit(1, 1)))
    for x, y in [(unit(0, 1), unit(1, 0)), (unit(1, 0), unit(0, 1))]:
        for d in range(1, 9):
            directions = [plus(h, scale(j + 1, y), scale(3 - j, x)) for j in range(d)]
            assert base_tensor(x, directions) == 2 * factorial(d) ** 2
            directions[-1] = h
            assert base_tensor(x, directions) == 0
    print("32 matrix power derivatives through d=8, including zero tests, passed")


def check_colour(n):
    pairs = list(dual(n))
    assert len(pairs) == n * n - 1
    for i, (u, _) in enumerate(pairs):
        for j, (_, v) in enumerate(pairs):
            assert 2 * trace(mul(u, v)) == int(i == j)
    x = unit(0, 1)
    y = unit(1, 0)
    h = commutator(x, y)

    # Contract the two trace derivatives against the full dual colour basis.
    def raise_trace(z):
        return plus(*(scale(trace(mul(z, u)), v) for u, v in pairs))

    x0, y0 = raise_trace(x), raise_trace(y)
    assert x0 == scale(Fraction(1, 2), x)
    assert y0 == scale(Fraction(1, 2), y)
    outputs = [h]
    for j in range(2, n):
        outputs.extend((unit(0, j), unit(j, 0)))

    # i C(c,u,v) = 2 tr(c [u,v]). Keep the explicit i factors in the final formula.
    def channel(u, v):
        bracket = commutator(u, v)
        return add(
            *(
                times(wedge(j), {(): 2 * trace(mul(z, bracket))})
                for j, z in enumerate(outputs)
            )
        )

    direct = channel(x0, y0)
    assert direct == wedge(0)
    first = add(*(times(channel(x0, u), channel(y0, v)) for u, v in pairs))
    second = add(*(times(channel(y0, u), channel(x0, v)) for u, v in pairs))
    assert first == times(-1, second)
    assert first == add(
        *(times({(): Fraction(1, 2)}, wedge(2 * j - 1, 2 * j)) for j in range(1, n - 1))
    )
    k = n - 2
    final = times(direct, *([first] * k))
    assert final == {tuple(range(2 * k + 1)): Fraction(factorial(k), 2**k)}
    d = k + 1
    spatial = Fraction(n * d ** (2 * k + 1), 2 * factorial(2 * k + 2))
    coeff = final[tuple(range(2 * k + 1))] * (2 * factorial(d)) ** 2 * spatial
    return coeff


if __name__ == "__main__":
    check_alternation()
    for m in range(2, 10):
        print(
            f"SU({m}) m={m} coefficient in units of -i (g/(32 pi^2))^(2m-3): {check_colour(m)}"
        )
