"""Parity-graded topological quantum mechanics, exact Weyl-Clifford checks."""

from functools import lru_cache
from itertools import product
from math import comb, factorial

import sympy as sp

q, p, h = sp.symbols("q p hbar")


def combine(*terms):
    out = {}
    for weight, value in terms:
        for k, expr in value.items():
            out[k] = out.get(k, 0) + weight * expr
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


@lru_cache(maxsize=4096)
def weyl(x, y):
    """Polynomial Weyl product in one bosonic canonical pair."""
    degree = min(sp.Poly(expr, q, p).total_degree() for expr in (x, y))
    out = 0
    for n in range(degree + 1):
        for j in range(n + 1):
            out += (
                (h / 2) ** n
                / factorial(n)
                * (-1) ** j
                * comb(n, j)
                * sp.diff(x, q, n - j, p, j)
                * sp.diff(y, q, j, p, n - j)
            )
    return sp.expand(out)


def star(x, y, marked=False):
    """Weyl symbols in five orthogonal odd coordinates of signature ++++-.

    Reversal flips h in the contraction kernel only, including when an
    input has coefficients that already depend on h.
    """
    out = []
    for i, a in x.items():
        for j, b in y.items():
            crossings = sum(
                (j & ((1 << bit) - 1)).bit_count() for bit in range(5) if i >> bit & 1
            )
            if i & j & 16:
                crossings += 1
            repeated = (i & j).bit_count()
            value = weyl(a, b) * (h / 2) ** repeated
            if marked:
                # Graded reversal flips the sign of every contracted pair.
                reverse = weyl(b, a) * (-h / 2) ** repeated
                value = (value + reverse) / 2
            out.append(((-1) ** crossings, {i ^ j: value}))
    return combine(*out)


def charge(action, value):
    # The second input can be inhomogeneous. The action is odd.
    reflected = {i: (-1) ** i.bit_count() * v for i, v in value.items()}
    return combine((1 / h, star(action, value)), (-1 / h, star(reflected, action)))


def square(action, value):
    return charge(action, charge(action, value))


def anomaly(action):
    return combine((1 / h, star(action, action)))


def check_products():
    scalar = {0: sp.Integer(1)}
    coord = {0: q}
    momentum = {0: p}
    assert star(coord, momentum) == {0: q * p + h / 2}
    assert star(coord, momentum, True) == {0: q * p}
    assert star(coord, momentum) != star(momentum, coord)
    assert star({1: sp.Integer(1)}, {1: sp.Integer(1)}, True) == {}
    square_p = {0: p**2}
    left_nesting = star(star(coord, coord, True), square_p, True)
    right_nesting = star(coord, star(coord, square_p, True), True)
    assert combine((1, left_nesting), (-1, right_nesting)) == {0: h**2 / 2}
    left = {0: q**5 * p**2}
    right = {0: q * p**6}
    even = star(left, right, True)
    odd = combine(
        (sp.Rational(1, 2), star(left, right)), (-sp.Rational(1, 2), star(right, left))
    )
    assert combine((1, even), (1, odd)) == star(left, right)
    assert star(left, scalar) == left
    print(
        "ordered q p",
        star(coord, momentum)[0],
        "single mark",
        star(coord, momentum, True)[0],
    )


def examples():
    gamma = {7: sp.Integer(1)}
    c = {8: sp.Integer(1), 16: sp.Integer(1)}
    b = {8: sp.Rational(1, 2), 16: -sp.Rational(1, 2)}
    assert star(c, c) == star(b, b) == {}
    assert combine((1, star(c, b)), (1, star(b, c))) == {0: h}
    assert anomaly(gamma) == {0: -(h**2) / 8}
    basis = [{i: sp.Integer(1)} for i in range(8)]
    assert all(not square(gamma, x) for x in basis)
    assert [charge(gamma, basis[i]) for i in (1, 2, 4)] == [{6: 1}, {5: -1}, {3: 1}]
    print("central anomaly", anomaly(gamma)[0], "square on all 8 Clifford symbols zero")
    action = combine((q**2, gamma), (q**2, c))
    correction = combine((q**2 / 8, b))
    corrected = combine((1, action), (h**2, correction))
    assert anomaly(action) == {0: -(h**2) * q**4 / 8}
    assert charge(action, correction) == {0: q**4 / 8}
    assert square(action, {0: p}) == {0: -(h**2) * q**3 / 2}
    assert anomaly(corrected) == {}
    data = [{0: q}, {0: p}, b, c, {7: q * p}, {4: p**2}, {3: q**2 * p}, {15: p**3 + q}]
    tests = 0
    for x in data:
        assert square(corrected, x) == {}
        sign = (-1) ** next(iter(x)).bit_count()
        for y, marked in product(data, (True, False)):
            lhs = charge(corrected, star(x, y, marked))
            rhs = combine(
                (1, star(charge(corrected, x), y, marked)),
                (sign, star(x, charge(corrected, y), marked)),
            )
            assert lhs == rhs
            tests += 1
    print(
        "exact anomaly", anomaly(action)[0], "Q squared on p", square(action, {0: p})[0]
    )
    print("corrected anomaly zero, ordered and marked Leibniz tests", tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    check_products()
    examples()
