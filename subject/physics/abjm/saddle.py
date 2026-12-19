"""Check the continuum critical point, its contour and both sides of F."""

from sympy import (
    I,
    Rational as Q,
    diff,
    expand_complex,
    factor,
    pi,
    simplify,
    sqrt,
    symbols,
    integrate,
)


def equal(lhs, rhs=0):
    assert (lhs - rhs).cancel() == 0, factor(lhs - rhs)


def test():
    k, m, Y = symbols("k n_0 Y", positive=True)
    # Work with a formal real endpoint A and reduce even powers by A^2=3(Y^2-k^2).
    A = symbols("A", real=True)
    from sympy import rem

    def on_branch(lhs, rhs=0):
        num, den = factor(lhs - rhs).as_numer_denom()
        assert rem(den, A**2 - 3 * (Y**2 - k**2), A) != 0
        equal(rem(num, A**2 - 3 * (Y**2 - k**2), A))

    N = (4 * Y**3 - 3 * k**2 * Y - k**3) / (3 * m**2)
    zend = pi * (A + I * (Y - k)) / m
    mu = pi * (A * Y / 2 - I * A**2 / 6) / m
    z = symbols("z")
    density = (mu + I * m * z**2 / (4 * pi)) / (2 * pi**2)
    delta = k * z / (4 * pi * density)
    on_branch(delta.subs(z, zend), pi)
    on_branch(delta.subs(z, -zend), -pi)
    on_branch(2 * integrate(density, (z, 0, zend)), N)
    on_branch(6 * N, 3 * k * (zend / pi) ** 2 - I * m * (zend / pi) ** 3)
    # Vary the uneliminated fields, including the variation of the endpoint.
    d, r = symbols("delta r")
    bare = r * (-I * m * z**2 / (4 * pi) + k * z * d / (2 * pi)) + r**2 * (pi**2 - d**2)
    fields = {d: delta, r: density}
    equal(diff(bare, d).subs(fields))
    equal(diff(bare, r).subs(fields), mu)
    evaluated = factor(bare.subs(fields))
    constrained = -((mu + I * m * z**2 / (4 * pi)) ** 2) / (4 * pi**2) + k**2 * z**2 / (
        16 * pi**2
    )
    equal(evaluated - mu * density, constrained)
    on_branch(constrained.subs(z, zend))
    print("Both variations, boundary, normalization and cubic passed")

    x, y = symbols("x y", real=True)
    point = pi * (x + I * y) / m
    from sympy import re, im

    curve = expand_complex(integrate(density, (z, 0, point)))
    eq = y * (2 * A * Y - x * y) - x * (2 * A**2 - x**2) / 3
    equal(im(curve), eq / (8 * m**2))
    on_branch((A * Y - x * y) ** 2 - A**2 * k**2 - (A**2 - x**2) ** 2 / 3, -x * eq)
    on_branch(eq.subs({x: A, y: Y - k}))
    value = expand_complex(density.subs(z, point))
    slope = -diff(eq, x) / diff(eq, y)
    equal(re(value), (A * Y - x * y) / (4 * pi * m))
    equal(im(value) + slope * re(value))
    # Complex delta and tilted ray. Failure to tilt gives a different test.
    sep = k * point / (4 * pi * value)
    strip = re(sep) + slope * im(sep)
    equal(strip, pi * k * x / (A * Y - x * y))
    assert factor(re(sep) - strip) != 0
    print("Real cumulative, contour discriminant, slope and matter strip passed")

    action = 2 * integrate(evaluated, (z, 0, zend))
    real = pi * A**3 * (4 * Y**2 + k**2) / (30 * m**3)
    phase = (
        -pi * (12 * Y**5 - 25 * k**2 * Y**3 + 15 * k**4 * Y - 2 * k**5) / (30 * m**3)
    )
    on_branch(action, real + I * phase)
    on_branch(diff(real, Y) + 3 * Y / A * diff(real, A), re(mu) * diff(N, Y))
    on_branch(diff(phase, Y), im(mu) * diff(N, Y))
    equal((real + I * phase).subs({Y: k, A: 0}))
    print("Integrated real action and phase, both chemical derivatives passed")

    # Eliminate Page parameters, retaining string units.
    h = 1 - k**2 / Y**2
    l4 = 3 * h * k**2 / (16 * pi**2 * m**2 * (1 - h))
    on_branch(l4, (A / (4 * pi * m)) ** 2)
    gs_inv_sq = m**2 * A / (4 * pi * m) * (1 + 3 * h) / (3 * h)
    sphere = (
        2 / (15 * pi**2) * (2 * pi) ** 8 * l4**2 * gs_inv_sq * (5 - h) / (1 + 3 * h)
    )
    on_branch(sphere, real)
    equal((1 - h) ** 3 / (1 + 3 * h) ** 2, k**6 / (k**3 + 3 * m**2 * N) ** 2)
    equal(4 * pi**2 * A / (4 * pi * m), re(zend))
    print("Gravitational action, Page ratio and disk exponent passed")

    # Dimensionless ratios at the two ends, after removing common powers.
    a = 9 * pi / 10 * 2 ** Q(3, 2) * 5 / 27
    b = 2 * sqrt(3) * pi / 5 * Q(3, 4) ** Q(5, 3)
    equal(a, pi * sqrt(2) / 3)
    assert simplify(b - 3 ** Q(5, 3) * pi / (5 * 2 ** Q(4, 3)) * sqrt(3) / 2) == 0
    # q=k/Y. The normalized phase series also tests the enhanced k^2 N term.
    q = symbols("q", real=True)
    phase_ratio = -(12 - 25 * q**2 + 15 * q**4 - 2 * q**5) / 30
    N_ratio = (4 - 3 * q**2 - q**3) / 3
    residual = phase_ratio + Q(2, 5) * (3 * N_ratio / 4) ** Q(5, 3) - q**2 * N_ratio / 4
    assert residual.series(q, 0, 3).removeO() == 0
    print("ABJM and massive limits, enhanced phase coefficient passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    test()
