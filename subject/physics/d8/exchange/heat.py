"""Normal heat integrals, disk weights and ordered pairs of D8 walls."""

from itertools import product
from math import comb, factorial

import sympy as sp


def zero(x):
    value = sp.simplify(sp.factor(x))
    assert value == 0, value


def normal():
    a, b, c, L, e, y = sp.symbols("a b c L epsilon y", positive=True)
    pi = sp.pi

    def heat(t):
        return sp.exp(-y * y / (4 * t)) / sp.sqrt(4 * pi * t)

    def F(t):
        return (1 + sp.erf(y / (2 * sp.sqrt(t)))) / 2

    zero(sp.diff(heat(a), a) - sp.diff(heat(a), y, 2))
    zero(sp.diff(F(a), a) - sp.diff(heat(a), y))
    zero(sp.diff(F(a), y) - heat(a))
    integrand = heat(a) * sp.diff(heat(b), y) * sp.diff(heat(c), y)
    h = a / (8 * pi * (a * b + a * c + b * c) ** sp.Rational(3, 2))
    zero(2 * sp.integrate(integrand, (y, 0, sp.oo)) - h)

    def quadrant(s, t):
        return sp.asin(a / sp.sqrt((a + s) * (a + t))) / (2 * pi)

    # A rectangle integral of the scalar kernel. Its mixed derivative
    # checks the quadrant evaluation without using the probabilistic proof.
    zero(sp.diff(quadrant(b, c), b, c) - h)
    lower = quadrant(e, e) - 2 * quadrant(e, L) + quadrant(L, L)
    q = sp.limit(lower.subs(a, e), e, 0, dir="+")
    zero(q - sp.Rational(1, 12))
    # a/L = x^2. Integrate the two nonconstant terms by parts.
    x = sp.symbols("x", positive=True)
    p = x * x * sp.atan(x) - x + sp.atan(x)
    v = sp.sqrt(1 + 2 * x * x)
    t = x * x * sp.asin(x * x / (1 + x * x)) - v + 2 * sp.atan(v)
    zero(sp.diff(p, x) - 2 * x * sp.atan(x))
    zero(sp.diff(t, x) - 2 * x * sp.asin(x * x / (1 + x * x)))
    zero(sp.sin(sp.atan(x)) - x / sp.sqrt(1 + x * x))
    antiderivative = x * x / 4 - p / pi + t / (2 * pi)
    cost = sp.simplify(antiderivative.subs(x, 1) - antiderivative.subs(x, 0))
    zero(cost - ((3 - sp.sqrt(3)) / (2 * pi) - sp.Rational(1, 12)))
    print("marked heat per edge", q, "unmarked integral divided by L", cost)


def weights():
    g, d = sp.symbols("g d_0", nonzero=True)
    vertex = {i: d * (g / d) ** i for i in range(-1, 5)}
    C = sp.cancel(vertex[-1] * vertex[4])
    count = 0
    for i, j in product(range(5), repeat=2):
        if i + j <= 4:
            zero(vertex[i] * vertex[j] - g * vertex[i + j - 1])
            count += 1
    for i in range(4):
        zero(vertex[i] * vertex[3 - i] - C)
    cuts = 0
    for r in product(range(5), repeat=3):
        if sum(r) != 8:
            continue
        zero(g * sp.prod(vertex[k - 1] for k in r) - C**2)
        cuts += 1
    assert C == g**3 / d
    assert sp.Rational(factorial(5), 1920) == sp.Rational(1, 16)
    assert sp.Rational(1, 16) ** 2 / 4 == sp.Rational(1, 1024)
    print("Ward products", count, "cubic ordered channels", cuts, "q d4", C)


def interpolation():
    s, t, z, N, n = sp.symbols("s_1 s_2 z N n_L")

    # z is the centred cumulative normal heat distribution.
    def h(r):
        return z + (s, t, -t, -s)[r - 1] / 2

    half = sp.Rational(1, 2)
    for shape, expected in [
        ((1, 3, 4), 1 - s * s),
        ((2, 2, 4), 1 + t * t - 2 * s * t),
        ((2, 3, 3), 1 - t * t),
    ]:
        k = sp.prod(h(i) for i in shape)
        marked = sp.integrate(sp.diff(k, z), (z, -half, half))
        zero(marked - expected / 4)
        print("marked sum", shape, marked)
    sharp = 2 * sp.integrate(n * h(4), (z, -half, 0)) + 2 * sp.integrate(
        (n + N) * h(4), (z, 0, half)
    )
    defect = N * h(4).subs(z, 0) ** 2
    rank = sp.expand(4 * (sharp + defect))
    zero(rank - (N * (1 - s) ** 2 - 4 * n * s))
    print("rank coefficient", rank)
    # Smooth profiles with different shapes, in addition to the sharp test.
    for k in range(1, 6):
        nu = n + N * (z + half) ** k
        smooth = sp.integrate(
            sp.diff(nu, z) * h(4) ** 2 + 2 * nu * h(4), (z, -half, half)
        )
        zero(4 * smooth - rank)

    x, y = sp.symbols("x y")
    # Ordered exchange with source of length r and target 5-r.
    kernel = sum(
        (-1) ** (4 - r) * comb(5, r) * x ** (5 - r) * y**r * h(r) for r in range(1, 5)
    )
    self_pair = sp.expand(kernel.subs(z, 0))
    zero(
        self_pair
        - (
            -5 * s * x * y**4
            - 5 * s * y * x**4
            + 10 * t * x * x * y**3
            + 10 * t * y * y * x**3
        )
        / 2
    )
    # At the left wall y-coordinate of the target is smaller than the
    # source's. Include the contribution to background rank on the right.
    forward = sp.expand(2 * kernel.subs({z: -half, s: 1, t: 1}) + 2 * y**5)
    zero(forward - 2 * (y**5 - 5 * x * y**4 + 10 * x**2 * y**3))
    reverse = forward.xreplace({x: y, y: x})
    zero((forward - reverse) / 2 - (y - x) ** 5)
    print("earlier x, later y", forward)
    A = N + 2 * n
    # Open cohomology, normalized in the T44 and three-trace basis.
    zero(N - 2 * A * s + N * s * s - rank)
    print("residual rank = 0, residual three traces = 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    normal()
    weights()
    interpolation()
