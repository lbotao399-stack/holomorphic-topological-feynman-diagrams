"""Right M2-M5 endpoint, direct commutators, Wilson triangle and collision zeros."""

from functools import cache
from math import comb, factorial as fac

import sympy as sp
from flint import fmpq_mpoly_ctx, acb, arb, ctx, fmpq as Q, fmpq_poly as P

g = P([0, 1])
one = P([1])
half = Q(1, 2)


def longitudinal(n):
    # Indices count C and u powers. h=1 after extracting its homogeneous power.
    return {(n - j, j): 2 * comb(n, j) * one for j in range(0, n + 1, 2)}


def multiply(f, h):
    out = {}
    for (i, j), a in f.items():
        for (r, s), b in h.items():
            key = i + r, j + s
            out[key] = out.get(key, 0) + a * b
    return out


def kinetic(f):
    # Differentiate the original wavefunction u^(g+j), keeping the double pole.
    out = {}
    for (i, j), a in f.items():
        assert j % 2 == 0
        radial = (g + j) * (g + j - 1) + g * (1 - g)
        if radial:
            assert j >= 2
            out[i, j - 2] = out.get((i, j - 2), 0) + a * radial / 2
        if i >= 2:
            out[i - 2, j] = out.get((i - 2, j), 0) + a * i * (i - 1) / 2
    return out


def power(f, n):
    for _ in range(n):
        f = kinetic(f)
    return f


def operators(m, j):
    """Apply the m-fold adjoint to a multiplied test, before evaluating at C=0."""
    n = m + 2 * j
    base = longitudinal(n)
    coord = (0, 2 * j)
    # t_{m,n} = (ad t20)^m t_{0,m+n} n! / (2^m (m+n)!)
    factor = Q((-1) ** m * fac(2 * j), fac(m) * fac(m + n))
    single = factor * power(longitudinal(m + n), m)[coord]
    raw = P()
    if m:
        for k in range(m + 1):
            result = power(multiply(longitudinal(m), power(base, k)), m - k)
            raw += (-1) ** k * comb(m, k) * result.get(coord, 0)
    factor = Q(-((-1) ** m) * fac(2 * j), fac(m) ** 2 * fac(n))
    return factor * raw, single


@cache
def poch(j, k):
    if k == 0:
        return one
    v = half + j + k - 1
    return poch(j, k - 1) * (g + v) / v


@cache
def series(m, j):
    if m < 0:
        return P(), P()
    c = 4 * (
        (m == 0) * one
        - (-1) ** m
        * sum(poch(j, k) / (fac(2 * k) * fac(m - 2 * k)) for k in range(m // 2 + 1))
    )
    b = (
        2
        * Q(-1, 2) ** m
        * sum(poch(j, k) / (fac(k) * fac(m - k)) for k in range(m + 1))
    )
    return c, b


def raising():
    count = 0
    for m in range(17):
        for j in range(8):
            assert operators(m, j) == series(m, j), (m, j)
            count += 2
    print("direct kinetic commutations and mixed modes, polynomial checks", count)


def detector():
    for m in range(61):
        c, d, e = (series(m, j)[0] for j in range(3))
        u, v, w = (series(m - 2, j)[0] for j in range(1, 4))
        y = (g + 1) * c - (5 * g + 7) * d + (4 * g + 6) * e
        y -= u / 2 - (2 * g + 3) * v / 3 + (2 * g + 3) * (2 * g + 5) * w / 30
        assert y == 8 * g * (1 - g) * (m == 2) / 15
    print("right action through t^60, h^2 times signal at t^2", "8g(1-g)/15")


def triangle():
    # Expand both unintegrated assignments as polynomials on the original simplex.
    ctx2 = fmpq_mpoly_ctx.get(["a", "b"])
    a, b = ctx2.gens()
    n = 20

    def avg(f):
        return sum(c * Q(fac(i) * fac(j), fac(i + j + 2)) for (i, j), c in f.terms())

    def exponential(f):
        return [f**k / fac(k) for k in range(n)]

    def mul(x, y):
        return [sum(x[i] * y[k - i] for i in range(k + 1)) for k in range(n)]

    def parts(f, parity):
        return [t * (k % 2 == parity) for k, t in enumerate(exponential(f))]

    sh = mul(parts(a, 1), parts(b, 1))
    same = mul(mul(sh, parts(1 - a - b, 0)), exponential(ctx2.constant(-1)))
    diff = mul(sh, exponential(2 * a * b - a - b))
    tests = 0
    for m in range(1, n + 1):
        # F at h=1 is 2 sinh(t) + g(sinh(t)-t cosh(t)) modulo g^2.
        for j in range(4):
            left = -16 * avg(same[m - 1])
            right = -16 * avg(diff[m - 1] * (1 - 2 * b) ** (2 * j))
            single = sum(
                Q(1 - k, fac(k)) * series(m - k, j)[1][0] for k in range(1, m + 1, 2)
            )
            cross = (
                sum(Q(2, fac(k)) * series(m - k, j)[1][1] for k in range(1, m + 1, 2))
                - series(m, j)[0][1]
            )
            assert (left, right) == (single, cross), (m, j, left, right, single, cross)
            tests += 2
    print("integrated same and different brane terms, through t^20, checks", tests)


def weights():
    """Two adjoints share a single polynomial weight after dividing by the beta density."""
    s, x, t = sp.symbols("s g t")

    def d(f):
        return sp.cancel(f.diff(s) + ((x - sp.S.Half) / s + (1 + x) / (1 - s)) * f)

    def shift(f):
        return sp.cancel(t * f / 2 - d(f))

    r = shift(shift(s**3 * (1 - s) ** 4))
    adj = sp.Poly(sp.cancel(s * d(d(r)) + 3 * d(r) / 2 - t**2 * r / 4), s, t, x)
    assert adj.degree(s) == 7 and adj.degree(t) == 4
    w = {}
    for (j, k, degree), val in adj.terms():
        ij = j, k
        w[ij] = w.get(ij, 0) + g**degree * Q(str(val))

    def beta(j):
        return poch(0, j)

    total = beta(3)
    for k in range(4):
        total *= (k - g) / (half + 3 + k)
    for m in range(41):
        for i in [0, 1]:
            out = sum(q * beta(j) * series(m - k, j)[i] for (j, k), q in w.items())
            assert out == (-total / 4 if m == 4 and i == 0 else 0)
    print(
        "both terms under joint projection through t^40, adjoint monomials",
        len(adj.terms()),
    )
    print(
        "h^2 times Wilson signal at t^4, variable g", str(total / 4).replace("x", "g")
    )


def roots():
    ctx.prec = 256

    def func(x, a):
        return x.exp() - (x * x / 4).hypgeom([a], [half, half])

    for k in (1, 2, 4, 6):
        g0 = Q(k, 8)
        a = g0 + half
        low = 0
        r = 128 * 10**15
        while r - low > 1:
            m = (r + low) // 2
            v = func(arb(Q(m, 10**15)), a)
            assert not v.contains(0)
            if v > 0:
                low = m
            else:
                r = m
        assert func(arb(Q(low, 10**15)), a) > 0 and func(arb(Q(r, 10**15)), a) < 0
        print("g", g0, "real root times 10^15", low, r)
        for n in (1, 2, 3):
            t = acb(1, arb.pi() * (n + arb(1) / 4))

            def derivative(z):
                return z.exp() - 2 * a * z * (z * z / 4).hypgeom(
                    [a + 1], [half + 1, half + 1]
                )

            for _ in range(24):
                t = (t - func(t, a) / derivative(t)).mid()
            scale = 10**15
            re = int((t.real * scale).floor().unique_fmpz())
            im = int((t.imag * scale).floor().unique_fmpz())
            z = acb(Q(re, scale), Q(im, scale))
            radius = arb(2) / scale
            u = abs(z) + 1
            # On the unit disk centered at z, |e^t-H_0(t)| <= (2+u) exp u.
            assert (
                abs(func(z, a)) + (2 + u) * u.exp() * radius**2 / (1 - radius)
                < abs(derivative(z)) * radius
            )
            assert (
                z.real > radius
                and n * arb.pi() + radius < z.imag < (n + half) * arb.pi() - radius
            )
            print("strip", n, "centre times 10^15", re, im, "radius times 10^15", 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    raising()
    detector()
    triangle()
    weights()
    roots()
