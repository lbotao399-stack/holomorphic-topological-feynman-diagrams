"""Exact stationary action, interval response and wall-to-bulk normalization."""

from math import factorial

from sympy import I, Poly, Rational, bernoulli, expand, pi, simplify, symbols

if not __debug__:
    raise RuntimeError("Enable assertions")

t = symbols("t")
half = Rational(1, 2)
one = Poly(1, t)
zero = Poly(0, t)
leading = [half - t, half]
nmax = 9


def integral(f):
    p = f.integrate()
    return p.eval(1) - p.eval(0)


def mean_zero(f):
    p = f.integrate()
    p -= one * integral(p)
    assert not integral(p) and p.diff() == f
    return p


def profiles(start):
    y = [Poly(start, t)]
    x = [mean_zero(y[0])]
    for n in range(nmax):
        p = x[n].integrate()
        assert not p.eval(0) and not p.eval(1)
        assert p.diff().diff() == y[n]
        y.append(p)
        x.append(mean_zero(p))
    return y, x


def product_sum(a, b, m):
    return integral(sum((a[i] * b[m - i] for i in range(m + 1)), zero))


profiles_by_mode = list(map(profiles, leading))
for m in range(nmax + 1):
    c = 4 * bernoulli(2 * m + 2) / factorial(2 * m + 2)
    ratio = 2 ** (2 * m + 2) - 1
    coeffs = []
    for i, (y, x) in enumerate(profiles_by_mode):
        for k, (u, v) in enumerate(profiles_by_mode):
            # Strip g rho^2 and the symmetric pairing with K T^m.
            kinetic = -product_sum(y, u, m)
            potential = -kinetic / 2
            vector = -product_sum(x, v, m - 1) / 2
            endpoint = y[0].eval(1) * v[m].eval(1) - y[0].eval(0) * v[m].eval(0)
            stationary = kinetic + potential + vector + endpoint
            assert stationary == endpoint / 2 == integral(y[0] * u[m]) / 2
            if i == k:
                coeffs.append(8 * stationary)
            else:
                assert not stationary
    assert coeffs == [c, ratio * c]
    print("b degree", 2 * m + 1, "P, R", *coeffs, "ratio", ratio)

xP, xR = [x[0] for y, x in profiles_by_mode]
assert xP.as_expr() == t / 2 - t**2 / 2 - Rational(1, 12)
assert xR.as_expr() == t / 2 - Rational(1, 4)
assert integral(xP * xP) == Rational(1, 720)
assert integral(xR * xR) == Rational(1, 48)
assert not integral(xP * xR)
print("mean-zero moments", integral(xP * xP), integral(xR * xR), integral(xP * xR))

a1, a2, p, u, rho, h, g = symbols("a1 a2 p u rho hbar g", nonzero=True)
L1, L2 = a1 - p / 2, a2 - p / 2
c4 = (p**2 - 2 * u) / 8
F4 = a1**2 - a1 * a2 + a2**2
quadratic = 2 * (a1 + a2) - 2 * p
quartic = F4 - (a1 + a2) * p / 2 + p**2 / 8 + u / 4
profile = Poly((1 - t) * L1 - t * L2, t)
assert expand(3 * integral(profile**2) - c4 - quartic) == 0
assert expand(quadratic * quartic - 2 * (L1**3 + L2**3 - (L1 + L2) * c4)) == 0
# Direct sum of the two open wheels and the full closed wheel.
colour = (
    15 * (a1**3 + a2**3)
    - Rational(45, 2) * (a1**2 + a2**2) * p
    + 60 * (a1 + a2) * (u / 16 + 5 * p**2 / 32)
    - 15 * p * u / 4
    - 15 * p**3 / 8
)
assert expand(colour - 15 * quadratic * quartic / 2) == 0
print("six-field product", expand(quartic))

heat10 = -h / (rho * (2 * pi * I) ** 5)
g_wall = rho * heat10 / (8 * rho**3)
lam11 = -g_wall * rho**2 / 6
lam10 = rho
kappa = factorial(4) * g * rho / 6
assert simplify(lam10 * kappa.subs(g, g_wall) - heat10 / 2) == 0
assert simplify(lam11**3 / (g_wall * h**2) - 1 / (14155776 * pi**10)) == 0
assert simplify(g**2 * rho * integral(xP**2) / 2 - kappa**2 / (23040 * lam10)) == 0
assert simplify(g**2 * rho * integral(xR**2) / 2 - kappa**2 / (1536 * lam10)) == 0
print("disk product / heat", simplify(lam10 * kappa.subs(g, g_wall) / heat10))
print(
    "three-trivector coefficients",
    kappa**2 / (23040 * lam10),
    kappa**2 / (1536 * lam10),
)
