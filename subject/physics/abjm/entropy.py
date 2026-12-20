"""Two-node spectator forces and rigorous enclosures for the rank crossover."""

from collections import Counter
from itertools import product

from flint import acb, arb, ctx
from sympy import cancel, symbols


def spectator():
    p, x = symbols("p x")

    def kernel(q):
        return (1 / p - p) * q / ((q - p) * (q - 1 / p))

    def endpoint(q):
        return 1 / (q - 1)

    assert not cancel(kernel(x) - endpoint(p * x) + endpoint(x / p))
    assert not cancel(kernel(x) - kernel(1 / x))
    counts = 0
    # An odd first-rich block starts at x, a mobile block at its first first-node value y.
    # Test both telescopings on lists of arguments after using reciprocal symmetry.

    for s, ell, sigma in product(range(1, 36), range(1, 17), (-1, 1)):
        args = Counter(2 * j + 1 - 2 * i for j in range(s - 1) for i in range(ell))
        args.subtract(2 * j - 2 * i - sigma for j in range(s) for i in range(ell))
        boundary = Counter()
        for exponent, multiplicity in args.items():
            boundary[exponent + 1] -= multiplicity
            boundary[exponent - 1] += multiplicity
        j = 0 if sigma == 1 else 2 * s
        assert boundary == Counter({j: 1, j - 2 * ell: -1})
        counts += 1
    print("Kernel symmetry, first and last spectator endpoints:", counts, "checks")


def F(j, x):
    return -(-x.exp()).polylog(j)


def saddle(k, h):
    h, k = arb(h), arb(k)

    def time(u):
        return (
            2 * h * (F(3, u) + F(3, -u) + 2 * arb(3).zeta()) / (1 + k**3 / (3 * h**2))
        ).root(3)

    def eq(u):
        return 2 * (F(2, u) - F(2, -u)) - (k * time(u) / h) ** 2

    if k == 0:
        u = arb(0)
    else:
        left, right = arb(0), arb(20)
        assert eq(left) < 0 < eq(right)
        for _ in range(107):
            mid = (left + right) / 2
            value = eq(mid)
            if value > 0:
                right = mid
            else:
                assert value < 0
                left = mid
        u = left.union(right)
        assert 0 in eq(u)
    t = time(u)
    gamma = k * t / h
    alpha = u - gamma
    S = 3 * t * (1 + k**3 / (3 * h**2)) / 2 - k**2 * u / (2 * h)
    return t, alpha, S


def check_integrals(k, h):
    # Dimensionless integration variable w = t*x.
    t, alpha, S = saddle(k, h)
    g = t * k / h
    assert g < 24 and abs(alpha) < 24
    cutoff = arb(128)
    small = arb(2) ** -56

    def integrate(fun, a, b):
        if a == b:
            return arb(0)
        val = acb.integral(fun, a, b, rel_tol=1e-28, abs_tol=1e-28, depth_limit=180)
        assert val.is_finite() and 0 in val.imag
        return val.real

    # w^2/(exp(w)-1) <= w at the origin. For w>=128 it is below 2 w^2 exp(-w).
    tail = 2 * (cutoff**2 + 2 * cutoff + 2) * (-cutoff).exp()
    mobile = integrate(lambda w, _: w * w / (w.exp() - 1), small, cutoff)
    mobile += arb(0, small**2 / 2 + tail)
    assert 2 * arb(3).zeta() in mobile or mobile.overlaps(2 * arb(3).zeta())

    # Above the cutoff each Fermi integrand is bounded by 2*w^2*exp(24-w).
    def fermions(mode):
        def piece(lo, hi, sign, eta):
            def integrand(w, analytic):
                weight = eta * (sign * g + w)
                f = (sign * alpha - w).exp()
                if mode == 0:
                    return weight * (1 + f).log(analytic=analytic)
                if mode == 1:
                    return sign * weight * f / (1 + f)
                return w * weight * f / (1 + f)

            return integrate(integrand, lo, hi)

        return (
            piece(0, cutoff, 1, 1)
            + piece(0, g, -1, -1)
            + piece(g, cutoff, -1, 1)
            + arb(0, 2 * tail * arb(24).exp())
        )

    direct = t + h * (fermions(0) + mobile) / t**2
    charge = h * fermions(1) / t**2
    energy = h * (fermions(2) + 2 * mobile) / t**3
    assert 0 in charge and 1 in energy and direct.overlaps(S)
    for val in [charge, energy, direct, S]:
        assert val.rad() < arb(2) ** -65
    fraction = 2 * h * mobile / t**3
    if not k:
        assert (7 * fraction).contains(4)
        assert S.overlaps(3 * (7 * h * arb(3).zeta()).root(3) / 2)
    print(f"h={h} kappa={k}", "entropy", S.str(17), "mobile fraction", fraction.str(17))


def maximum():
    def derivative(mu):
        return mu + 2 * ((-mu).exp()).log1p()

    def test(mu):
        return 2 * (F(2, mu) - F(2, -mu)) - derivative(mu) ** 2

    a, b = arb(0), arb(5)
    assert test(a) < 0 < test(b)
    for _ in range(112):
        c = (a + b) / 2
        if test(c) > 0:
            b = c
        else:
            assert test(c) < 0
            a = c
    mu = a.union(b)
    assert 0 in test(mu)
    gamma = derivative(mu)
    B = 2 * (F(3, mu) + F(3, -mu) + 2 * arb(3).zeta()) - gamma**3 / 3
    k = gamma / B.root(3)
    x = 4 * arb(3).zeta() / B
    assert k.rad() < arb(2) ** -88 and x.rad() < arb(2) ** -88
    print("Unique maximum: kappa/h^(2/3)", k.str(22), "mobile fraction", x.str(22))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    ctx.prec = 192
    spectator()
    for h, k in [(1, 0), (1, 1), (1, 2), (1, 4), (3, 0), (3, 3), (5, 2)]:
        check_integrals(k, h)
    print("Charge zero, energy one and closed entropy within direct enclosures")
    maximum()
