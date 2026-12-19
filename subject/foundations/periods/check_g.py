"""Check rational arithmetic and both enclosures on positive periods."""

from fractions import Fraction as F
from itertools import combinations, islice, permutations
from math import comb, factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code"))
from htk.g_period import GPeriod  # noqa: E402
from htk.graph import Graph  # noqa: E402


def atan(x, n):
    s = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(2 * n))
    return s, s + x ** (4 * n + 1) / (4 * n + 1)


def pi():
    a, b = atan(F(1, 5), 32)
    c, d = atan(F(1, 239), 14)
    return 16 * a - 4 * d, 16 * b - 4 * c


def zeta3():
    # Integral comparison for the tail of zeta(3), with no floating input.
    n = 200
    s = sum(F(1, j**3) for j in range(1, n + 1))
    return s + F(1, 2 * (n + 1) ** 2), s + F(1, 2 * n * n)


def envelope(p, coeffs):
    level = len(coeffs) - 1
    prev = None
    for i, c in enumerate(coeffs):
        assert c >= 0
        assert not (c * p.denominator(i)) % 1
        if i:
            assert c * i <= prev * p.rho * (i - 1 + p.a + p.b)
        prev = c
    assert 0 <= p.rho <= 4 * p.radius_parameter / (1 + p.radius_parameter) ** 2 < 1
    total = sum(coeffs)
    acc = sum(p.accelerated(coeffs))
    err = p.error(level)
    return max(total, acc - err), min(total + p.tail(level, coeffs[-1]), acc + err)


def check():
    cycle = Graph(2, [(0, 1)] * 2)
    assert GPeriod.build(cycle, 7, [2, 5]).interval(3) == (F(1, 30),) * 2
    lo, hi = pi()
    g = Graph(2, [(0, 1)] * 3)
    checks = 0
    for q, alpha in ((F(3, 2), (1, 1, 1)), (F(5, 2), (1, 2, 2)), (F(9, 2), (2, 3, 4))):
        # Gamma(q-alpha_1) Gamma(q-alpha_2) Gamma(q-alpha_3) / Gamma(q)
        def gamma(z):
            return prod(F(2 * j + 1, 2) for j in range(int(z)))

        factor = prod(gamma(q - i) for i in alpha) / gamma(q)
        for powers in sorted(set(permutations(alpha))):
            for j in range(3):
                p = GPeriod.build(g, q, powers, pivot=j)
                width = F(1, 2**64)
                m = p.required_level(width)
                seq = p.prefix(m)
                assert p.error(m) * 2 <= width < p.error(m - 1) * 2
                assert seq == tuple(islice(p.coefficients(), m + 1))
                a, b = envelope(p, seq)
                assert b - a <= width and a < factor * lo < factor * hi < b
                checks += 1
    print(
        "B2 rational beta, B3 half-integers and all pivot choices",
        checks,
        "width <= 2^-64",
    )
    # B3 at pole 3/2 gives the series 4*2^r / ((2r+1) binom(2r,r)).
    theta = GPeriod.build(g, F(3, 2), (1, 1, 1))
    assert all(
        c == F(4 * 2**j, (2 * j + 1) * comb(2 * j, j))
        for j, c in enumerate(theta.prefix(120))
    )
    print("B3 independent binomial coefficients 0..120")

    k4 = Graph(4, list(combinations(range(4), 2)))
    p = GPeriod.build(k4, 2, [1] * 6)
    assert p.dimension == 4 and sum(k for _, k in p.sectors) == factorial(5)
    assert p.mass == F(21, 32)
    j = p.required_level(F(1, 100))
    seq = p.prefix(j)
    assert seq[0] == p.mass
    a, b = envelope(p, seq)
    g, h = zeta3()
    assert a < 6 * g < 6 * h < b and b - a < F(1, 100)
    print("K4 120 orders", len(p.sectors), "sector types, degrees 0..%d" % j)
    print("integer enclosure of 1000000 times K4", a * 10**6 // 1, -((-b * 10**6) // 1))
    print("contains 6 zeta(3) by integral comparison, width < 1/100")
    wheel = Graph(5, [(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (4, 1)])
    w = GPeriod.build(wheel, F(5, 2), [1, 2, 1, 2, 1, 1, 1, 1])
    assert w.dimension == 6 and sum(k for _, k in w.sectors) == factorial(7)
    assert w.scale_b == F(1369, 64) and w.mass == F(22016, 455877)
    assert any(v % 2 for k, _ in w.sectors for v in k.twice_exponents)
    coeffs = w.prefix(1)
    assert coeffs[0] == w.mass
    a, b = envelope(w, coeffs)
    assert 0 < a < b
    print("W4 half pole 5/2, 5040 orders, coefficients 0..1", *coeffs)
    # Homogeneous and individually bounded but divergent at a two-edge cut.
    for G, q, powers in [
        (Graph(3, [(0, 1), (1, 2), (2, 0)] * 2), F(5, 2), [1, 2, 2, 1, 2, 2]),
        (k4, 2, [1] * 5),
        (g, 2.0, [1, 1, 2]),
        (g, F(4, 3), [1, 1, 1]),
    ]:
        try:
            GPeriod.build(G, q, powers)
        except (ValueError, TypeError):
            pass
        else:
            raise AssertionError((G, q, powers))
    print("four invalid or divergent cases rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
