"""Inverse moments of the scalar cubic, theta shifts and the escaping zeros."""

import sys
from fractions import Fraction as Q
from math import ceil, comb, factorial, floor
from pathlib import Path

from sympy import Rational, bernoulli, expand, symbols

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from edge_moments import atan


def rows(name, prefix):
    return [
        s.removeprefix(prefix).split()
        for s in (here / name).read_text().splitlines()
        if s.startswith(prefix)
    ]


def global_moments():
    s2, s32 = symbols("sigma2 sigma3_squared")
    # Newton identities in the unscaled area variable x.
    c = [1, s2 / 24, s2**2 / 1920, s2**3 / 322560 + 323 * s32 / 1037836800]
    p = [0]
    for j in range(1, 4):
        p.append(expand(-j * c[j] - sum(c[k] * p[j - k] for k in range(1, j))))
        print("inverse power", 2 * j, p[j])
    assert p[2] == expand(Rational(2, 5) * p[1] ** 2)
    ratio = expand(p[3] / p[1] ** 3)
    assert ratio == Rational(8, 35) + Rational(323, 25025) * s32 / s2**3
    print("scale independent", ratio)


def theta_moments():
    phases = rows("resonance.log", "phase ")
    assert len(phases) == 14 and not sum(Q(z[-1]) for z in phases)
    atom = Q(phases[7][-1])
    assert atom == Q(1, 10)
    a = [Q(0)]
    for k, x in rows("resonance.log", "a "):
        assert int(k) == len(a)
        a.append(Q(x))
    assert len(a) == 42
    moments = [(a[k] - a[k - 1]) / (2 * k - 1) for k in range(1, len(a))]
    # Polynomial Fourier sum for the relative shifts, t=1-2y.
    # B_{2l+1}((1-t)/2) contains only odd powers of t.
    # Divide it by 1-t^2 by partial summation and then differentiate.
    # Independently, expand [r] log(Phi_r/sinh) by formal division.
    h = [Q(0)]
    for l in range(1, len(a)):
        d = 2 * l + 1
        h.append(
            a[l] / factorial(d)
            - sum(h[l - i] / factorial(2 * i + 1) for i in range(1, l + 1))
        )
        partial = Q(0)
        integral = Q(0)
        for k in range(1, d + 1, 2):
            b = Q(bernoulli(d - k)) * (Q(2) ** (1 - (d - k)) - 1)
            partial += comb(d, k) * b * Q(-1, 2) ** k
            if k < d:
                integral -= 8 * k * partial * moments[(k - 1) // 2]
        assert partial == 0
        delta = Q((-1) ** (l + 1) * 2 ** (2 * l - 1), 4 * factorial(d)) * integral
        if l == 1:
            delta += atom * (Q(1, 24) + Q(1, 12))
        direct = -2 * l * (-1) ** l * delta
        assert direct == (Q(1, 40) if l == 1 else -l * h[l])
        if l <= 3:
            assert delta == (Q(1, 80), Q(0), Q(-323, 32432400))[l - 1]
            print("relative shifts over (pi n)^", 2 * l, delta, "tracked", direct)
    print("Bernoulli calculation and logarithm agree", len(h) - 1, "orders")


def profile():
    (q,) = rows("edge_moments.log", "L1 and L2 ")
    l1, b, c = map(Q, q)
    assert l1 == Q(1, 10)
    p2 = [
        (16 * atan(5, 24) - 4 * atan(239, 9)) ** 2,
        (16 * atan(5, 25) - 4 * atan(239, 10)) ** 2,
    ]
    l2 = sorted(b + c * u for u in p2)
    (row,) = rows("edge_six.log", "L3 times 10^20 ")
    l3 = [Q(int(x), 10**20) for x in row]
    assert Q(3367286, 10**9) < l2[0] < l2[1] < Q(3367287, 10**9)
    assert Q(48427, 10**9) < l3[0] < l3[1] < Q(82366, 10**9)
    # Pair sums of the inverse powers of the planar zeros.
    s1 = l1 / 4
    s2 = [s1**2 - x / 8 for x in reversed(l2)]
    s3 = sorted(3 * (z - l1 * y + l1**3 / 3) / 64 for y in l2 for z in l3)
    assert s1 == Q(1, 40) and s2[0] > 0 and s3[0] > Q(21, 10**7)
    print("profile pair power 2", s1)
    for j, values in enumerate((s2, s3), start=2):
        print(
            "profile pair power",
            2 * j,
            "times 10^20",
            floor(min(values) * 10**20),
            ceil(max(values) * 10**20),
        )
    # The improved h=2 count bounds the absolute joined integral.
    r = Q(1, 3)
    lower = sum(
        y * r**k * Q(1, 2 ** (k - i) * factorial(k - i))
        for k in range(1, 8)
        for i, y in ((0, Q(1)), (2, s1), (4, l2[1] / 16), (6, l3[1] / 64))
        if i <= k
    )
    t = 59 * r / 2
    tail = Q(120, 59**2) * t**8 / factorial(11) / (1 - t / 12)
    assert lower < Q(1, 5) and tail < Q(1, 2)
    # The logarithmic chord majorant uses 2 < exp(1) < 11/4.
    upper = Q(59, 4) * (Q(11, 4) + Q(1, 5 * 2**5)) / 29**5
    assert upper < Q(21, 10**7)
    print("zero-free radius", r, "tail at degree 8", tail)
    print("radius 29 sixth tail below", upper, "<", Q(21, 10**7))
    # cos(75 degrees)^2 = (2-sqrt(3))/4 > 1/16.
    assert Q(7, 4) ** 2 > 3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    global_moments()
    theta_moments()
    profile()
