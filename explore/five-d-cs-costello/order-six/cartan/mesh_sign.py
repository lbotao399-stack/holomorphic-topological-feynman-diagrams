"""Rational transport of the certified upper bound, rank coefficients and odd moments."""

from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path
import json

here = Path(__file__).resolve().parent
scale = 10**20


def read(stem):
    return json.loads((here / f"{stem}.json").read_text())


def pi_interval():
    def alt(x, n):
        return sum(Q((-1) ** j, (2 * j + 1) * x ** (2 * j + 1)) for j in range(n))

    # 4 atan(1/5) - atan(1/239) = pi/4.
    l, u = 314159265358979323846, 314159265358979323847
    assert 16 * alt(5, 18) - 4 * alt(239, 5) > Q(l, scale)
    assert 16 * alt(5, 19) - 4 * alt(239, 4) < Q(u, scale)
    return Q(l, scale), Q(u, scale)


def leading(T, p):
    fourth = Q(4216, 212625) - Q(130727, 92897280) * p * p
    sixth = (
        T / 6
        - Q(3261482016059593, 1482902733312000000)
        + Q(101866583257931, 482061079019520000) * p * p
    )
    seventh = sixth + Q(50851, 40824000) - Q(130727, 1114767360) * p * p
    return fourth, sixth, seventh


def centered(T, p):
    fourth, sixth, _ = leading(T, p)
    a2 = -Q(1, 40)
    a4 = fourth + a2 / 8 - Q(1, 384)
    a6 = sixth + a4 / 8 - a2 / 384 + Q(1, 46080)
    return -2 * a2, 24 * a4, -720 * a6


def upper(value):
    lo, hi = pi_interval()
    _, x, y = leading(value, hi)
    # The coefficient of pi^2 in k7 is still positive.
    assert Q(101866583257931, 482061079019520000) > Q(130727, 1114767360)
    two, m4l, _ = centered(value, hi)
    _, m4h, _ = centered(value, lo)
    # Use separately the upper a4 and the upper k6 in a6.
    m6l = -720 * (x + m4h / 192 + Q(1, 15360) + Q(1, 46080))
    d0 = m4l - two**2
    d1 = two * m6l - m4h**2
    assert d0 > 0 and d1 > 0 and x < 0 and y < 0
    return dict(
        T20=ceil(scale * value),
        sixth20=ceil(scale * x),
        seventh20=ceil(scale * y),
        m4lo20=floor(scale * m4l),
        m4hi20=ceil(scale * m4h),
        m6lo20=floor(scale * m6l),
        even_det20=floor(scale * d0),
        odd_det20=floor(scale * d1),
    )


def total(rows, exponent, sign):
    ref = read("mesh_total")
    assert set(rows) == set(ref)
    for j, row in rows.items():
        assert all(row[field] == ref[j][field] for field in ("sha256", sign))
    return sum(row[exponent] for row in rows.values())


def base():
    rows = read("star_bl")
    a = total(rows, "upper14", "positive")
    u = total(rows, "upper96", "positive")
    # Strict negative bound on the disjoint set of 45 cut disks.
    cuts = 25381732263765
    l, _ = pi_interval()
    value = Q(u, 512 * 2**96) / l**3 - Q(cuts, scale)
    assert value <= Q(a, 10**14) - Q(cuts, scale) < 0
    return dict(positive14=a, positive96=u, cut20=-cuts, **upper(value))


if __name__ == "__main__":
    print(json.dumps(base(), indent=2))
