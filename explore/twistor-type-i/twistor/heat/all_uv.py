"""Triangle with higher endpoint derivatives, exact check of the uniform series."""

from fractions import Fraction
from math import comb
import json


def moment(r):
    def delta(n):
        return Fraction(2, 3) ** n - Fraction(1, 2) ** n

    return (
        Fraction(1, 2 * (r + 2) * (r + 3))
        - delta(r + 1) / ((r + 1) * (r + 2))
        + delta(r + 2) / ((r + 2) * (r + 3))
    )


def check(r):
    n = 256 + 10 * r
    q = r + 4
    # Integrate (1-u)*(2-v)^r*(u+v)^j with u=1-x and v=1-y.
    a = [Fraction(1, (i + 1) * (i + 2)) for i in range(n)]
    b = [
        sum(
            Fraction(comb(r, j) * (-1) ** j * 2 ** (r - j), i + j + 1)
            for j in range(r + 1)
        )
        for i in range(n)
    ]
    assert a[0] * b[0] == Fraction(2 ** (r + 1) - 1, 2 * (r + 1))
    lower = Fraction(0)
    tail = Fraction(1)
    for j in range(n):
        weight = Fraction(comb(q + j - 1, j), 3 ** (q + j))
        lower += weight * sum(comb(j, h) * a[h] * b[j - h] for h in range(j + 1))
        tail -= 2**j * weight
    upper = lower + tail * a[0] * b[0]
    value = moment(r)
    assert lower < value < upper
    scale = Fraction(r, 2)
    assert scale * (upper - lower) < Fraction(1, 10**25)
    p = 10**22
    lo = (scale * lower * p).__floor__()
    hi = (scale * upper * p).__floor__()
    assert lo == hi
    return dict(
        derivative=r,
        terms=n,
        coefficient_times_pi_cubed=str(-scale * value),
        floor_abs_times_pi_cubed_1e22=lo,
    )


if __name__ == "__main__":
    print(json.dumps([check(r) for r in [1, 2, 3, 7, 16, 32]], indent=2))
