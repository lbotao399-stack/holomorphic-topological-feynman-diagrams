"""A convergent real series for the six-length dilogarithmic control."""

from math import comb
import json
from flint import arb, ctx, fmpq as Q

ctx.prec = 420


def primitive(t, end=False):
    a = arb(2).sqrt()
    upper, lower = 3 + 2 * a, 3 - 2 * a
    v = (
        arb(0)
        if end
        else (t**2 - t**-2) * ((1 + 6 * t + t * t) / (1 - t) ** 2).log() / 64
    )
    w = (1 / t - t) / 8 + 3 * a * ((t + lower) / (t + upper)).log() / 8
    z = (
        (
            -(-1 / (upper * t)).polylog(2)
            - arb.pi() ** 2 / 6
            - (upper * t).log() ** 2 / 2
        )
        + (-lower * t).polylog(2)
        - 2 * (arb.pi() ** 2 / 6 if end else t.polylog(2))
    ) / 16
    return v + w + z


def main():
    N = 300
    z = Q(2, 3)
    A = Q(0)
    B = Q(0)
    for k in range(N):
        c = comb(k + 2, 2)
        b = sum(Q(comb(k - j + 2, 2), j * 2**j) for j in range(1, k + 1))
        x = z ** (2 * k + 3) / (2 * k + 3)
        A += c * x
        B += x * (Q(2 * c, 2 * k + 3) - b - 2 * (k + 1))
    error = 12 * comb(N + 2, 2) * z ** (2 * N + 3) / (2 * N + 3)
    assert error * 10**100 < 1
    fact = 4 * arb.pi() / 3
    estimate = fact * (A * (arb(9) / 2).log() + B + arb(0, error))
    exact = fact * (primitive(arb(1), True) - primitive(arb(1) / 5))
    assert estimate.overlaps(exact)

    def code(x):
        return int((x * 10**90).floor().unique_fmpz())

    assert code(estimate) == code(exact)
    return dict(
        terms=N, tail_before_factor_below_power_of_ten=-100, floor_at_10_90=code(exact)
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
