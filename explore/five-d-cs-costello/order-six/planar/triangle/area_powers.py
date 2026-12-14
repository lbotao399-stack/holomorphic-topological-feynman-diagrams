"""Conditional area tests and the correlated 55-mark interval."""

from fractions import Fraction as F
from math import ceil, comb, factorial, floor, prod
from radial_ratio import read, arc
import json


def rise(x, k):
    return prod(x + i for i in range(k))


def envelopes(n, j):
    d = rise(n + 1, j)
    u = factorial(j)
    derivative = (n + 2 - j) * factorial(j - 1) - F(d, (2 * n + 1) ** (j - 1))
    shift = n + 3 if derivative >= 0 else n + F(7, 2)
    return (
        (2 * u + F(d, (2 * n + 1) ** (j - 1))) / rise(shift, j),
        F(d + 2 * u, rise(n + 3, j)),
    )


def check():
    count = 0
    # Each power in the expansion of (1-rho*(1-m))^(-(n+1)/2)
    # tilts the beta parameters to 1/2, n+3+k.
    for n in range(1, 17):
        for j in range(2, 17):
            a, b = envelopes(n, j)
            lo = [
                F(comb(j, i) * factorial(j - i), rise(n + 3, j - i)) * 2 * F(1, 2) ** i
                for i in range(j + 1)
            ]
            hi = [
                F(comb(j, i) * factorial(j - i), rise(n + 3, j - i))
                for i in range(j + 1)
            ]
            d = F(rise(n + 1, j), rise(n + 3, j))
            lo[0] += d / (2 * n + 1) ** (j - 1)
            hi[0] += d + hi[0]
            for k in (0, 1, 2, 7, 32, 128):
                w = [
                    rise(F(1, 2), i) * rise(n + 3 + k, j - i) / rise(n + k + F(7, 2), j)
                    for i in range(j + 1)
                ]
                lower, upper = (
                    sum(x * y for x, y in zip(row, w, strict=True)) for row in (lo, hi)
                )
                assert a < lower <= upper < b
                if k == 0:
                    assert upper == (
                        rise(n + 1, j) + factorial(j) + rise(F(3, 2), j)
                    ) / rise(n + F(7, 2), j)
                count += 1
    return count


def endpoint(pi):
    def pair(seq):
        a, b = map(F, seq)
        return a + b * pi**2

    def term(k):
        a, l, b = read("terminal31")[k]["one_log2_pi2"]
        assert F(l) == 0
        return pair([a, b])

    fixed = read("fixed_marked")
    turn = read("turn_joint")
    raw = read("chain_state")["chains"][1]
    assert raw["multiple_count"] == 12 and raw["size"] == 4
    remainder = F(raw["multiple"][0] + 6 * raw["side_changes"]["3"][0], 10**24)
    known_bare = (
        3 * F(fixed["moments"][1]["single_displays"]["bare"])
        + 6 * pair(turn["moments"][1]["positive_single"])
        + 3 * term("bare")
    )
    known_inserted = F(fixed["D4_S2"]) + pair(turn["D4_S2"]) + 3 * term("S2")
    m = read("marked")
    low = read("low")
    A = pair(low["A4"])
    bare = 4 * A + F(m["S2"]) / 40
    C = A * F(m["S4"]) / 6 + F(m["S22"]) / 9600 - A / 8 - F(1, 15360) - F(1, 46080)
    H = pair(low["k6_minus_T6_over_six"])
    area = read("angular_affine")["corrections_per_copy"]
    six = F(read("ternary")["six_over_six"])
    out = []
    for sign, r, x, y in zip(
        (-1, 1), (F(1, 12), F(207, 200)), envelopes(3, 2), area, strict=True
    ):
        assert (x - r) * sign < 0
        V = (
            known_inserted
            + r * (bare - known_bare)
            + (x - r) * remainder
            + F(3 * y, 10**12)
        )
        out.append((V, C - V / 240, 6 * (H - C) + V / 40, C - V / 240 - sign * six))
    return out


def run():
    low = 16 * arc(5, 12) - 4 * arc(239, 5)
    high = 16 * arc(5, 13) - 4 * arc(239, 4)
    assert low < high
    values = endpoint(low) + endpoint(high)
    result = {
        "tilt_tests": check(),
        "chain4": list(map(str, envelopes(3, 2))),
        "units": "1e-12",
    }
    for name, x in zip(
        ("insertion", "offset", "D6_minus_T6", "top"), zip(*values), strict=True
    ):
        result[name] = [floor(min(x) * 10**12), ceil(max(x) * 10**12)]
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
