"""Low-order checks of the three-sided recursion, including every two-loop insertion."""

from itertools import combinations
from fractions import Fraction as F
from math import factorial, prod, comb
import json
from pathlib import Path
from tri import tri, diags, orientation


def rising(a, k):
    return prod(a + i for i in range(k))


def beta(a, b, i, j):
    return F(rising(a, i) * rising(b, j), rising(a + b, i + j))


def moment(r):
    a, b, c, d, e = r
    ans = F(0)
    for i in range(a + 1):
        for j in range(b + 1):
            u = beta(F(1, 2), 3, i + j, sum(r) - i - j)
            t = beta(1, 1, i + d, j + e)
            k = beta(F(1, 2), F(5, 2), c, d + e)
            s = F(
                2 * factorial(a - i) * factorial(b - j) * factorial(c + d + e),
                factorial(2 + sum(r) - i - j),
            )
            ans += comb(a, i) * comb(b, j) * u * t * k * s
    return ans


def elementary(k):
    return sum(moment([k * int(i == j) for i in range(5)]) for j in range(5))


def run():
    cells = tri(2)
    (T,) = [t for t in cells if sum(0 in e for e in diags(t)) == 1]
    assert orientation(T) == -1
    M = moment([0] * 5)
    S = elementary(2)
    F4 = elementary(4)
    S22 = sum(moment([2 * int(i in pair) for i in range(5)]) for pair in combinations(range(5), 2))
    assert M == elementary(1) == 1 and S == F(475, 1134)
    A2 = -M / 40
    four = tuple(
        map(
            F, json.loads((Path(__file__).resolve().parent / "periods.json").read_bytes())["total"]
        )
    )
    A4 = (four[0] - S * A2 / 20) / 4, four[1] / 4
    k2 = A2 - F(1, 8)
    k4 = A4[0] - A2 / 8 + F(1, 384), A4[1]
    assert k2 == -F(3, 20) and k4 == (F(4216, 212625), -F(130727, 92897280))
    here = Path(__file__).resolve().parent
    decorated = json.loads((here / "periods2.json").read_bytes())
    support = json.loads((here / "square.json").read_bytes())
    assert support["sha256"] == decorated["input_sha256"]
    assert support["support"] == decorated["support"]
    four2 = tuple(map(F, decorated["total"]))
    A6_known = tuple(
        (A2 * four2[i] - A4[i] * F4 / 20 - (i == 0) * A2**2 * S22 / 20) / 6 for i in (0, 1)
    )
    k6_known = (
        A6_known[0] - A4[0] / 8 + A2 / 384 - F(1, 46080),
        A6_known[1] - A4[1] / 8,
    )
    assert k6_known == (
        -F(3261482016059593, 1482902733312000000),
        F(101866583257931, 482061079019520000),
    )

    def arch(n):
        return 4 * sum(
            F((-1) ** j, (2 * j + 1) * a ** (2 * j + 1)) for a in (2, 3) for j in range(n)
        )

    def endpoint(n):
        return k6_known[0] + k6_known[1] * arch(n) ** 2

    assert F(-113799, 10**9) < endpoint(20) < endpoint(21) < F(-113798, 10**9)
    return dict(
        triangle=T,
        two_one=str(-M / 20),
        two_square=str(-S / 20),
        two_four=str(-F4 / 20),
        two_pair=str(-S22 / 20),
        A2=str(A2),
        A4=list(map(str, A4)),
        k2=str(k2),
        k4=list(map(str, k4)),
        four_square=list(map(str, four2)),
        A6_minus_T6_over_six=list(map(str, A6_known)),
        k6_minus_T6_over_six=list(map(str, k6_known)),
        floor_10_9_k6_minus_T6_over_six=endpoint(20) * 10**9 // 1,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
