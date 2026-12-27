"""Two independent planar recursions and their constraint on bare six-loop integrals."""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import reduced as heat

disk = here.parents[3] / "five-d-cs-costello/order-six/planar/triangle"


def theta():
    sums = [Q()] * 4
    for shape, sgn in zip(heat.SHAPES, (1, -1), strict=True):
        phases = list(heat.signed_powers(shape))
        for j in range(4):
            b, *_ = heat.derivatives(shape, j)
            q = [z**2 for z in b]
            W = [
                1,
                sum(q),
                sum(z * z for z in q),
                sum(x * y for x, y in combinations(q, 2)),
            ]
            hits = 0
            for z, _, deriv in phases[16 * j : 16 * j + 16]:
                if z.is_constant() and z:
                    assert z in (1, -1)
                    hits += 1
                    vals = [Q(str(heat.integral(shape, w * deriv))) for w in W]
                    print("theta", shape, j, *vals)
                    for i, v in enumerate(vals):
                        sums[i] += sgn * v
            assert hits == int(sgn == 1 or j < 2)
    return sums


def four():
    lines = (here / "edge_four.log").read_text().splitlines()
    rows = [s.split() for s in lines if s.startswith("moment ")]
    outputs = []
    for d in ("30", "38"):
        cases = [r for r in rows if r[2] == d]
        assert [int(r[1]) for r in cases] == [3, 12, 18, 24, 27]
        outputs.extend(sum(Q(r[i]) for r in cases) for i in (-2, -1))
        print("scalar powers", d, "settings", sum(int(r[6]) for r in cases))
    assert outputs == list(map(Q, lines[-1].split()[1:]))
    return outputs


def atan(z, n):
    return sum(Q((-1) ** i, (2 * i + 1) * z ** (2 * i + 1)) for i in range(n))


def main():
    lo = (16 * atan(5, 24) - 4 * atan(239, 9)) ** 2
    hi = (16 * atan(5, 25) - 4 * atan(239, 10)) ** 2
    assert 9 < lo < hi < 10
    E2 = theta()
    E4 = four()
    low = json.loads((disk / "low.json").read_text())
    T2 = [Q(low["two_" + s]) for s in ("one", "square", "four", "pair")]
    T4 = [
        Q(v)
        for fname in ("periods.json", "periods2.json")
        for v in json.loads((disk / fname).read_text())["total"]
    ]
    A2 = T2[0] / 2
    A4 = [(T4[i] + (i == 0) * A2 * T2[1]) / 4 for i in range(2)]
    assert A2 == Q(low["A2"]) and A4 == list(map(Q, low["A4"]))
    L1 = E2[0]
    L2 = [((i == 0) * L1 * E2[1] - 4 * E4[i]) / 2 for i in range(2)]
    assert L1 == -4 * A2 and L2 == [16 * t for t in A4]
    print("E2", *E2)
    print("E4", *E4)
    print("L1 and L2", L1, *L2)
    print("fixed e response", *(x / 256 for x in L2))
    print("response ratio", *(x / L1**2 for x in L2))
    print("log response", L2[0] / 256 - Q(1, 51200), L2[1] / 256)
    D2 = [x + 2 * y for x, y in zip(E2, T2, strict=True)]
    D4 = [x + 2 * y for x, y in zip(E4, T4, strict=True)]
    assert D2[0] == 0 and D4[:2] == [-A2 * D2[1], 0] == [Q(493, 64864800), 0]
    D6 = [-A2 * D4[2 + i] - A4[i] * D2[2] - (i == 0) * A2**2 * D2[3] for i in range(2)]
    # Independently eliminate A6 using its previously archived lower-order terms.
    known = list(map(Q, low["A6_minus_T6_over_six"]))
    for i in range(2):
        assert (
            -192 * known[i]
            - L2[i] * E2[2]
            - (i == 0) * L1**2 * E2[3]
            + 4 * L1 * E4[i + 2]
        ) == 16 * D6[i]
    print("E2 + 2T2", *D2)
    print("E4 + 2T4", *D4)
    print("E6 + 2T6", *D6)
    for p in (lo, hi):
        assert E4[0] + p * E4[1] < 0 and E4[2] + p * E4[3] < 0
        ratio = (L2[0] + p * L2[1]) / L1**2
        assert Q(1, 3) < ratio < Q(337, 1000) < Q(1, 2)
        assert -333 < 10**10 * (D6[0] + p * D6[1]) < -332
        assert D4[2] + p * D4[3] > 0
    print("strict bounds 1/3 < ratio < 337/1000 and -333 < 10^10 (E6 + 2T6) < -332")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
