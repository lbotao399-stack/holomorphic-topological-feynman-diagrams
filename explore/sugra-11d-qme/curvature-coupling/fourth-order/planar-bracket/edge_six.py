"""Transport the signed 97-disk enclosure to the scalar six-loop contact."""

import json
import sys
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from edge_moments import atan, disk


def main():
    phases = json.loads((disk.parent.parent / "cartan/loop_split.json").read_text())[
        "phase"
    ]
    endpoints = [Q(z, 10**20) for z in phases["T20"]]
    assert endpoints[0] < endpoints[1] < 0
    low = json.loads((disk / "low.json").read_text())
    terms = (here / "edge_moments.log").read_text().splitlines()

    def row(s):
        (a,) = [
            t.removeprefix(s + " ")
            for t in terms
            if t.startswith(s + " ") and not t.startswith(s + " +")
        ]
        return list(map(Q, a.split()))

    lo = (16 * atan(5, 24) - 4 * atan(239, 9)) ** 2
    hi = (16 * atan(5, 25) - 4 * atan(239, 10)) ** 2
    base = [Q(z) for z in low["A6_minus_T6_over_six"]]
    e2 = row("E2")
    vals = {}

    def record(s, x):
        vals.setdefault(s, []).append(x)

    for p in (lo, hi):

        def at(u, p=p):
            a, b = u
            return a + b * p

        l1 = e2[0]
        l2 = at(row("L1 and L2")[1:])
        B = at(row("E6 + 2T6"))
        C = at(base)
        d = l2 * e2[2] / 3
        f = l1**2 * e2[3] / 3
        g = -4 * l1 * at(row("E4")[2:]) / 3
        assert d > 0 and f > 0 and g > 0 and C < 0 and B < 0
        K = d + f + g
        assert K == -16 * B / 3 - 64 * C
        record("2-loop single fourth power", d)
        record("2-loop two squares", f)
        record("4-loop one square", g)
        record("lower insertions", K)
        for T in endpoints:
            A = T / 6 + C
            L = -64 * A
            E = B - 2 * T
            W = 16 * E / 3
            assert L == W + K and L > 0 and E > 0 and A < 0
            assert Q(9, 100) * L < W < Q(47, 100) * L
            assert Q(29, 100) * l1**3 < 6 * L < Q(1, 2) * l1**3
            assert L * l1 < l2 * l2
            assert (L - l1 * l2 + l1**3 / 3) > 0
            assert Q(38, 10000) < -5040 * A < Q(65, 10000)
            for name, x in (
                ("T6", T),
                ("A6", A),
                ("E6", E),
                ("bare contribution", W),
                ("L3", L),
                ("bare fraction", W / L),
                ("fraction of exponentiation", 6 * L / l1**3),
                ("log sixth", -L + l1 * l2 - l1**3 / 3),
                ("fixed e sixth", L / 4096),
                ("fraction of e zero first", -5040 * A),
            ):
                record(name, x)
    for s, w in vals.items():
        print(s, "times 10^20", floor(min(w) * 10**20), ceil(max(w) * 10**20))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
