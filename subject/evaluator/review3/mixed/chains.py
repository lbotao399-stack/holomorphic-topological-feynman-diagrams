"""Independent simplex integrals for the separate T=0 series-chain helper."""

import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "code"))

from htk.fibres import integrate_fibre
from htk.graph import Graph
from htk.series import SeriesReduction


def polygons():
    count = 0
    resistance = F(7, 3)
    for n in range(2, 6):
        base = [(i, (i + 1) % n) for i in range(n)]
        lam = [[int(i == j) for j in range(n - 1)] for i in range(n - 1)]
        for reverse in ((), (0,), (n - 1,), (0, n - 1)):
            edges = [e[::-1] if i in reverse else e for i, e in enumerate(base)]
            reduction = SeriesReduction(Graph(n, edges), lam)
            for p, r in ((0, 0), (1, 2), (3, 1)):
                # x is the last time fraction. The last and first currents
                # in component 0 are x-1 and x. Integrate the remaining
                # fractions first, with volume (1-x)^(n-2)/(n-2)!.
                parity = (
                    (n - 1) * (1 + len(reverse))
                    + p
                    + p * int(n - 1 in reverse)
                    + r * int(0 in reverse)
                )
                expected = (
                    F(
                        (-1) ** parity * factorial(r) * factorial(p + n - 2),
                        factorial(n - 2) * factorial(p + r + n - 1),
                    )
                    / resistance
                )
                word = {(n - 1, 0): p, (0, 0): r}
                got = integrate_fibre(reduction, [resistance], word)
                assert got.value == expected, (edges, word, got.value, expected)
                assert got.degree == p + r and got.simplex_dimensions == (n - 1,)
                count += 1
    print(f"oriented polygons: {count} beta integrals, lengths 2..5")


def theta():
    # Two independently subdivided paths and a direct edge, all 0 -> 3.
    edges = [(0, 1), (1, 3), (0, 2), (2, 3), (0, 3)]
    graph = Graph(4, edges)
    lam = [[0, 0], [1, 0], [0, 1]]
    a, b, c = F(4, 3), F(5, 4), F(7, 2)
    u = a * b + a * c + b * c
    cases = 0
    for gauge in range(3):
        reduction = SeriesReduction(graph, lam, gauge=gauge)
        assert [chain.edges for chain in reduction.chains] == [(0, 1), (2, 3), (4,)]
        for p, q in ((0, 0), (0, 1), (2, 1), (2, 3)):
            # The two relevant currents are (b*c/u)*(1-y) and
            # (a*c/u)*(1-x), where x and y are the first fractions.
            expected = (
                a
                * b
                / (c * u**2)
                * (b * c / u) ** (1 + p)
                * (a * c / u) ** (1 + q)
                / ((p + 2) * (q + 2))
            )
            result = integrate_fibre(reduction, [a, b, c], {(0, 1): p, (2, 0): q})
            assert result.value == expected, (gauge, p, q, result.value, expected)
            assert result.degree == 2 + p + q and result.simplex_dimensions == (1, 1, 0)
            cases += 1
    print(f"two-loop theta: {cases} product integrals, all three gauges")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    polygons()
    theta()
