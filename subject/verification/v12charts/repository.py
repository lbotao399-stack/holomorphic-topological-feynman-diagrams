"""Compare against the repository's boundary-message evaluator. No companion input."""

import sys
from fractions import Fraction
from pathlib import Path

from global_chart import Chart, forests
from moments import Moments, words
from network import llc_sign
from tables import LIMITS

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code"))
from htk import ForestMoments, Graph


def compare(n):
    count = nonzero = terms = beyond = 0
    limit = LIMITS[n - 1]
    for forest in sorted(forests(n), key=repr):
        chart = Chart(forest)
        assigned = [(3 + i, (i + 1) ** 2 + 1) for i in range(chart.k)]
        independent = Moments(chart, assigned)
        source = dict(zip(chart.roots, assigned, strict=True))
        source[n] = (-7, 11)
        engine = ForestMoments(Graph(n + 2, chart.edges), source, marked=(n, n + 1))
        positions = [chart.edges.index(e) for e in chart.external]
        for jets in words(len(chart.external), max(limit, 1)):
            p = independent.polynomial(jets) * llc_sign(n)
            expected = {
                tuple(map(int, key)): Fraction(int(c.p), int(c.q))
                for key, c in p.terms()
            }
            powers = {
                (positions[i], j): power
                for i, pair in enumerate(jets)
                for j, power in enumerate(pair)
                if power
            }
            computed = engine.source_polynomial(powers)
            assert expected == computed, (forest, jets, expected, computed)
            terms += len(expected)
            count += 1
            nonzero += bool(expected)
            beyond += sum(powers.values()) > limit
    print(
        f"n={n} forests={len(forests(n))} words={count} nonzero={nonzero} coefficients in lambda_A={terms} beyond table jet limit={beyond}",
        flush=True,
    )
    return count, nonzero, terms, beyond


if __name__ == "__main__":
    totals = tuple(map(sum, zip(*(compare(n) for n in range(1, 8)), strict=True)))
    print("totals (words, nonzero, coefficients, extra first jets) =", totals)
