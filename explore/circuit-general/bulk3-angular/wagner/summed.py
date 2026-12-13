"""Prepare plane rows over a common integer denominator before Stokes reduction."""

from collections import defaultdict
from fractions import Fraction
from math import lcm
from flint import fmpq as Q

from blocks import check
from integrate_z5 import divisions, integrate


def prepare(rows):
    """Apply the first rational divisions in Z and the reflected cubic relation."""
    denominator = lcm(*(int(Q(t[-1]).q) for t in rows))
    collected = defaultdict(int)
    for i, j, k, l, r, n, p, q, f, c in rows:
        if divisions.cache_info().currsize > 1200:
            divisions.cache_clear()
        scaled = Q(c) * denominator
        check(scaled.q == 1, "Common denominator")
        v = int(scaled)
        for key, w in divisions(i, j, k, l, r):
            collected[key + (n, p, q, f)] += v * w
    divisions.cache_clear()
    # Reflection about 1/2 sends F to -F and preserves the area element.
    reflected = collected.pop((0, 0, 0, -1, 1, 3, 0, 0, ""), 0)
    if reflected:
        collected[0, 0, -1, 0, 1, 3, 0, 0, ""] -= reflected
    terms = []
    for key, v in collected.items():
        if not v:
            continue
        check(divisions(*key[:5]) == ((key[:5], 1),), "Rational normal form")
        terms.append((*key, Fraction(v, denominator)))
    return terms, Fraction(reflected, denominator)


def evaluate(rows, receipt):
    terms, reflected = prepare(rows)
    result = integrate(terms, tangent=True, receipt=receipt)
    if reflected:
        receipt["reflected_cubic"] = str(reflected)
    return result
