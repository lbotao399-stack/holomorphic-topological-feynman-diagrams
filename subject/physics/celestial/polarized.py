"""Check the single-pole gluon projection via longitudinal trees and the OPE recurrence."""

import sys
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[3] / "explore/line-defects/higher_f")
)
from coefficients import coefficient, one


def reach(edges):
    seen = {0}
    while True:
        bigger = seen | {
            x for edge in edges if any(v in seen for v in edge) for x in edge
        }
        if bigger == seen:
            return len(seen)
        seen = bigger


def selection():
    # One spoke on every vertex after the transverse test. One spare A on each B vertex.
    # A bijection from those spare A's to internal B's and the ghost.
    for n in range(2, 9):
        connected = total = 0
        for count in range(n):
            gauge = n - count
            for targets in permutations(range(gauge)):
                edges = [(i, v) for i, v in enumerate(targets) if v]
                for cycle in permutations(range(gauge, n)):
                    all_edges = edges + list(enumerate(cycle, gauge))
                    total += 1
                    if reach(all_edges) == n:
                        connected += 1
                        assert not count
                        order = [0]
                        while targets[order[-1]]:
                            order.append(targets[order[-1]])
                        assert sorted(order) == list(range(n))
        assert connected == factorial(n - 1)
        print(
            "m", n - 1, "post-spoke labelled assignments", total, "connected", connected
        )
    # Axion vertices: maximum distinct spoke endpoints for each allowed count.
    tests = 0
    for m in range(1, 101):
        for axions in range(2, m // 2 + 1, 2):
            for matter in range(m + 1 - 2 * axions):
                gauge = m + 1 - 2 * axions - matter
                assert gauge + axions + matter < m + 1
                tests += 1
    print("Axion counts requiring a double spoke through m=100", tests)


def weak(n, length):
    if length == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in weak(n - i, length - 1):
            yield (i, *rest)


def expected(m, r, t):
    # Taylor coefficients of minus the determinant power times exp((P+Q).xi).
    value = Q()
    for j in range(m + 1):
        powers = (r[0] - m + j, r[1] - j, t[0] - j, t[1] - m + j)
        if min(powers) >= 0:
            denom = factorial(m) ** 3 * (m + 1)
            for p in powers:
                denom *= factorial(p)
            value -= Q((-1) ** j * comb(m, j), denom)
    return value


def check():
    cases = terms = 0
    for m in range(1, 9):
        bound = 3 if m <= 3 else 2 if m <= 5 else 1
        for level in range(bound + 1):
            for i in range(level + 1):
                words = [
                    tuple(zip(*w))
                    for w in product(weak(i, m + 1), weak(level - i, m + 1))
                ]
                for x, y in product(range(m + i + 1), range(m + level - i + 1)):
                    r = (x, y)
                    t = (m + i - x, m + level - i - y)
                    if min(sum(r), sum(t)) < m:
                        continue
                    target = expected(m, r, t)
                    for reverse in (False, True):
                        raw = sum(coefficient(r, t, word, reverse) for word in words)
                        assert (
                            raw
                            / (
                                factorial(x)
                                * factorial(y)
                                * factorial(t[0])
                                * factorial(t[1])
                            )
                            == target
                        )
                        terms += len(words)
                        cases += 1
                coefficient.cache_clear()
                one.cache_clear()
        print("m", m, "total output level through", bound)
    print("Recurrence terms", terms, "coherent coefficients in both step orders", cases)


def colour():
    # Sl2 basis (e,h,f), X = K(h, -), the source metric retained symbolically by ratios.
    # F_ef / K_ef = K(h,h)/K(e,f)=2 by invariance. Work in the integral adjoint action.
    commutators = {(0, 1): (0, -2), (1, 2): (2, -2), (0, 2): (1, 1)}
    commutators.update({(j, i): (k, -v) for (i, j), (k, v) in commutators.items()})
    h = {i: commutators.get((i, 1), (i, 0))[1] for i in range(3)}
    assert h == {0: -2, 1: 0, 2: 2}
    for eigenvalue in (-2, 2):
        coeff = [Q(eigenvalue**m, factorial(m) ** 3 * (m + 1)) for m in range(33)]
        for m in range(1, len(coeff)):
            assert m * m * (m + 1) * coeff[m] == eigenvalue * coeff[m - 1]
    print("Right bracket with h:", list(h.values()), "hypergeometric recurrence", 64)


if __name__ == "__main__":
    selection()
    check()
    colour()
