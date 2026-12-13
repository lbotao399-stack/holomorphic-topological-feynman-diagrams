"""Exact box integrals by direct primitives and the split logarithm formula."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial as fac, comb, prod
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import residual

LIMITS = (1, 2, 5)


@cache
def harmonic(n):
    return sum((Q(1, j) for j in range(1, n + 1)), Q())


def direct(q, n):
    # For the not yet integrated variables, R is their sum plus 'shift'.
    # States carry R^power (log R)^log times the remaining separate powers.
    states = {(0, -q, 0): Q(1)}
    for t, endpoint in zip(n, LIMITS):
        out = defaultdict(Q)
        for (shift, power, log), v in states.items():
            for i in range(t):
                # s^(t-1)=(R-(R-s))^(t-1). The factor R-s is constant here.
                a = t - 1 - i
                k = power + i + 1
                w = v * comb(t - 1, i) * (-1) ** a
                if k == 0:
                    assert not log
                    prim = [(1, w)]
                elif log:
                    assert k > 0
                    prim = [(1, w / k), (0, -w / k**2)]
                else:
                    prim = [(0, w / k)]
                for m, x in prim:
                    out[shift, k + a, m] -= x
                    for u in range(a + 1):
                        out[shift + endpoint, k + u, m] += x * comb(a, u) * (-endpoint) ** (a - u)
        states = {key: v for key, v in out.items() if v}
    result = defaultdict(Q)
    for (shift, power, log), v in states.items():
        if not shift:
            assert power > 0
            continue
        result[shift if log else 0] += v * Q(shift) ** power
    return {k: v for k, v in result.items() if v}


def laplace(q, n):
    M = sum(n) - q
    scale = Q(prod(fac(i - 1) for i in n), fac(q - 1))
    assert M > 0
    constant = Q()
    log = {}
    pole = Q()
    for mask in range(1, 8):
        selected = [i for i in range(3) if mask >> i & 1]
        shift = sum(LIMITS[i] for i in selected)
        coeff = scale * (-1) ** len(selected)
        residue = Q()
        for js in product(*(range(n[i]) for i in selected)):
            k = sum(js) - M
            term = coeff * Q(shift) ** (-k)
            for i, j in zip(selected, js):
                term *= Q(LIMITS[i] ** j, fac(j))
            if k > 0:
                constant += term * fac(k - 1)
            else:
                term *= Q((-1) ** (-k), fac(-k))
                residue += term
                constant += term * (harmonic(-k) - harmonic(q - 1))
        only = Q()
        for i in selected:
            if M >= n[i]:
                only += Q((-1) ** (n[i] - 1) * comb(M - 1, n[i] - 1) * LIMITS[i] ** M, fac(M))
        assert residue == coeff * (-1) ** M * only
        pole += residue
        if residue:
            log[shift] = -residue
    assert not pole
    if constant:
        log[0] = constant
    return log


def test(q):
    tested = orders = logarithms = monomials = 0
    for n in product(range(1, q), repeat=3):
        M = sum(n) - q
        if M <= 0:
            continue
        a = direct(q, n)
        b = laplace(q, n)
        assert a == b, (q, n, a, b)
        tested += 1
        logarithms += sum(k > 0 for k in b)
        # All exponents of all three potential endpoint variables.
        for i in range(M + 1):
            for j in range(M + 1 - i):
                r = (i, j, M - i - j)
                monomials += 1
                coeff = prod(
                    sum((-1) ** h * comb(x, h) for h in range(min(x + 1, t))) for x, t in zip(r, n)
                )
                assert not coeff or max(r) == M
        # Every possible original choice of integer arm powers for these n.
        for powers in product(*(range(q - i, q) for i in n)):
            s = sum(powers)
            if s >= 2 * q:
                continue
            orders += 1
            degree = (
                5 * q - s - 9 + 3 * (q - s) + 4 * (sum(a + i - q for a, i in zip(powers, n)) - M)
            )
            assert degree == -9
    return dict(
        boxes=tested,
        nonzero_logarithms=logarithms,
        monomial_tests=monomials,
        power_combinations=orders,
    )


def run():
    cores = {}
    for name in ("V8_2", "V8_3", "V8_4"):
        U = residual.kirchhoff(name)
        x, y, z = residual.X[:3]
        A = U.derivative(0).derivative(1)
        rem = U - A * (x * y + y * z + z * x)
        B, C, D = [rem.derivative(i) for i in range(3)]
        shifted = [(B + C + D - 2 * v) // 2 for v in (B, C, D)]
        assert A * U == sum(
            (A * m + a) * (A * n + b)
            for (m, a), (n, b) in [
                ((x, shifted[0]), (y, shifted[1])),
                ((x, shifted[0]), (z, shifted[2])),
                ((y, shifted[1]), (z, shifted[2])),
            ]
        )
        for p, k in zip([A] + shifted, [3, 4, 4, 4]):
            assert all(sum(m) == k and sum(m[:3]) == 0 and v == 1 for m, v in p.terms())
        cores[name] = dict(tree_terms=len(U), A_terms=len(A), shifted_terms=list(map(len, shifted)))
    levels = {q: test(q) for q in range(2, 10)}
    totals = {key: sum(w[key] for w in levels.values()) for key in levels[2]}
    return dict(endpoints=LIMITS, cores=cores, levels=levels, totals=totals)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
