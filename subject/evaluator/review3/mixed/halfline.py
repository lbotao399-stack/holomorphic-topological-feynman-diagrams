"""Literal x >= 0 integration with projected sources and nonzero wall heights."""

from collections import defaultdict
from itertools import product

import sympy as sp
from forms import api, number, raw, request


def projected(t, eta, p, q, kappa):
    # Edges 0 -> 1 and 2 -> 0. The coordinate x at vertex 0 is free.
    x = sp.Symbol("x")
    y, z = sp.Rational(1, 4), sp.Rational(2, 3)
    a, b = map(number, t)
    rate = 1 / a + 1 / b
    shift = -(y**2) / a - z**2 / b
    chi = (-1) ** (1 + p) * eta[0] * eta[1]
    value, erf, endpoint = (defaultdict(int) for _ in range(3))
    terms = 0
    for s, r in product((1, -1), repeat=2):
        first = (x - s * y) / a
        last = (z - r * x) / b
        insert = first**p * last**q
        # Coefficient after dx is removed, with open slots dt0, dt1, dy, dz.
        row = {1: -r * first, 2: -last, 4: -s * r, 8: 1}
        image = (eta[0] if s < 0 else 1) * (eta[1] if r < 0 else 1)
        for branch in (1, -1):
            weight = image * sp.Rational(1 if branch == 1 else -chi, 2)
            linear = s * y / a + r * z / b + sp.I * branch * kappa
            phi = sp.expand(shift + linear**2 / rate)
            assert linear.as_real_imag()[0] != 0
            sign = sp.sign(linear.as_real_imag()[0])
            # The normal coefficient multiplies exp(phi)/sqrt(rate)
            # times (1+erf(linear/sqrt(rate))). Endpoint multiplies
            # exp(shift)/sqrt(pi). Integrate by parts on x >= 0.
            normal = [sp.Rational(1, 2), linear / (2 * rate)]
            end = [0, 1 / (2 * rate)]
            for j in range(2, p + q + 2):
                for seq in (normal, end):
                    seq.append(
                        sp.expand((linear * seq[-1] + sp.Rational(j - 1, 2) * seq[-2]) / rate)
                    )
            for mask, v in row.items():
                poly = sp.Poly(weight * v * insert, x)
                c = sp.expand(sum(normal[m] * coef for (m,), coef in poly.terms()))
                d = sp.expand(sum(end[m] * coef for (m,), coef in poly.terms()))
                terms += int(bool(c)) + int(bool(d))
                value[(a * b * rate,), phi, mask] += c
                erf[sign * linear, mask] += sign * c
                endpoint[mask] += d
    assert all(sp.expand(c) == 0 for c in erf.values())
    assert all(sp.expand(c) == 0 for c in endpoint.values())
    return {key: sp.expand(c) for key, c in value.items() if sp.expand(c)}, terms


def compare():
    cases = nonzero = entries = terms = 0
    times = (sp.Rational(3, 2), sp.Rational(5, 4))
    for eta, p, q, k in product(
        product((1, -1), repeat=2), range(3), (0, 2), (0, sp.Rational(2, 3))
    ):
        d = {
            "kind": "real",
            "fixed": {2: sp.Rational(2, 3), 1: sp.Rational(1, 4)},
            "source": {0: k},
            "eta": eta,
        }
        kw = request([(0, 1), (2, 0)], [d], "fibre", t=times, word={(0, 0): p, (1, 0): q})
        expected, count = projected(times, eta, p, q, k)
        assert raw(api.evaluate(**kw)) == expected, (eta, p, q, k)
        cases += 1
        nonzero += bool(expected)
        entries += len(expected)
        terms += count
    assert cases == 48 and nonzero == 36
    print(f"direct half-line: {cases} cases, {nonzero} nonzero, {entries} coefficient entries")
    print(f"endpoint and erf contributions: {terms} nonzero before collecting, 0 after")


if __name__ == "__main__":
    compare()
