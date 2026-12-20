"""Direct Wick shift of two fractional Miura factors using scalar jet tests.

The script differentiates each individual factor before multiplying. It uses
neither the commutator simplification nor the integral-kernel formula.
"""

from fractions import Fraction
from math import comb, factorial


def choose(a, k):
    v = Fraction(1)
    for i in range(k):
        v *= (a - i) / (i + 1)
    return v


def bell(jets, shift, order):
    # (D^ell) [exp(-F) D^k exp(F)] via the differentiated Bell recurrence.
    # Arrays are in increasing pole order for t=w-z. The input F^(j) is
    # replaced by jets[j] - shift*(j-1)!/t^j for each positive j.
    table = {(0, ell): [int(ell == 0)] for ell in range(order + 1)}
    for k in range(1, order + 1):
        for ell in range(order + 1 - k):
            row = [0] * (k + ell + 1)
            for i in range(1, k + 1):
                for h in range(ell + 1):
                    j = i + h
                    weight = comb(k - 1, i - 1) * comb(ell, h)
                    plain = weight * jets[j]
                    pole = -weight * shift * factorial(j - 1)
                    for n, value in enumerate(table[k - i, ell - h]):
                        if value:
                            row[n] += plain * value
                            row[n + j] += pole * value
            table[k, ell] = row
    return table


def residue(a, r, jets, order):
    s = (a + 1) * r
    left, right = jets
    first = bell(left, s, order)
    second = bell(right, -s, order)
    # Taylor coefficients of the normal-ordered screening at w divided by
    # its nonzero exponential at z.
    series = [Fraction(1)]
    for n in range(1, order + 1):
        series.append(
            sum(
                r * (left[j] - right[j]) * series[n - j] / factorial(j - 1)
                for j in range(1, n + 1)
            )
            / n
        )
    result = []
    nonzero = 0
    for n in range(order + 1):
        product = [Fraction(0)] * (n + 1)
        for j in range(n + 1):
            for k in range(n + 1 - j):
                ell = n - j - k
                weight = choose(a, j) * choose(a, k) * choose(a - j, ell)
                if not weight:
                    continue
                for u, f in enumerate(first[j, 0]):
                    if not f:
                        continue
                    for v, g in enumerate(second[k, ell]):
                        if g:
                            product[u + v] += weight * f * g
        contributions = [product[i] * series[i - 1] for i in range(1, n + 1)]
        nonzero += sum(t != 0 for t in contributions)
        result.append(sum(contributions))
    # The uncontracted first term and the twice-lowered residue are independent
    # checks of the sign, including how D acts on the next factor.
    assert result[:2] == [0, 0]
    assert result[2] == a * s * (1 + r * (a - s)) * (left[1] - right[1])
    return result, nonzero


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    order = 12
    jets = [
        [0] + [((k + 2) ** 3 + 2 * k) % 17 - 7 for k in range(1, order + 1)],
        [0] + [(-1) ** k * (3 * k + 2) for k in range(1, order + 1)],
    ]
    assert jets[0][1] != jets[1][1]
    orders = [Fraction(n) for n in (0, 1, 2, 4, -2, -3, -5, -8)]
    orders.extend(
        Fraction(n, d) for n, d in [(-1, 2), (2, 3), (-3, 5), (-7, 3), (5, 2)]
    )
    checked, nonzero, controls = 0, 0, 0
    for a in orders:
        for r in (Fraction(1), -1 / (a + 1)):
            values, terms = residue(a, r, jets, order)
            assert not any(values)
            checked += len(values)
            nonzero += terms
            if a:
                wrong, _ = residue(a, -r, jets, 2)
                assert wrong[2]
                controls += 1
        print("a", a, "both screens through drop", order, "pass")
    print("residues", checked, "nonzero Wick pole contributions", nonzero)
    print("reverse-charge failures at drop two", controls)


if __name__ == "__main__":
    main()
