"""M2 poles on ordered Miura products. Current and coordinate conventions of 2012.04118."""

from collections import defaultdict
from fractions import Fraction
from itertools import pairwise, permutations

from sympy import Matrix, cancel, factor, symbols


def dictionary():
    b, x, y, unit = symbols("b x y U", nonzero=True)
    hbar = -(b**2) / unit
    lam = -b / (2 * unit**2)
    kappa = hbar * x * y / unit**3
    assert cancel(kappa + 4 * lam**2 * x * y) == 0
    t = symbols("c")
    for weight in (x, y):
        c = -2 * lam * weight
        assert cancel((c**2 + 2 * (x + y) * lam * c) / kappa) == 1
        assert cancel(c / kappa + (unit**2) / (b * (x + y - weight))) == 0
        assert cancel(c / (2 * lam) + weight) == 0
    print("weight minus one, numerator", factor(t * t + 2 * (x + y) * lam * t - kappa))
    assert cancel((-2 * lam * x) * (-2 * lam * y) / kappa) == -1
    assert cancel(2 * (-2 * lam * x) ** 2 / kappa) == -2 * x / y
    print(
        "mixed exponent / root pairing -1; equal-plane exponent for a root -2*x/y or -2*y/x"
    )


def polar_product(jets, order, charge, shift, level):
    # At w near 0 replace j_i(z) by j_i(z)-q_i/(w-z) in every factor.
    # Coefficients are in z^r w^(-p) s^h, where s shifts the right derivative.
    n = len(jets)
    terms = {(0, 0, 0): 1}
    for depth, i in enumerate(reversed(tuple(order)), 1):
        nxt = defaultdict(int)
        for (r, p, h), v in terms.items():
            if r > 0:
                nxt[r - 1, p, h] += shift * r * v
            if r <= n - depth:
                nxt[r, p, h + 1] += v
            for t in range(n - depth - r + 1):
                nxt[r + t, p, h] += jets[i][t] * v
                if charge[i]:
                    nxt[r + t, p + t + 1, h] -= charge[i] * v
        terms = {k: v for k, v in nxt.items() if v}
    # The Taylor series of the charged field obeys
    # level * V' = (q,j) V with normal ordering.
    series = [Fraction(1)]
    for k in range(1, n + 1):
        series.append(
            sum(
                series[k - 1 - j] * charge[i] * row[j]
                for i, row in enumerate(jets)
                for j in range(k)
            )
            / (level * k)
        )
    residue = [Fraction(0)] * (n + 1)
    for (r, p, h), v in terms.items():
        assert r == 0 and p <= n
        if p:
            residue[h] += v * series[p - 1]
    return residue, terms


def check_rows():
    total = wrong = 0
    for n in range(2, 11):
        jets = [
            [((k + 2) ** (i + 2) + (i + 3) ** (k + 2)) % 101 - 43 for k in range(n + 1)]
            for i in range(n)
        ]
        for x, y in [(1, 2), (2, 2), (1, -1), (3, -5), (5, -3), (-3, 4)]:
            shift = -(x + y)
            level = -x * y
            for j in range(n - 1):
                for weight in (x, y):
                    q = [0] * n
                    q[j] = -weight
                    q[j + 1] = weight
                    res, terms = polar_product(jets, range(n), q, shift, level)
                    assert not any(res)
                    # Read the first coefficients of the differential product
                    # from the same expansion with no contraction.
                    assert terms.get((0, 0, n), 0) == 1
                    assert terms.get((0, 0, n - 1), 0) == sum(r[0] for r in jets)
                    quadratic = sum(
                        jets[i][0] * jets[k][0]
                        for i in range(n)
                        for k in range(i + 1, n)
                    )
                    expected = quadratic + shift * sum(
                        i * r[1] for i, r in enumerate(jets)
                    )
                    assert terms.get((0, 0, n - 2), 0) == expected
                    total += 1
                    if shift:
                        inverse, _ = polar_product(
                            jets, reversed(range(n)), q, shift, level
                        )
                        assert any(inverse)
                        flipped, _ = polar_product(
                            jets, range(n), [-e for e in q], shift, level
                        )
                        assert any(flipped)
                        wrong += 2
    print(
        "ordered residues on 2..10 sheets",
        total,
        "zero; order or orientation controls",
        wrong,
        "nonzero",
    )


def ordering():
    total = 0
    for n in range(2, 10):
        allowed = []
        for places in permutations(range(n)):
            gaps = {b - a for a, b in pairwise(places)}
            if len(gaps) == 1:
                allowed.append(places)
            total += 1
        assert allowed == [tuple(range(n)), tuple(reversed(range(n)))]
    print(
        total,
        "permutations on 2..9 sheets: only the two monotone orders have constant gaps",
    )


def roots():
    # At y=-x, in the current units j_i=J_i/(2 lambda_0), kappa_j=x^2.
    for n in range(2, 13):
        alpha = Matrix(n - 1, n, lambda i, j: int(i == j) - int(i + 1 == j))
        gram = alpha * alpha.T
        for i in range(n - 1):
            for j in range(n - 1):
                assert gram[i, j] == 2 * int(i == j) - int(abs(i - j) == 1)
        assert gram.det() == n
        for gap in range(1, n):
            for start in range(n - gap):
                v = sum(
                    (alpha.row(i) for i in range(start, start + gap)),
                    Matrix.zeros(1, n),
                )
                assert (v * v.T)[0] == 2
                if start + gap < n - 1:
                    assert (v * alpha.row(start + gap).T)[0] == -1
    print("opposite weights: Cartan and adjacent-root simple poles on 2..12 sheets")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dictionary()
    check_rows()
    ordering()
    roots()
