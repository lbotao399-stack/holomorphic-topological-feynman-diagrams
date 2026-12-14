"""Root-cycle detector and continuous-symmetry support test for higher.md."""

import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial


def pairing(p, q, extra):
    m = p + q - 2

    # In the coordinate ring of a primitive m-cycle, only exponents divisible
    # by m survive the matrix trace. Extra zero eigenvalues do not contribute.
    def tr(k):
        if k == 0:
            return m + extra
        return m if k % m == 0 else 0

    assert not tr(1)

    # Diagonal differences form an orthogonal basis for the traceless torus.
    # Evaluate the original two derivatives in this basis, without Fierz.
    # The i-th matrix has i copies of 1 then -i. Work modulo the cycle relation.
    def difference(i, k):
        v = Counter()
        for j in range(min(i, m)):
            v[(j * k) % m] += 1
        if i < m:
            v[(i * k) % m] -= i
        return v

    coeff = [Fraction() for _ in range(m)]
    for i in range(1, m + extra):
        for a, c in difference(i, p - 1).items():
            for b, d in difference(i, q - 1).items():
                coeff[(a + b) % m] -= Fraction(p * c * d, 2 * i * (i + 1))
    # Reduction by the cyclotomic polynomial.
    from sympy import Symbol, cyclotomic_poly, rem

    z = Symbol("z")
    val = rem(sum(s * z**j for j, s in enumerate(coeff)), cyclotomic_poly(m, z), z)
    assert val == -Fraction(p * m, 2)
    assert all(not tr(j) for j in range(1, m))
    return 1


def mul(alpha, b):
    # Laurent coefficient w^b applied to the alpha-th derivative of U.
    if min(a - t for a, t in zip(alpha, b)) < 0:
        return (), 0
    out = tuple(a - t for a, t in zip(alpha, b))
    c = (-1) ** sum(b)
    for a, d in zip(alpha, out):
        c *= factorial(a) // factorial(d)
    return out, c


def test(p, q):
    goal = (p - 1, q - 1, 0)
    vec = Counter()
    sc = Counter()
    # All nonvanishing derivatives are represented, even without imposing
    # trace-freeness on linear coefficients or divergence on vector fields.
    for j in range(3):
        alpha = tuple(int(i == j) + p * int(i == 0) for i in range(3))
        for b in product(*(range(x + 1) for x in alpha)):
            index, c = mul(alpha, b)
            assert c
            if index == goal:
                vec[(j, b)] += c
    # Either normal monomial of B. A regular scalar multiplies by its gradient.
    for alpha in ((0, q - 1, 1), (0, q, 0)):
        for b in product(*(range(x + 1) for x in alpha)):
            index, c = mul(alpha, b)
            assert c
            if index == goal:
                sc[(tuple(alpha), b)] += c
    assert not sc
    if q == 2:
        assert vec == {(1, (1, 0, 0)): -p}
    else:
        assert not vec
    return int(bool(vec))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                matrix_checks=sum(
                    pairing(p, q, e)
                    for p, q, e in product(range(2, 10), range(2, 10), (0, 2))
                ),
                quadratic_hits=sum(test(p, 2) for p in range(2, 24)),
                higher_hits=sum(
                    test(p, q) for p, q in product(range(2, 24), range(3, 24))
                ),
                higher_pairs=22 * 21,
            ),
            indent=2,
        )
    )
