"""Direct orientational derivatives of full noncommuting determinant polynomials."""

import json
from itertools import product, combinations
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import prod, factorial
import sympy as s

from ghost_period import plus, scale, wedge


def det(rows):
    # Integer elimination with exact division, including singular samples.
    a = [list(row) for row in rows]
    fac = sgn = 1
    for k in range(len(a) - 1):
        if not a[k][k]:
            j = next((i for i in range(k + 1, len(a)) if a[i][k]), None)
            if j is None:
                return 0
            a[j], a[k] = a[k], a[j]
            sgn = -sgn
        w = a[k]
        for u in a[k + 1 :]:
            for i in range(k + 1, len(a)):
                u[i] = (w[k] * u[i] - u[k] * w[i]) // fac
        fac = w[k]
    return sgn * a[-1][-1]


def quad(h):
    p, b, c, q = h
    return p * q - b * c


def evaluate(h, orient, t):
    n = len(h)
    idx = range(n)
    terms = [
        [list(row[u] if i == j else 0 for j in idx) for i, row in enumerate(h)]
        for u in range(4)
    ]
    for i, j, z in orient:
        for u, m in enumerate(z):
            terms[u][i][j] = t * m
    p, b, c, q = terms
    affine = det([p[i] + b[i] for i in idx] + [c[i] + q[i] for i in idx])
    scalar = det(
        [
            [
                sum(
                    p[i][k] * q[k][j]
                    + q[i][k] * p[k][j]
                    - b[i][k] * c[k][j]
                    - c[i][k] * b[k][j]
                    for k in idx
                )
                for j in idx
            ]
            for i in idx
        ]
    )
    return affine, Fraction(scalar, 2**n)


@cache
def extraction(n, m):
    # Coefficient of t^(2m), using evenness from diagonal sign conjugation.
    inv = s.Matrix([[(i**2) ** j for j in range(n + 1)] for i in range(n + 1)]).inv()
    return [Fraction(x) for x in inv.row(m)]


def direct(z, n):
    idx = tuple(range(n))
    diagonal = [(1 + 3 * i + i * i, 2 - i * i, 1 + i**3) for i in idx]
    h = [
        tuple(sum(a * b for a, b in zip(col, (1, *v))) for col in zip(*z))
        for v in diagonal
    ]
    unit = {0: 1}

    def difference(i, j, t):
        return {1 << (2 * i + t): 1, 1 << (2 * j + t): -1}

    @cache
    def edge(i, j):
        return wedge(difference(i, j, 0), difference(i, j, 1))

    edges = list(combinations(idx, 2))
    count = 0
    calls = 0
    actual = [{}, {}]
    for m in range(n):
        coeff = extraction(n, m)
        for tree in combinations(edges, m):
            weight = unit
            for i, j in tree:
                weight = scale(
                    wedge(weight, edge(i, j)),
                    Fraction(-2, diagonal[i][0] - diagonal[j][0]),
                )
            if not weight:
                continue
            count += 1
            signed = [0, 0]
            for choices in product((1, -1), repeat=m):
                orient = []
                for (i, j), sign in zip(tree, choices):
                    if sign < 0:
                        i, j = j, i
                    orient.extend([(i, j, z[3]), (j, i, z[2])])
                for t, alpha in enumerate(coeff):
                    if not alpha:
                        continue
                    calls += 1
                    for k, c in enumerate(evaluate(h, orient, t)):
                        signed[k] += c * alpha * prod(choices)
            for k in range(2):
                actual[k] = plus(actual[k], scale(weight, signed[k]))
    D = det(z)
    gram = [
        [quad(tuple(u + v for u, v in zip(r, w))) - quad(r) - quad(w) for r in z[1:]]
        for w in z[1:]
    ]
    G = Fraction(det(gram), 8)

    @cache
    def formula(indices, k):
        if not indices:
            return unit
        i = indices[0]
        rest = indices[1:]
        value = scale(formula(rest, k), quad(h[i]))
        if k == 0:
            for j in rest:
                value = plus(
                    value,
                    scale(
                        wedge(edge(i, j), formula(tuple(x for x in rest if x != j), k)),
                        -2 * D,
                    ),
                )
        for j, l in combinations(rest, 2):
            value = plus(
                value,
                scale(
                    wedge(
                        wedge(edge(i, j), edge(i, l)),
                        formula(tuple(x for x in rest if x not in (j, l)), k),
                    ),
                    (32 if k == 0 else 8) * G,
                ),
            )
        return value

    def compressed(k):
        value = scale(unit, prod(map(quad, h)))
        for m in range(2, n + 1):
            for block in combinations(idx, m):
                omega = scale(
                    plus(*(edge(i, j) for i, j in combinations(block, 2))),
                    Fraction(1, m),
                )
                singles = prod(quad(h[i]) for i in idx if i not in block)
                for triples in range(m // 3 + 1):
                    rem = m - 3 * triples
                    if rem % 2 or (k and rem):
                        continue
                    pairs = rem // 2
                    t = Fraction(
                        m * factorial(pairs + triples - 1),
                        factorial(pairs) * factorial(triples) * 2**triples,
                    )
                    power = unit
                    for _ in range(pairs + 2 * triples):
                        power = wedge(power, omega)
                    value = plus(
                        value,
                        scale(
                            power,
                            t
                            * singles
                            * (-2 * D) ** pairs
                            * ((32 if k == 0 else 8) * G) ** triples,
                        ),
                    )
        return value

    outputs = []
    for k, val in enumerate(actual):
        expected = formula(idx, k)
        assert val == expected, (z, n, k, plus(val, scale(expected, -1)))
        assert compressed(k) == val
        rows = sorted((mask, str(x)) for mask, x in val.items())
        outputs.append(
            dict(
                terms=len(rows),
                digest=sha256(json.dumps(rows).encode()).hexdigest(),
                paired=[str(val.get((1 << (2 * r)) - 1, 0)) for r in range(n)],
            )
        )
    return dict(
        N=n,
        D=D,
        G=str(G),
        forests=count,
        pairs_of_determinants=calls,
        affine=outputs[0],
        scalar=outputs[1],
    )


if __name__ == "__main__":
    tests = [
        ((1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0)),
        ((3, 1, -1, 0), (-2, 3, 0, 1), (1, 2, 3, 4), (1, 0, 2, 3)),
        ((0, 0, 0, 0), (1, 1, 0, -1), (0, 2, 1, 0), (1, 1, 1, -1)),
        ((0, 0, 0, 1), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)),
    ]
    print(
        json.dumps(
            [dict(rows=z, checks=[direct(z, n) for n in range(1, 6)]) for z in tests],
            indent=2,
        )
    )
