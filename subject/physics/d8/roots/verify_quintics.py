"""Exhaust all invariant quintics on gl_N in the first-jet equation.

No choice of a basis of cochains, probes at random, or modular lifts.
The probes in small rank are a full interpolation grid modulo permutations.
The necessity argument in general rank uses a symbolic polynomial minor.
"""

from itertools import combinations, combinations_with_replacement, product
from math import comb

import sympy as sp

from cartan import plane_anomaly

N = sp.Symbol("N")
A, B, C, D, E, F, G = LETTERS = sp.symbols("A B C D E F G")
# A N tr Y^5 + B tr Y^2 tr Y^3 + u (C N tr Y^4 + D (tr Y^2)^2)
# + E N u^2 tr Y^3 + F N u^3 tr Y^2 + G N^2 u^5.
PARTITIONS = ((5,), (2, 3), (1, 4), (1, 2, 2), (1, 1, 3), (1, 1, 1, 2), (1,) * 5)
WEIGHTS = (1, 0, 1, 0, 1, 1, 2)
MASK = {2: (3, 5, 6), 3: (1, 3, 4, 5, 6), 4: (1, 2, 3, 4, 5, 6)}


def mult(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        for j, w in enumerate(q):
            out[i + j] += v * w
    return out


def power(p, n):
    result = [1]
    for _ in range(n):
        result = mult(result, p)
    return result


def gradients(x, y, u, indices):
    """Unprojected derivatives in Y and u. The final entry is tr(d/dY)."""
    lines = list(zip(x, y, strict=True))
    powers = [[power(t, k) for t in lines] for k in range(6)]
    traces = [list(map(sum, zip(*row))) for row in powers]
    traces[1] = [u, 0]
    result = {}
    for i in indices:
        parts = PARTITIONS[i]
        derivatives = [[0] * 5 for _ in range(len(x) + 1)]
        for j, degree in enumerate(parts):
            rest = [degree]
            for k, part in enumerate(parts):
                if k != j:
                    rest = mult(rest, traces[part])
            if degree == 1:
                sources = ((len(x), rest),)
            else:
                sources = (
                    (p, mult(vals, rest)) for p, vals in enumerate(powers[degree - 1])
                )
            for p, vals in sources:
                derivatives[p] = [
                    a + b for a, b in zip(derivatives[p], vals, strict=True)
                ]
        derivatives.append(list(map(sum, zip(*derivatives[:-1]))))
        result[i] = derivatives
    return result


def pairing(p, q):
    """Twelve times the binary quartic contraction."""
    return sum((-1) ** i * (12 // comb(4, i)) * p[i] * q[4 - i] for i in range(5))


def row(n, x, y, u):
    """600 N times the Cartan residual, in the quadratic monomials and 1."""
    indices = MASK.get(n, range(7))
    assert sum(x) == sum(y) == 0 and len(x) == len(y)
    if n != N:
        assert n == len(x)
    columns = gradients(x, y, u, indices)
    result = []
    for i, j in combinations_with_replacement(indices, 2):
        vals = [
            pairing(left, right)
            for left, right in zip(columns[i], columns[j], strict=True)
        ]
        # Derivatives in Y use the traceless projector. Those in u carry 1/N.
        coefficient = n * sum(vals[:-2]) + vals[-2] - vals[-1]
        result.append(coefficient * (1 + (i != j)) * n ** (WEIGHTS[i] + WEIGHTS[j]))
    bare = plane_anomaly(x, y)
    if n == N:
        # Pad the traceless data with N - 6 zero pairs. Two extra labels give zero.
        bare += (n - len(x)) * sum(
            (x[i] * y[j] - x[j] * y[i]) ** 4 for i, j in combinations(range(len(x)), 2)
        )
    return result + [600 * n * bare]


def compositions(n):
    """The full degree-four simplex, in n ordered variables."""
    for ids in combinations_with_replacement(range(n), 4):
        yield tuple(ids.count(i) for i in range(n))


def grid(n):
    """Product of the (x,u) and y simplices modulo simultaneous permutations."""
    for entry, b in product(compositions(n), compositions(n - 1)):
        a, u = entry[:-1], entry[-1]
        pairs = tuple(zip(a, b, strict=True))
        if pairs == tuple(sorted(pairs)):
            yield (*a, -sum(a)), (*b, -sum(b)), u


def equations(table, letters):
    monomials = [x * y for x, y in combinations_with_replacement(letters, 2)]
    return list(table * sp.Matrix(monomials + [1]))


def integral_basis(polys):
    return tuple(
        sp.Poly(p, *LETTERS).clear_denoms()[1].primitive()[1].as_expr() for p in polys
    )


def small_rank(n):
    data = sp.Matrix([row(n, *point) for point in grid(n)])
    reduced, pivots = data.rref()
    letters = [LETTERS[i] for i in MASK.get(n, range(7))]
    eq = equations(reduced[: len(pivots), :], letters)
    print("N", n, "orbits", data.rows, "linear rank", len(pivots))
    if n == 2:
        expected = [8 * D * F - 20 * D * G - 3 * F**2]
    if n == 3:
        expected = [
            36 * B**2 - 4 * D**2 - 2025,
            144 * B * E + 32 * D**2 - 120 * D * G - 27 * E**2 - 18 * F**2,
            E * (4 * D - 3 * F),
            16 * D * F - 40 * D * G - 3 * E**2 - 6 * F**2,
        ]
    if n == 4:
        expected = [9 * B**2 - 1600, C, D - 5 * G, E, 3 * F - 10 * G, G**2 - 36]
    if n == 5:
        expected = [
            1080 * A - 5 * B * G**2 + 72 * B,
            9 * B**2 + 100 * G**2 - 4500,
            C,
            D - 5 * G,
            E,
            3 * F - 10 * G,
            G**4 - 1296,
        ]
    if n >= 4:
        eq = [p.as_expr() for p in sp.groebner(eq, *letters).polys]
    assert integral_basis(eq) == integral_basis(expected)
    print("equations", [sp.factor(p) for p in expected])
    if n == 3:
        for sub in (
            {E: 0, F: 2 * D / 3, G: D / 5},
            {D: 0, E: 0, F: 0},
            *(
                {E: e, F: 4 * D / 3, G: 4 * D / 15 - 3 * e**2 / (40 * D)}
                for e in (4 * B + 30, 4 * B - 30)
            ),
        ):
            for p in eq:
                num = sp.cancel(p.subs(sub)).as_numer_denom()[0]
                assert sp.rem(num, expected[0].subs(sub), B) == 0
    if n == 5:
        # Test the extra branch on the uneliminated residual.
        solution = [-7, 30, 0, 30 * sp.I, 0, 20 * sp.I, 6 * sp.I]
        m = sp.Matrix(
            [x * y for x, y in combinations_with_replacement(solution, 2)] + [1]
        )
        assert data * m == sp.zeros(data.rows, 1)


def general_rank():
    # Exact 12-row witness. The seed is not needed for reproduction.
    rows = [row(N, *p) for p in POINTS]
    data = sp.Matrix(rows)
    reduced, pivots = data.subs(N, 6).rref()
    assert len(pivots) == len(POINTS) == 12
    minor = data[:, pivots]
    assert (data - minor * reduced).applyfunc(sp.expand).is_zero_matrix
    determinant = sp.Poly(minor.det(method="domain-ge"), N)
    assert determinant.monoms() == [(19,)] and determinant.LC() != 0
    eq = equations(reduced, LETTERS)
    print("N >= 6 minor", determinant.as_expr())
    print("equations", [sp.factor(p) for p in integral_basis(eq)])
    expected = [10 * A - B, B**2 - 100, C, D - 5 * G, E, 3 * F - 10 * G, G**2 - 36]
    answer = sp.groebner(eq, *LETTERS)
    assert integral_basis(answer) == integral_basis(expected)
    print("necessary", [sp.factor(p) for p in expected])


# (x, y, u), with the second central coordinate zero.
POINTS = (
    ((-2, 0, 0, 3, -2, 1), (2, 0, 2, -1, 0, -3), 1),
    ((3, -3, 1, -3, -3, 5), (2, 0, -1, -3, 2, 0), 2),
    ((-2, -1, -2, -1, 3, 3), (3, -2, -2, -2, -2, 5), -1),
    ((-1, 2, 0, 3, -2, -2), (0, 0, 1, -1, 3, -3), 3),
    ((0, -2, 3, 2, 2, -5), (-3, -2, -3, 1, 0, 7), -2),
    ((3, 3, 1, -2, -2, -3), (-2, 3, -3, 2, -2, 2), 0),
    ((3, 2, 0, -2, 1, -4), (1, 3, -3, 1, -2, 0), 2),
    ((1, 3, 1, 2, -1, -6), (2, 1, -1, 1, 2, -5), -1),
    ((1, 3, -1, 0, 0, -3), (3, -3, 3, -3, -1, 1), 2),
    ((0, -1, -2, 3, 3, -3), (2, 2, 0, 3, 1, -8), 3),
    ((0, 1, -1, -2, -3, 5), (2, 1, 3, -1, -2, -3), -3),
    ((3, -1, 2, 2, -3, -3), (2, -3, 3, 1, -2, -1), -1),
)

if __name__ == "__main__":
    for n in range(2, 6):
        small_rank(n)
    general_rank()
