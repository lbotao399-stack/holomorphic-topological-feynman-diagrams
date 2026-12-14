"""A second calculation of the mixed moments for shared tetrahedra."""

from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from math import prod, factorial, comb, isqrt
import runpy, json
import sympy as sp
from flint import fmpz_mpoly_ctx, fmpz_mat

base = runpy.run_path(str(Path(__file__).with_name("2026-12-13-glue.py")))
Graph, E, channels = (base[k] for k in ("Graph", "E", "channels"))


def determinant(a):
    state = {0: 1}
    for row in a:
        new = {}
        for k, w in state.items():
            for j, x in enumerate(row):
                if not x or k >> j & 1:
                    continue
                mask = k | 1 << j
                new[mask] = (
                    new.get(mask, 0) + (-1) ** (k >> (j + 1)).bit_count() * w * x
                )
        state = new
    return state[(1 << len(a)) - 1]


def one(u, v, t):
    G = Graph(5, E)
    A = fmpz_mat([[1, 0], [0, u], [0, v], [-1, -u - v - t]])
    C = G.cycle_matrix()
    ctx = fmpz_mpoly_ctx.get(tuple(f"s{i}" for i in range(7)))
    variables = ctx.gens()
    U = ctx.constant(0)
    Y = [[U, U] for _ in E]
    for tree in combinations(range(7), 4):
        B = fmpz_mat(
            [[int(E[j][0] == i) - int(E[j][1] == i) for j in tree] for i in range(4)]
        )
        if not B.det():
            continue
        flow = B.solve(A, integer=True)
        assert B * flow == A
        w = prod(variables[j] for j in range(7) if j not in tree)
        U = U + w
        for row, j in enumerate(tree):
            for c in range(2):
                Y[j][c] = Y[j][c] + int(flow[row, c]) * w
    V = [[C[r][j] * Y[j][c] for j in range(1, 7)] for c in range(2) for r in range(3)]
    top = determinant(V)
    den = variables[0] * U**3
    N = top // den
    assert N * den == top and N.total_degree() == 8
    Z = Y[1][0] - Y[2][0] - Y[3][0]
    return [
        channels(N * Z * Y[0][1], 7),
        channels(N * (Y[1][0] + Y[2][0]) * Y[0][1], 7),
    ]


def forms():
    u, v, t = sp.symbols("u v t")
    grid = [(a, b, 1) for a in range(5) for b in range(5 - a)]
    basis = [u**a * v**b * t ** (4 - a - b) for a in range(5) for b in range(5 - a)]
    M = sp.Matrix([[g.subs(dict(zip((u, v, t), row))) for g in basis] for row in grid])
    vals = [one(*p) for p in grid]
    W = (
        sp.Matrix(1, len(basis), basis)
        * M.inv()
        * sp.Matrix([[sp.Rational(x) for pair in row for x in pair] for row in vals])
    )
    for e in [(-1, 2, -3), (1, 1, 1), (4, 4, 1)]:
        assert list(W.subs(dict(zip((u, v, t), e)))) == [
            sp.Rational(x) for pair in one(*e) for x in pair
        ]
    x, z = sp.symbols("x z")
    R = W.subs({u: (x - t + z) / 2, v: (x - t - z) / 2})
    Q = t * t + 3 * z * z
    P = sp.Matrix([[t * (171 * x * x - 136 * Q) / 151200, -t * (x * x - Q) / 1400]])
    expected = sp.Matrix(
        [
            [
                781 * t * x * (x * x - Q) / 1814400,
                -t * x * (x * x - Q) / 2800,
                t * z * (38 * x * x + 79 * (t * t + z * z)) / 100800,
                -t * z * (x * x + 3 * (t * t + z * z)) / 4200,
            ]
        ]
    )
    assert R.applyfunc(sp.expand) == expected.applyfunc(sp.expand)
    value = P.col_join(R[:, :2]).det()
    assert sp.expand(value + t * t * x * (x * x - Q) * (7 * x * x - Q) / 72576000) == 0
    return dict(
        grid_determinant=str(M.det()),
        polynomials=[str(sp.factor(g)) for g in R],
        determinant=str(sp.factor(value)),
    )


def diagonals():
    # Enumerate which local terms of Q supply the current times the potential.
    samples = []
    y = sp.Symbol("y")
    for m in range(1, 13):
        for k in range(m + 1):
            f = sum(comb(4 * m + 1, j) * y**j for j in range(k + 1))
            assert (
                sp.expand(
                    (1 + y) * f.diff(y)
                    - (4 * m + 1) * f
                    + (4 * m + 1 - k) * comb(4 * m + 1, k) * y**k
                )
                == 0
            )
            for paired in (0, 1):
                if paired and k in (0, m):
                    continue
                coefficients = [0] * (k + 1)
                for bits in range(1 << (k - paired)):
                    j = bits.bit_count()
                    coefficients[j] += factorial(k - j) * prod(
                        range(4 * m + 2 - j, 4 * m + 2)
                    )
                expected = f if not paired else (k * f - y * f.diff(y))
                actual = sum(
                    x * y**j for j, x in enumerate(coefficients)
                ) / factorial(k - paired)
                assert sp.expand(actual - expected) == 0
                if m == 2 and k == 1:
                    samples.append(str(actual.subs(y, -sp.Rational(1, 9))))
    assert samples == ["0", "1"]
    squares = []
    for q in range(1, 14):
        s = F(q + 3, 3 * q + 21)
        if (
            isqrt(s.numerator) ** 2 == s.numerator
            and isqrt(s.denominator) ** 2 == s.denominator
        ):
            squares.append(q)
    assert squares == [9] and 256 * 14**3 < 27 * 13**4
    values = [
        sum((-1) ** j * comb(4 * m + 1, j) * 9 ** (m - j) for j in range(m + 1))
        for m in (1, 3, 5, 7)
    ]
    assert all(values)
    assert F(comb(29, 8) * 9**21, 8**29) > F(3, 2)
    m = sp.Symbol("m")
    step = sp.Poly(
        sp.expand(
            9**3 * prod(4 * m + j for j in range(2, 6))
            - 8**4 * (m + 2) * prod(3 * m + j for j in range(1, 4))
        ),
        m,
    )
    assert all(k > 0 for k in sp.Poly(step.as_expr().subs(m, m + 7), m).all_coeffs())
    return dict(
        upper_blocks=12,
        exception_test=samples,
        small_squares=squares,
        odd_values=values,
        step=[int(k) for k in step.all_coeffs()],
    )


if __name__ == "__main__":
    print(json.dumps(dict(forms=forms(), diagonals=diagonals()), indent=1))
