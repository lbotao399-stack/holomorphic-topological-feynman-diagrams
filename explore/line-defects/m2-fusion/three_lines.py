"""Three distinct M2 lines, exact oriented heat integral and algebraic check."""

from fractions import Fraction as Q
from itertools import permutations
from math import comb

import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0, sp.factor(expr)


def sign(word):
    return (-1) ** sum(x > y for i, x in enumerate(word) for y in word[i + 1 :])


def tree():
    # Edges child->1, child->2, child->output, output->3.
    # Flag labels in oriented pairs followed by the external input.
    D = sp.Matrix([[1, 0], [1, 0], [1, -1], [0, 1]])
    C = sp.Matrix([[-1, 1, 0, 0], [-1, 0, 1, 1]])
    R = sp.eye(4)[:, [1, 3]]
    assert C * D == sp.zeros(2) and C * R == sp.eye(2)
    chi = D.row_join(R).det()
    assert chi == 1
    probes = [1, 3, 7]
    bulk_flags = [4, 0, 2, 8, 5, 6]
    for order in permutations(range(3)):
        P = sign([probes[i] for i in order] + bulk_flags)
        # Differences relative to the third time in these gap coordinates.
        times = sp.zeros(3, 2)
        for i, site in enumerate(order):
            for gap in range(i, 2):
                times[site, gap] = 1
        jac = (sp.Matrix([[1, -1, 0], [1, 0, -1]]) * times).det()
        assert P == sign(order) == jac
        assert (-1) ** (1 + 2 * 2 + 2) * P * chi * jac == -1
    print("All 6 time orders give the same minus after changing to the real Gaussian.")

    t = sp.symbols("t1:5")
    A, B, J, K = sp.symbols(
        "A B J K"
    )  # displaced differences and fixed barred differences
    T = sp.diag(*t)
    U = (C * T * C.T).det()
    F = D.T.col_join(C * T)
    Z = F.inv() * sp.Matrix([0, 1, 0, 0])
    W = F.inv() * sp.Matrix([0, 0, -J, -K]) / 4
    det = (C * sp.diag(*Z)).col_join(C * sp.diag(*W)).det(method="domain-ge")
    zero(det - J * t[3] * (J * t[0] - K * (t[0] + t[1])) / (16 * U**2))
    # The paired areas are both J0. The two z derivatives give 2!.
    density = -2 * det / U**2
    a, d, q, S, rho = sp.symbols("a d q S rho")
    # a,d,q are alpha, beta, sigma. After the change, gamma=q/(1-rho), delta=q/rho.
    orig = sp.Matrix([1 / (4 * a), 1 / (4 * d), (1 - rho) / (4 * q), rho / (4 * q)])
    repl = dict(zip(t, orig))
    jac = orig.jacobian([a, d, q, rho]).det()
    zero(jac + 1 / (256 * a**2 * d**2 * q**3))
    measure = 2 * rho * J * a * d * ((a + d) * K - d * J) / (a + d + q) ** 4
    zero(density.subs(repl) * (-jac) - measure)
    expo = A * W[1] + B * W[3]
    quad = a * d * A * J + a * q * B * K + d * q * (B - A) * (K - J)
    zero(expo.subs(repl) + quad / (a + d + q))
    output = A * Z[1] + B * Z[3]
    zero(output.subs(repl) - (1 - rho) * B - rho * (d * A + q * B) / (a + d + q))
    y, z, r, b = sp.symbols("y z r b")
    x = 1 - y - z
    change = {a: S * x, d: S * y, q: S * z, B: r * A, K: b * J}
    zero(sp.Matrix([S * x, S * y, S * z]).jacobian([S, y, z]).det() - S**2)
    denominator = x * y + x * z * r * b + y * z * (1 - r) * (1 - b)
    zero((quad / (a + d + q)).subs(change) - S * A * J * denominator)
    numerator = x * y * ((x + y) * b - y)
    zero(measure.subs(change) * S**2 - 2 * rho * S * J**2 * numerator)
    print(
        "Both current blocks, the signed determinant, the two Jacobians, the exponent and the profile mean agree."
    )


def divergence():
    y, z, r, b = sp.symbols("y z r b")
    x = 1 - y - z
    D = x * y + x * z * r * b + y * z * (1 - r) * (1 - b)
    m = y + r * z
    q = y * (y + b * z - 1) / r
    H1, H3, h = sp.symbols("H1 H3 h")
    d1, d3 = sp.Matrix([y, z]), sp.Matrix([-y, 1 - z])
    grad = sp.Matrix([m.diff(y), m.diff(z)])
    zero(grad.dot(d1) - m)
    zero(grad.dot(d3) - (r - m))
    V = q * (d1 * H1 + d3 * H3)
    derivative = V[0].diff(y) + V[1].diff(z) + 2 * q * ((h - H1) - (h - H3))
    left = D * derivative - V[0] * D.diff(y) - V[1] * D.diff(z)
    right = x * y * ((x + y) * b - y) * H3 - y * z * (1 - b) * (y + z * b) * H1
    zero(left - right)
    assert sp.expand(left + right) != 0
    zero(V[0].subs(y, 0))
    zero((V[1] / D).subs(z, 0) + H3 / r)
    zero(((V[0] + V[1]) / D).subs(z, 1 - y) - H1 / (r * (r - 1)))
    zero(1 / r + 1 / (r * (r - 1)) - 1 / (r - 1))
    print("Polynomial profile divergence and the three boundary restrictions agree.")


def trace_signs():
    # Trace pairing with a commutator at one shared line.
    def bracket(left, right):
        return [(s * t, x + y) for s, x in left for t, y in right] + [
            (-s * t, y + x) for s, x in left for t, y in right
        ]

    def trace(first, second):
        out = {}
        for k, u in first:
            for l, v in second:
                word = u + v
                t = word.index("X")
                key = word[t:] + word[:t]
                out[key] = out.get(key, 0) + k * l
        return {word: c for word, c in out.items() if c}

    X = [(1, "X")]
    H = [[(1, str(i))] for i in range(3)]
    jacobi = {}
    for i in range(3):
        a, b, c = H[i], H[(i + 1) % 3], H[(i + 2) % 3]
        target = trace(X, bracket(bracket(a, b), c))
        assert trace(a, bracket(b, bracket(c, X))) == target
        assert trace(b, bracket(a, bracket(c, X))) == {k: -v for k, v in target.items()}
        for word, coeff in target.items():
            jacobi[word] = jacobi.get(word, 0) + coeff
    assert not any(jacobi.values())
    print("Six shared-line commutators and cyclic Jacobi agree as formal trace words.")


def displaced_jets(bound=5):
    # Relative expansions about three unequal nonzero positions.
    pos = (1, -2, 4)

    def plus(*args):
        result = {}
        for series in args:
            for key, c in series.items():
                result[key] = result.get(key, 0) + c
        return {k: v for k, v in result.items() if v}

    def times(left, right):
        result = {}
        for u, c in left.items():
            for v, d in right.items():
                if sum(u) + sum(v) <= bound:
                    key = tuple(x + y for x, y in zip(u, v))
                    result[key] = result.get(key, 0) + c * d
        return {k: v for k, v in result.items() if v}

    def scale(series, c):
        return {k: v * c for k, v in series.items()}

    def power(i, n):
        return {
            tuple(l * (m == i) for m in range(3)): comb(n, l) * pos[i] ** (n - l)
            for l in range(min(n, bound) + 1)
        }

    def inv(i, j, p):
        out = {}
        for deg in range(bound + 1):
            for u in range(deg + 1):
                v = deg - u
                key = tuple(u * (m == i) + v * (m == j) for m in range(3))
                out[key] = Q(
                    (-1) ** v * comb(deg + p - 1, deg) * comb(deg, u),
                    (pos[j] - pos[i]) ** (deg + p),
                )
        return out

    count = 0
    for n in range(9):
        # Integrate h=w^n by expanding the boundary edge and then the radial profile.
        # Exponents i,j,k refer to powers of p1,p2,p3 respectively.
        terms = []
        for i in range(n + 1):
            for j in range(n + 1 - i):
                k = n - i - j
                # The first edge is p1--p2. Integrate rho^(i+j+1)(1-rho)^k and t^j(1-t)^i.
                rim = sum(Q((-1) ** l * comb(i, l), j + l + 1) for l in range(i + 1))
                radial = sum(
                    Q(2 * (-1) ** l * comb(k, l), i + j + l + 2) for l in range(k + 1)
                )
                coeff = comb(n, k) * comb(n - k, i) * rim * radial
                assert coeff == Q(2, (n + 1) * (n + 2))
                terms.append(
                    scale(times(times(power(0, i), power(1, j)), power(2, k)), coeff)
                )
        profile = plus(*terms)
        # Independently use the pairwise algebra commutator and g''=h.
        g = [scale(power(i, n + 2), Q(1, (n + 1) * (n + 2))) for i in range(3)]

        def pair(i, j, g=g):
            return times(plus(g[j], scale(g[i], -1)), inv(i, j, 2))

        def algebra(i, j, k):
            return times(plus(pair(j, k), scale(pair(i, k), -1)), inv(i, j, 2))

        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            direct = times(profile, times(inv(i, j, 1), inv(j, k, 1)))
            result = plus(algebra(i, j, k), scale(algebra(j, k, i), -1))
            assert result == direct
            count += comb(bound + 3, 3)
            if n == 4 and i == 0:
                print(
                    "At (1,-2,4), h=w^4, displacement powers (2,1,2), I12,3 - I23,1 =",
                    direct[(2, 1, 2)],
                )
    print(
        "Cyclic displaced coefficients through profile degree 8 and total jet degree",
        bound,
        ":",
        count,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    tree()
    divergence()
    trace_signs()
    displaced_jets()
