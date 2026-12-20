"""Hyperbolic black hole and RR Page lattice on its eight-dimensional horizon."""

from itertools import product
from math import gcd

from sympy import (
    Matrix,
    cancel,
    diff,
    expand,
    eye,
    factorial,
    pi,
    sqrt,
    symbols,
)


def metric():
    t, r, x, y = symbols("t r x y", positive=True)
    coordinates = [t, r, x, y]
    V = (r - 1 / (2 * r)) ** 2
    g = Matrix.diag(-V, 1 / V, r * r / (y * y), r * r / (y * y))
    inv = g.inv()
    f = Matrix.zeros(4)
    f[2, 3] = 1 / (2 * y * y)
    f[3, 2] = -f[2, 3]
    volume = r * r / (y * y)
    assert cancel(volume**2 + g.det()) == 0
    up = inv * f * inv
    indices = range(4)
    for i in indices:
        assert (
            cancel(sum(diff(volume * up[j, i], coordinates[j]) for j in indices)) == 0
        )
    gamma = {}
    for i, j, k in product(indices, repeat=3):
        gamma[i, j, k] = cancel(
            inv[i, i]
            * (
                diff(g[i, k], coordinates[j])
                + diff(g[i, j], coordinates[k])
                - diff(g[j, k], coordinates[i])
            )
            / 2
        )
    ric = Matrix.zeros(4)
    for i, j in product(indices, repeat=2):
        ric[i, j] = cancel(
            sum(
                diff(gamma[k, i, j], coordinates[k])
                - diff(gamma[k, i, k], coordinates[j])
                + sum(
                    gamma[k, k, l] * gamma[l, i, j] - gamma[k, j, l] * gamma[l, i, k]
                    for l in indices
                )
                for k in indices
            )
        )
    tensor = f * inv * f.T - g * (f.T * up).trace() / 4
    assert (ric + 3 * g - 2 * tensor).applyfunc(cancel) == Matrix.zeros(4)
    assert (inv * ric + 3 * eye(4) - Matrix.diag(-1, -1, 1, 1) / (4 * r**4)).applyfunc(
        cancel
    ) == Matrix.zeros(4)
    root = 1 / sqrt(2)
    assert not V.subs(r, root) and not diff(V, r).subs(r, root)
    assert diff(V, r, 2).subs(r, root) == 8
    genus, G4 = symbols("g G4")
    area = 4 * pi * (genus - 1)
    assert cancel(area / 2 / (2 * pi)) == genus - 1
    assert cancel(root**2 * area / (4 * G4) - (genus - 1) * pi / (2 * G4)) == 0
    print("Full Einstein-Maxwell system, double horizon, twist flux and entropy passed")


def lattice():
    H, u, m, eta = symbols("H u m eta")
    h, k, n1, n2 = symbols("h k N1 N2")
    d = n2 - n1

    def reduce(e):
        # Integral projective generator H, base u. u^2=0 and H^4=2mu H^3.
        e = expand(e)
        free = e.coeff(u, 0)
        base = e.coeff(u, 1)
        return expand(
            sum((free.coeff(H, i) + u * base.coeff(H, i)) * H**i for i in range(4))
            + 2 * m * u * free.coeff(H, 4) * H**3
        )

    x = H - m * u / 2
    assert not reduce(H**2 * (H - m * u) ** 2)
    assert not reduce(x**4)
    assert not reduce(2 * H**2 + 2 * (H - m * u) ** 2 - 4 * x * x)
    assert not reduce(2 * H + 2 * (H - m * u) - 4 * x)
    # Page form divided by sqrt(A-hat), including the flat horizontal B.
    page = (1 - eta * u) * (
        h + k * x + (d - k / 2 - h / 12) * x * x + (n1 + k / 12) * x**3
    )
    ch = reduce(page * (1 + x * x / 12))
    T = sum(H**i / factorial(i) for i in range(1, 5))
    c = Matrix([h, k, d - k, 2 * n1 - n2 + k])
    deriv = Matrix([[0, 1, 0, 0], [0, 1, 2, 0], [0, 0, 2, 3], [0, 0, 0, 3]])
    b = eta * c + m * deriv * c / 2
    assert not reduce(ch - sum((c[i] - u * b[i]) * T**i for i in range(4)))
    matrix = Matrix([[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 1, 2, 1]])
    assert abs(matrix.det()) == 1
    target = Matrix([(k + h) * eta, k * (eta + m / 2), n1 * eta, n2 * (eta + m / 2)])
    difference = (matrix * b - target).applyfunc(expand)
    assert (
        difference
        - m * Matrix([d, d - k, 5 * n1 - 2 * n2 + 2 * k, 6 * n1 - 2 * n2 + 2 * k])
    ).applyfunc(expand) == Matrix.zeros(4, 1)
    moved = Matrix(
        [
            (k + 2 * h) * (eta - m / 2),
            (k + h) * eta,
            n2 * (eta - m / 2),
            (2 * n2 - n1 + k + h) * eta,
        ]
    )
    swap = Matrix([[2, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [1, 0, -1, 2]])
    assert swap.det() == 1
    assert (moved - swap * target + m * Matrix([h, 0, n2, n2])).applyfunc(
        expand
    ) == Matrix.zeros(4, 1)
    print(
        "One integral hyperplane shift implements the two-node duality on all four congruences"
    )
    # Check integer coefficients after simplification, without reducing m mod 2.
    for term in difference:
        p = term.as_poly(n1, n2, h, k, m, eta)
        assert p is None or all(t.is_Integer for t in p.coeffs())
    print(
        "Projective ring, spin class, Page to K basis and unimodular transformation passed"
    )
    print(
        "Integral change in the four node tests:",
        [cancel(t / m) for t in difference],
        "times m",
    )


def examples():
    count = 0
    # Work in exact integer arithmetic with denominator twice the common gcd.
    for N1, N2, k, h, m in product(
        range(1, 8), range(1, 8), range(-5, 6), range(1, 6), range(-2, 3)
    ):
        g = gcd(N1, N2, k, h)
        c = [h, k, N2 - N1 - k, 2 * N1 - N2 + k]
        assert gcd(*c) == g
        delta = [k, k + 2 * c[2], 2 * c[2] + 3 * c[3], 3 * c[3]]
        solutions = 0
        for e in range(2 * g):
            local = all(
                (e * ci + m * g * di) % (2 * g) == 0 for ci, di in zip(c, delta)
            )
            nodes = all(
                q * v % (2 * g) == 0
                for q, v in [(k + h, e), (k, e + g * m), (N1, e), (N2, e + g * m)]
            )
            assert local == nodes
            solutions += int(local)
            count += 1
        allowed = not m % 2 or not gcd(N1, k + h) % 2 or not gcd(N2, k) % 2
        assert solutions == g * int(allowed)
    print(count, "fractional B periods checked over both signs of k and magnetic flux")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    metric()
    lattice()
    examples()
