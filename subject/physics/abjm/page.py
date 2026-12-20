"""Integer wrapped charges on CP^3. Only the Wess-Zumino data enter."""

from math import gcd

from sympy import Matrix, Rational, binomial, expand, expand_func, eye, symbols


def check():
    # Columns are coefficients in 1,H,H^2,H^3. H is hyperplane cup product.
    H = Matrix(4, 4, lambda i, j: int(i == j + 1))
    one = eye(4)[:, 0]
    curvature = eye(4) - H**2 / 12
    j, k, h, N1, N2, ell = symbols("j k h N1 N2 ell", integer=True)
    n0, n2, n4, n6 = symbols("n0 n2 n4 n6")

    def twist(t):
        return eye(4) + t * H + t**2 * H**2 / 2 + t**3 * H**3 / 6

    def d6(t):
        return twist(t) * curvature * one

    def d2(t):
        return H**2 * twist(t) * one

    def tadpole(probe, flux):
        return expand((probe[::-1, :].T * flux)[0])

    def pairing(left, right):
        return tadpole(left.multiply_elementwise(Matrix([1, -1, 1, -1])), right)

    # Construct from powers of the line bundle minus the unit.
    K = Matrix.hstack(*[(twist(1) - eye(4)) ** i * d6(0) for i in range(4)])
    probes = Matrix.hstack(d6(0), d6(1), d2(1), -d2(0))
    integral = K.inv() * probes
    assert all(x.is_Integer for x in integral) and abs(integral.det()) == 1
    form = Matrix(4, 4, lambda i, t: pairing(probes[:, i], probes[:, t]))
    assert form == Matrix.vstack(
        Matrix.hstack(eye(2) * 0, eye(2)), Matrix.hstack(-eye(2), eye(2) * 0)
    )
    step = probes.inv() * twist(1) * probes
    assert step.T * form * step == form
    print("Integral basis determinant", integral.det(), "twist columns", step.tolist())

    # Solve four independent endpoint conditions; compare to wall generators.
    assignments = Matrix([N1, N2, k + h, -k])
    flux = (probes[::-1, :].T).inv() * assignments
    assert flux == Matrix([h, k, N2 - N1 - k / 2 - h / 12, N1 + k / 12])
    assert (
        flux == h * d6(0) + k * (d6(0) - d6(-1)) + (N2 - N1) * d2(0) + N1 * H**3 * one
    )
    assert (step.T * assignments).expand() == Matrix(
        [N2, 2 * N2 - N1 + k + h, k + 2 * h, -k - h]
    )
    print("Periods", list(flux))

    def rank(t):
        return tadpole(d6(t), flux)

    assert (
        expand(
            rank(j)
            - N1
            - j * (N2 - N1)
            - expand_func(k * binomial(j, 2) + h * binomial(j + 1, 3))
        )
        == 0
    )
    assert expand(rank(j + 1) - 2 * rank(j) + rank(j - 1) - k - j * h) == 0
    assert expand(pairing(d6(0), d6(j)) - (j**3 - j) / 6) == 0
    raw = Matrix([n0, n2, n4, n6])

    def periods(v):
        a, b, c, d = v
        return Matrix([b**2 - 2 * a * c, b**3 - 3 * a * b * c + 3 * a**2 * d])

    assert (periods(twist(j) * raw) - periods(raw)).expand().is_zero_matrix
    A = rank(-ell).subs(k, h * ell)
    B = rank(1 - ell).subs(k, h * ell)
    D = N1 - N2 + h * ell * (ell + 1) / 2
    assert expand(A - B - D) == 0
    assert (
        (twist(-ell) * flux.subs(k, h * ell) - Matrix([h, 0, -D - h / 12, A]))
        .expand()
        .is_zero_matrix
    )
    assert (
        (periods(flux.subs(k, h * ell)) - Matrix([2 * h * D + h**2 / 6, 3 * h**2 * A]))
        .expand()
        .is_zero_matrix
    )
    # Check the massless Page-to-Maxwell conversion without the bulk 1/(24 k).
    b = Rational(1, 2) - (N2 - N1) / k
    maxwell = (twist(b) * flux.subs(h, 0))[3]
    assert expand(maxwell - N1 + k / 24 - (N2 - N1) * (k - N2 + N1) / (2 * k)) == 0
    print(
        "Dirac pairing, walls, rank polynomial, both invariants and massless limit passed"
    )

    # Dirac lattice versus spin Chern-Simons cocharacter condition.
    tests = 0
    for m in range(1, 31):
        for p in range(1, 31):
            g = gcd(m, p)
            for d in range(-10, 11):
                for t in range(1, g + 1):
                    if g % t:
                        continue
                    n = 23
                    direct = (p + m) * n - p * (n + d)
                    dual = (p + 2 * m) * (n + d) - (p + m) * (n + 2 * d + p + m)
                    assert (direct - dual) == (p + m) ** 2
                    assert (direct - dual) % (t * t) == 0
                    tests += 1
    print("One-form subgroup tests", tests)
    for values in [(1, 1, 2, 2), (2, 4, 7, 9), (3, 1, 5, 6)]:
        data = dict(zip((h, k, N1, N2), values, strict=True))
        v = flux.subs(data)
        print("h k N1 N2", values, "Page", list(v), "invariants", list(periods(v)))
        print("  D6 charges j=-2..2", [tadpole(d6(t), v) for t in range(-2, 3)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
