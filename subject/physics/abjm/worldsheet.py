"""Critical strings, exact polar flow barrier and transverse equation on massive CP3."""

from collections import Counter
from functools import reduce
from itertools import product
from operator import mul

from sympy import (
    I,
    Matrix,
    Rational,
    cancel,
    cos,
    diff,
    expand,
    eye,
    factor,
    kronecker_product,
    limit,
    sin,
    sqrt,
    symbols,
    zeros,
)

from geometry import profile
from static import equal


def critical():
    y, s = symbols("y s", positive=True)
    D, C, w1, w2, _, _ = profile(y, s)
    a = (1 - y * y) * (3 - s - 2 * s * y * y) / (3 * (1 - s * y * y))
    warp2 = D / (3 * (1 - s * y * y))
    equal(warp2, 1 - s * (1 - y * y) ** 2 / (3 * (1 - s * y * y)))
    equal(
        diff(warp2, y),
        2 * s * y * (1 - y * y) * (2 - s - s * y * y) / (3 * (1 - s * y * y) ** 2),
    )
    equal((a * diff(warp2, y, 2) / (2 * warp2)).subs(y, 0), s * (2 - s) / 3)
    equal(limit((sqrt(warp2) - 1) / (1 - y * y) ** 2, y, 1), -s / (6 * (1 - s)))
    equal(limit(a / (1 - y * y), y, 1), 1)
    print("String tensions, mass squared s(2-s)/3, quartic polar coefficient passed")

    # At the equator b^2 is the ratio of squared AdS radii. Strip the
    # common factor c exp(Phi-4A) times the local AdS radius.
    H, p = symbols("H p")
    U = 2 * C / w1
    V = 2 * C / w2
    local = [
        -2 * p * H**2,
        2 * H * (1 + U) / y,
        -2 * H * (1 + V) / y,
        2 * (3 + U + V),
        -2 * p * H**2 * (1 + U + V),
        2 * p * y * H * (3 + V),
        -2 * p * y * H * (3 + U),
        6,
    ]
    for point in (-1, 0, 1):
        b2 = sqrt(1 - s / 3) if point == 0 else 1
        actual = [factor(cancel(f).subs({y: point, H: b2}) / 2) for f in local]
        if point:
            expected = [-p, 1, 1, 1, p, p * (2 * point - 1), p * (-2 * point - 1), 3]
        else:
            expected = [-p * b2**2, (1 - s) * b2, (1 - s) * b2, 1, p * b2**2, 0, 0, 3]
        for x, z in zip(actual, expected):
            equal(x, z)
    print("All 24 RR components from AJTZ (A.12) at the three critical sets passed")


def clifford():
    x = Matrix([[0, 1], [1, 0]])
    y = Matrix([[0, -I], [I, 0]])
    z = Matrix.diag(1, -1)
    gamma = [
        kronecker_product(*([z] * j + [m] + [eye(2)] * (4 - j)))
        for j in range(5)
        for m in (x, y)
    ]
    gamma[0] = I * gamma[0]
    ident = eye(32)
    for i, g in enumerate(gamma):
        for j, h in enumerate(gamma):
            assert g * h + h * g == 2 * int(i == j) * (-1 if i == 0 else 1) * ident
    chiral = reduce(mul, gamma)
    plane = gamma[0] * gamma[1]
    kappa = plane * chiral
    assert kappa**2 == ident
    # Positive spacetime chirality in the AJTZ decomposition. The conjugate
    # spinor is fixed by reality. Check dimension and relative phase.
    K = z
    for sign in (1, -1):
        for pole in (1, -1):
            plus = K - sign * eye(2)
            minus = K + sign * eye(2)
            matrix = Matrix.vstack(
                Matrix.hstack(plus, -I * pole * plus),
                Matrix.hstack(minus, I * pole * minus),
            )
            sol = Matrix.vstack(eye(2), I * pole * sign * K)
            assert matrix.rank() == 2 and matrix * sol == zeros(4, 2)
        assert Matrix.vstack(plus, minus).rank() == 2
    print("Polar supersymmetry projectors: two complex solutions, no interior solution")
    internal = [gamma[j] * gamma[j + 1] for j in (4, 6, 8)]
    vol = reduce(mul, gamma[:4])
    assert vol == -chiral * reduce(mul, internal)
    for sign in (1, -1):
        proj = (ident + sign * kappa) / 2
        assert proj.rank() == 16
        for spins in product((1, -1), repeat=3):
            sector = proj
            for g, u in zip(internal, spins):
                sector = sector * (ident - I * u * g) / 2
            assert sector.rank() == 2
    # Keep all eight orthonormal RR components independent here.
    f, a, b, c, d, e, g, k = symbols("f a b c d e g k")
    j1, j2, j3 = internal
    A = f * ident + d * j1 * j2 + e * j1 * j3 + g * j2 * j3
    B = (a * j1 + b * j2 + c * j3) * chiral - k * vol
    S = A + B
    mass = (-gamma[0] * S * gamma[0] + gamma[1] * S * gamma[1]) / 8
    assert (mass - (A - B) / 4).applyfunc(expand) == zeros(32)
    assert mass * kappa == kappa * mass
    square = (A + B) * mass / 4
    assert square.is_diagonal()
    for spins in product((1, -1), repeat=3):
        l, m, n = spins
        expected = (
            (f - d * l * m - e * l * n - g * m * n) ** 2
            + (a * l + b * m + c * n - k * l * m * n) ** 2
        ) / 16
        sector = (ident + kappa) / 2
        for op, u in zip(internal, spins):
            sector = sector * (ident - I * u * op) / 2
        assert ((square - expected * ident) * sector).applyfunc(expand) == zeros(32)
    print("10D Clifford algebra, both kappa ranks, all eight spin weights passed")


def masses():
    p, s = symbols("p s")
    b2 = sqrt(1 - s / 3)
    f = -p * b2**2
    a = (1 - s) * b2
    for pole in (-1, 1):
        answers = Counter()
        for l, m, n in product((1, -1), repeat=3):
            even = (
                -p
                - p * l * m
                - p * (2 * pole - 1) * l * n
                - p * (-2 * pole - 1) * m * n
            )
            odd = l + m + n - 3 * l * m * n
            answers[factor((even**2 + odd**2) / (16 * (1 + p * p)))] += 1
        assert answers == {0: 2, 1: 6}
    print("At either pole: two massless fermions and six with squared mass 1")
    total = 0
    for l, m, n in product((1, -1), repeat=3):
        even = f * (1 + l * m)
        odd = a * (l + m) + n - 3 * l * m * n
        value = (even**2 + odd**2) / 16
        equal(value, 1 if l != m else (f**2 + (a - l * n) ** 2) / 4)
        total += value
    equal(expand(total).subs(p**2, 3 * s), 6 + s * (2 - s) / 3)
    print(
        "Equator: four unit masses and two pairs, fermion minus boson mass-square sum 2"
    )


def flow():
    t, h = symbols("t h", positive=True)
    s = symbols("s", positive=True)
    H2 = 1 - s * t * t / (3 * (1 - s + s * t))
    change = {h: (1 - s) / (1 - s + s * t)}
    force = (1 - h * h) / (3 - (1 - h) * t)
    equal(force.subs(change), -diff(H2, t) / H2)
    equal(((2 + h) / 3).subs(change), (3 - 3 * s + 2 * s * t) / (3 * (1 - s + s * t)))
    equal((3 - (1 - h) * t) ** 2 - 9 * (1 - t), (3 + 6 * h) * t + (1 - h) ** 2 * t * t)
    equal(
        9 - (2 + h) * (2 - h * h) ** 2,
        (1 - 2 * h) ** 2 + 4 * h * h + h**3 * (4 - 2 * h - h * h),
    )
    v, F, H = symbols("v F H", real=True)
    # d log H/du = -F, dv/d log z = (1+v^2)(v-F)
    G = H / sqrt(1 + v**2)
    du = -F * H * diff(G, H) + (1 + v**2) * (v - F) * diff(G, v) / v
    equal(du, -v * G)
    equal(G**2 + du**2, H**2)
    print("Global barrier and Hamilton-Jacobi square completion passed")


def pulsating():
    q, e, X, r, theta = symbols("q e X r theta")
    velocity = e**2 - q**2 - q**4
    x = -q * q - Rational(1, 3)
    weier = (
        4 * X**3 - 4 * (Rational(1, 3) + e**2) * X - 8 * Rational(1, 27) - 4 * e**2 / 3
    )
    equal(diff(x, q) ** 2 * velocity, weier.subs(X, x))
    equal(
        velocity.subs(e**2, r * r * (1 + r * r))
        .subs(q, r * sin(theta))
        .expand(trig=True)
        .subs(sin(theta) ** 4, (1 - cos(theta) ** 2) ** 2)
        .subs(sin(theta) ** 2, 1 - cos(theta) ** 2),
        r * r * cos(theta) ** 2 * (1 + r * r * (2 - cos(theta) ** 2)),
    )
    # Variation of the reduced Hamiltonian restricted to the zero surface.
    H, P, dH2 = symbols("H P dH2")
    normal = (
        dH2 / 2 * (-((1 + q * q) * P * P - H**2 * e**2 / (1 + q * q)) / H**2 + q * q)
    )
    equal(normal.subs(P**2, H**2 * velocity / (1 + q * q) ** 2), dH2 * q * q)
    print("Virasoro reduction, elliptic curve and normal pulsating equation passed")

    # Diagonalize the real-oval monodromy A and keep det B = 1.
    h, c, d, m = symbols("h c d m")
    A = Matrix.diag(h, 1 / h)
    B = Matrix([[m, c], [d, (1 + c * d) / m]])
    comm = (A * B * A.inv() * B.inv()).trace()
    equal(comm, 2 - (h - 1 / h) ** 2 * c * d)
    # A unitary B has c*d = -|c|^2. A line exchange has c*d = -1.
    equal(2 + (h - 1 / h) ** 2, A.trace() ** 2 - 2)
    for rt in (
        -Rational(1, 3),
        Rational(1, 6) + sqrt(1 + 4 * e * e) / 2,
        Rational(1, 6) - sqrt(1 + 4 * e * e) / 2,
    ):
        equal(weier.subs(X, rt))
    print("Elliptic turning values and trace bounds for proper subgroups passed")

    # Wulff (3.5)-(3.6), p_+ p_- = m^2.
    s, g = symbols("s g")
    a = s * (2 - s) / 12
    u, v = 1, Rational(1, 2)
    out = [Rational(3, 4) + sign * sqrt(Rational(9, 16) - a) for sign in (-1, 1)]
    equal(sum(out), u + v)
    equal(sum(a / x for x in out), Rational(1, 2) / u + Rational(1, 2) / v)
    amp = (1 + I * (u - Rational(1, 2) / u)) * (1 + I * (v - Rational(1, 2) / v))
    contact = -2 * a * amp / g
    exchange = (
        a
        * amp
        / g
        * (1 - 2 * u * v)
        * (1 - 2 * I * (u + v) - 2 * u * v)
        / (u * u + v * v)
    )
    equal(exchange)
    equal(contact + exchange, -5 * s * (2 - s) / (24 * g))
    print(
        "Null cusp masses and both light-cone conservation laws passed, amplitude",
        factor(expand(contact + exchange)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    critical()
    clifford()
    masses()
    flow()
    pulsating()
