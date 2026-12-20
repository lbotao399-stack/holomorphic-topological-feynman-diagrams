"""Local M5 anomaly in the bulk, physical zero-mode, and twisted character frames."""

from itertools import combinations, product
from math import factorial, prod

from sympy import I, Matrix, Poly, Rational, cancel, expand, factor, pi, symbols


def equal(lhs, rhs):
    diff = cancel(lhs - rhs)
    assert diff == 0, diff


def calibration():
    sigma, a, hbar, xi, beta, kappa, T3 = symbols("sigma a hbar xi beta kappa T3")
    # HLS (2.9), (2.15), using the positive real cube roots.
    b3 = kappa**4 / (256 * pi**10)
    t3 = 2 * pi**2 / kappa**2
    equal((2 * pi) ** 6 * b3 * t3**2, 1)
    equal((2 * pi) ** 2 / (2 * kappa**2 * t3), 1)
    equal(
        (((2 * pi) ** 4 * beta) / (2 * kappa**2 * T3)) ** 3, beta**3 / b3 * t3 / T3**3
    )
    g = -sigma * hbar * a**3 / (2 * kappa**2)
    lam = sigma * hbar * a * xi * beta / (2 * kappa**2 * 24)
    ratio = cancel(lam**3 / (g * hbar**2)).subs(beta**3, b3)
    equal(ratio, -(sigma**2) * xi**3 / (14155776 * pi**10))
    # Direct reconstruction from the two graph and bracket pairings.
    heat = sum(
        Rational(p, q)
        for p, q in [
            (3568529267, 12168702),
            (390374345071, 1338557220),
            (130687286941, 514829700),
            (1673839750871, 20078358300),
            (344930551643, 4015671660),
        ]
    )
    bracket = Rational(60480 * (-66560 + 96512), 520)
    equal(heat, 1008)
    equal(bracket, 3483648)
    equal(ratio.subs({sigma: I, xi: 1}), heat / (4096 * pi**10 * bracket))
    print("M2 flux coefficients", 1, 1, "graph ratio", factor(ratio))


def classes(roots):
    return [
        sum(prod(xs) for xs in combinations(roots, k)) for k in range(1, len(roots) + 1)
    ]


def anomaly():
    x, y, t, u, charge, xi = symbols("x y t u Q xi")
    roots = (x, y, t)
    c1, c2, c3 = classes(roots)
    e = (-c1 / 2 + u, -c1 / 2 - u)
    n = prod(e)
    p1, p2, _ = classes(tuple(z * z for z in roots))
    q1, q2 = classes(tuple(z * z for z in e))
    P1, P2, _, _, _ = classes(tuple(z * z for z in (*roots, *e)))
    X8 = (P1**2 - 4 * P2) / 192
    c4 = classes((*roots, *e))[3]
    equal(P1, p1 + q1)
    equal(P2, p2 + q2 + p1 * q1)
    equal(q2, n**2)
    equal(c4, c2 * n - c1 * c3)
    equal(X8, -c4 / 24)
    free = (q2 - p2 + (p1 - q1) ** 2 / 4) / 48
    equal(free, X8 + n**2 / 24)
    # Witten hep-th/9610234 (5.1)-(5.4).
    fermion = ((7 * p1**2 - 4 * p2) / 1440 - p1 * q1 / 48 + q1**2 / 96 + q2 / 24) / 2
    tensor = (16 * p1**2 - 112 * p2) / 5760
    equal(fermion + tensor, free)
    # Two independent evaluations of the angular integral, Euler class vs. two poles.
    bulk = lambda G: -(G**3) / 6 - xi * G * X8
    integrated = cancel((bulk(charge * n / 2) - bulk(-charge * n / 2)) / n)
    equal(integrated, -(charge**3) * q2 / 24 - xi * charge * X8)
    equal(free + integrated.subs(charge, 1), (1 - xi) * X8)
    stack = -integrated.subs(xi, 1)
    equal(stack, charge * free + (charge**3 - charge) * q2 / 24)
    print(
        "sphere pushforward, HMM zero modes, HLS X8, Witten spin and tensor checks passed"
    )

    # The virtual bundle from the free twisted fields, with the parity shifts included.
    A = lambda k: sum(z**k for z in roots)
    td0 = 1
    td2 = -A(2) / 24
    td4 = (7 * A(4) + 10 * p2) / 5760  # A-hat after extracting exp(c1/2) from Todd.
    ch = [
        (
            sum((w + c1 / 2) ** k for w in e)
            + (-c1 / 2) ** k
            - sum((z - c1 / 2) ** k for z in roots)
        )
        / factorial(k)
        for k in (0, 2, 4)
    ]
    equal((td0 * ch[2] + td2 * ch[1] + td4 * ch[0]) / 2, free)
    normal_spin = tuple(
        (a * e[0] + b * e[1]) / 2 for a, b in product((1, -1), repeat=2)
    )
    sr = sum(w**4 for w in normal_spin) / 24
    equal(sr, q1**2 / 96 + q2 / 24)
    # In the pure SL2 sector directly check the repository's 4-gon coefficient.
    h = symbols("h")
    trial = free.subs({x: 0, y: 0, t: 0, u: I * h / (2 * pi)})
    S3 = (h**4 + (-h) ** 4) / 2
    c3heat = -Rational(1, 6)
    omega = (-2 * pi * I) ** (-3) * c3heat * factorial(3) * S3
    equal(omega / factorial(4), 2 * pi * I * trial)
    print("half Dolbeault character and H=3 heat descent passed")

    # Q fixed in 2210.07910 (3.17). The two normal roots are -x-y and -t.
    uq = (t - x - y) / 2
    equal(n.subs(u, uq), t * (x + y))
    equal(c4.subs(u, uq), t**2 * ((x + y) ** 2 - x * y))
    central = cancel(24 * stack.subs(u, uq) / (t**2 * x * y))
    equal(central, charge + (charge**3 - charge) * (x + y) ** 2 / (x * y))
    equal(central.subs(y, -x), charge)
    equal(central.subs(y, x) - 1, 4 * charge**3 - 3 * charge - 1)
    print(
        "stack c_L",
        factor(central),
        "interacting equal weights",
        expand(central.subs(y, x) - 1),
    )
    basis = (c1**4, c1 * c1 * c2, c2**2, c1 * c3, c1 * c1 * n, c2 * n, n**2)
    cols = [Poly(f.subs(u, uq), x, y, t).as_dict() for f in basis]
    terms = sorted(set().union(*(c.keys() for c in cols)))
    mat = Matrix([[c.get(k, 0) for c in cols] for k in terms])
    low = Matrix([[c.get(k, 0) for c in cols] for k in terms if k[-1] < 2])
    assert mat.rank() == 7 and low.rank() == 5
    assert low.nullspace() == [
        Matrix([0, 0, 0, -1, 0, 1, 0]),
        Matrix([0, 0, 0, 0, 0, 0, 1]),
    ]
    print(
        "quartic restriction and unwanted terms",
        mat.rank(),
        low.rank(),
        "pure gravity",
        len(low.nullspace()),
    )
    # The mixed generator is +c4. Entries are in the order (n^2,c4).
    tests = Matrix([[4, 3], [0, -1]])
    assert tests.det() == -4
    for chi, c11, title in [(24, 0, "K3"), (4, 8, "P1 x P1")]:
        c = chi * charge + c11 * (charge**3 - charge)
        print(title, expand(c))
    # Finitely many equivariant fixed points on a product of projective lines.
    expr = sum(
        central.subs({x: a * x, y: b * y}, simultaneous=True)
        for a, b in product((1, -1), repeat=2)
    )
    equal(expr, 8 * charge**3 - 4 * charge)


if __name__ == "__main__":
    calibration()
    anomaly()
