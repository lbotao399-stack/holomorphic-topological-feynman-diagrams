"""Exact checks on the two highest-weight families and the four-form projection."""

from itertools import permutations, product

from sympy import Matrix, Rational, expand, eye, factorial, symbols

k = Matrix(symbols("k:3"))
u = Matrix(symbols("u:3"))
v = Matrix(symbols("v:3"))
Q = Matrix(symbols("Q:3"))
x = Matrix(symbols("x:3"))
q = Matrix(symbols("q:3"))


def wedge(a, b):
    return a * b.T - b * a.T


def two_form(name):
    a, b, c = symbols(name + ":3")
    return Matrix(((0, a, b), (-a, 0, c), (-b, -c, 0)))


def directional(z, f):
    return sum(a * f.diff(b) for a, b in zip(z, k, strict=True))


def check(d):
    sign = (-1) ** d
    m = d - 2

    def leading(a, b):
        if d % 2:
            return k[0] ** (d - 1) * Matrix.hstack(k, a, b).det()
        return k[0] ** m * wedge(k, a)[0, 1] * wedge(k, b)[0, 1]

    def lift(p, F, G):
        if d % 2:
            return -(p[0] ** m) * (F[0, 1] * G[0, 2] - F[0, 2] * G[0, 1])
        return -(p[0] ** m) * F[0, 1] * G[0, 1]

    F, G = two_form("f"), two_form("g")
    coeff = Matrix(3, 3, lambda i, j: leading(eye(3)[:, i], eye(3)[:, j]))
    total = sum(
        F[i, j] * G[l, n] * coeff[j, n].diff(k[i], k[l])
        for i, j, l, n in product(range(3), repeat=4)
        if i != j and l != n
    )
    assert not expand(total + (d + sign) * (d + 1 - sign) * lift(k, F, G))
    mid = (directional(u, leading(Q, v)) - directional(v, leading(u, Q))) / (
        2 * (d + sign)
    )
    last = lift(k, wedge(Q, u), wedge(Q, v)) / 4
    full = lift(k, wedge(k - Q / 2, u), wedge(-k - Q / 2, v))
    assert not expand(full - leading(u, v) - mid - last)

    def action(form):
        return wedge(q, form.T * x)

    t = symbols("t")
    raw = (
        (k - Q / 2).dot(x) * lift(k + t * q / 2, F, G)
        + (-k - Q / 2).dot(x) * lift(k - t * q / 2, F, G)
        + t * lift(k + t * q / 2, action(F), G)
        + t * lift(k - t * q / 2, F, action(G))
    )
    strict = raw.subs(t, 1) - raw.subs(t, 0) - raw.diff(t).subs(t, 0)
    # For these highest-weight lifts only k[0] occurs explicitly.
    terms = []
    for j in range(1, m + 1):
        base = lift(k, action(F), G) + (-1) ** j * lift(k, F, action(G))
        if j > 1:
            scale = 2 * k.dot(x) if j % 2 else -Q.dot(x)
            # The transport prefactor is outside the derivatives.
            transport = scale * lift(k, F, G).diff(k[0], j)
        else:
            transport = 0
        terms.append((q[0] / 2) ** j * (base.diff(k[0], j) + transport) / factorial(j))
    assert not expand(strict - sum(terms))

    if d % 2 == 0:

        def H(z):
            return d * directional(q, leading(q, z)) + directional(z, leading(q, q))

        first = (
            u.dot(x) * H(v)
            - v.dot(x) * H(u)
            - k.dot(x) * (directional(u, H(v)) - directional(v, H(u))) / d
        ) / (2 * (d + 1))
        L, R = wedge(k, u), wedge(-k, v)
        direct = lift(k + t * q / 2, action(L), R) + lift(k - t * q / 2, L, action(R))
        assert not expand(first - direct.diff(t).subs(t, 0))


def marked():
    F = Matrix(4, 4, lambda i, j: symbols(f"w{i}{j}"))
    F = F - F.T
    total = 0
    for p in permutations(range(4)):
        i, j, l, n = p
        sign = (-1) ** sum(a > b for h, a in enumerate(p) for b in p[h + 1 :])
        total += sign * (F[i, j] * F[n, l] - F[i, l] * F[n, j])
    pfaffian = F[0, 1] * F[2, 3] - F[0, 2] * F[1, 3] + F[0, 3] * F[1, 2]
    assert not expand(total / 24 + Rational(2, 3) * pfaffian)


if __name__ == "__main__":
    for degree in range(2, 12):
        check(degree)
    marked()
    print("degrees 2 through 11, four-form coefficient -2/3")
