"""Exterior and matrix checks for the local projective formula."""

from itertools import product
import json
from sympy import Matrix, eye, expand, integrate, symbols, zeros, kronecker_product


def wedge(a, b):
    out = {}
    for m, f in a.items():
        for n, g in b.items():
            if m & n:
                continue
            sign = (-1) ** sum(
                (n % (1 << i)).bit_count() for i in range(6) if m >> i & 1
            )
            out[m | n] = out.get(m | n, 0) + sign * f * g
    return {m: expand(v) for m, v in out.items() if expand(v)}


def add(*terms):
    out = {}
    for f, a in terms:
        for m, v in a.items():
            out[m] = out.get(m, 0) + f * v
    return {m: expand(v) for m, v in out.items() if expand(v)}


def geometry():
    # 0..2 are common generators. 3..5 are difference contractions.
    h = [{1 << i: 1} for i in range(3)]
    iota = [{1 << (3 + i): 1} for i in range(3)]
    L = add(*[(1, wedge(a, b)) for a, b in zip(h, iota)])
    L2 = wedge(L, L)
    d = symbols("d0:3")
    s = symbols("s0:3")
    D = add(*zip(d, h))
    S = add(*zip(s, iota))
    B = add((sum(a * b for a, b in zip(d, s)), L2), (1, wedge(wedge(D, L), S)))
    # Compute using curvature at all six real axes.
    F = [
        [add((int(i == j), L), (1, wedge(h[i], iota[j]))) for j in range(3)]
        for i in range(3)
    ]
    axes = []
    for j in range(3):
        u = add(*[(d[i], F[i][j]) for i in range(3)])
        v = add(*[(s[i], F[j][i]) for i in range(3)])
        X = add((1, u), (-1, v))
        Y = add((1, u), (1, v))
        axes += [(1, wedge(X, X)), (-1, wedge(Y, Y))]
    assert not add((4, B), *axes)
    lap = {m: sum(4 * f.diff(a, b) for a, b in zip(d, s)) for m, f in B.items()}
    assert not add((1, lap), (-16, L2))

    def partial(U):
        return add(
            *[
                (1, wedge(iota[i], {m: f.diff(d[i]) for m, f in U.items()}))
                for i in range(3)
            ]
        )

    C = add((sum(a * b for a, b in zip(d, s)), L), (1, wedge(D, S)))
    assert not partial(B) and not partial(C) and not partial(wedge(C, C))
    assert not wedge(S, add((1, B), (-sum(a * b for a, b in zip(d, s)), L2)))
    return dict(curvature_entries=len(B), laplacian_multiple=16)


def matrices():
    # Directly symmetrize the two transverse multiplication orders.
    A, B, R = symbols("A B R")
    u = eye(2)
    I = eye(4)
    delta = []
    for i, j in product(range(2), repeat=2):
        E = zeros(2)
        E[i, j] = 1
        c = int(i == j)
        delta.append(
            R * c * I
            + A * kronecker_product(c * u - E, u)
            - B * kronecker_product(u, c * u - E)
        )
    a, b, c, d = delta
    D = ((a * d + d * a - b * c - c * b) / 2).applyfunc(expand)
    P = I[[0, 2, 1, 3], :]
    assert D == (
        (R**2 + (A - B) * R - (A**2 + B**2) / 2) * I - A * B * (I - P)
    ).applyfunc(expand)
    return D


def table():
    A, B, R, x = symbols("A B R x")
    y = 1 - x
    a, b = symbols("a b")
    D = matrices()

    def evaluate(shifts, closed):
        u, w, v, z = shifts
        alpha, beta = closed
        j = w - u
        l = z - v
        p = x * j + y * l
        r = u + w - v - z
        # Work before cancellation of the two singular endpoint denominators.
        q = (
            -(
                (8 - 2 * p) * (1 / x + 1 / y)
                + 2 * j / x
                + 2 * l / y
                + 4 / x**2
                + 4 / y**2
            )
            / 3
        )
        if (alpha, beta) == (1, 1):
            s = Matrix([0, 1, -1, 0])
            mat = (s.T * D * s)[0]
            n = 2
        else:
            mat = D[0, 0]
            n = 1
        f = (
            x
            * x
            * y
            * y
            * (mat.subs({A: 2 * alpha / x, B: 2 * beta / y, R: r}) + n * q)
            / 4
        ).cancel()
        # Orders through two, enough for both derivative placements.
        return integrate(expand(f * (1 - p + p * p / 2)), (x, 0, 1)).expand()

    r = evaluate((-a / 2, b / 2, a / 2, -b / 2), (0, 0))
    s = evaluate((0, a, 0, b), (1, 0))
    t = evaluate((0, a, 0, b), (1, 1))
    vals = [
        r.subs({a: 0, b: 0}),
        r.coeff(a, 1).coeff(b, 1),
        s.coeff(a, 1).coeff(b, 0),
        t.coeff(a, 1).coeff(b, 1),
    ]
    assert [str(v) for v in vals] == ["-1/3", "-1/20", "1/4", "-2/5"]
    return [str(v) for v in vals]


if __name__ == "__main__":
    print(json.dumps(dict(geometry=geometry(), two_site=table()), indent=2))
