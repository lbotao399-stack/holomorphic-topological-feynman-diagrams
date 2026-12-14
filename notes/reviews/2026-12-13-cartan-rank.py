"""Direct polynomial and spectral tests on the uncombined Cartan coefficient."""

from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json

from sympy import Matrix, Rational, eye, ones, zeros, symbols, Poly, expand

SRC = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)
N, t, a, b, c = symbols("N t a b c")
U, V, W = a * a, b * b, c * c


def bound(k):
    # pi/4 = atan(1/2) + atan(1/3).
    return sum(
        Q((-1) ** j, (2 * j + 1) * m ** (2 * j + 1)) for j in range(k) for m in (2, 3)
    )


lo, hi = (Rational((4 * bound(k)) ** 2) for k in (56, 57))
assert 9 < lo < hi < 10


def floor_pos(p):
    # For a quadratic on [lo,hi], bound by its minimum Bernstein coefficient.
    p = Poly(p, t)
    assert p.degree() <= 2
    end = p.eval(lo)
    mid = end + (hi - lo) * p.diff().eval(lo) / 2
    small = min(end, mid, p.eval(hi))
    assert small > 0
    val = int(small * 10**18)
    assert val > 0
    return val


def shifted(p, k):
    poly = Poly(expand(p).subs(N, N + k), N)
    return [floor_pos(poly.nth(i)) for i in range(poly.degree() + 1)]


def contact():
    values = json.loads((SRC / "resolve.json").read_text())["bare_six_loop"]

    def entry(k, j):
        r, s = map(Rational, values[k][j])
        return r + s * t

    A = sum(entry(k, 3) * N**k for k in (2, 4, 6))
    B = sum(entry(k, 3) * N**k for k in (1, 3, 5))
    d, e, f = (sum(entry(k, j) * N**k for k in (1, 3, 5)) for j in range(3))
    # Determinants [01],[02],[12] = (b-c,a+c,b-a)/2.
    D = ((a + c) ** 6 + (a - c) ** 6 - (a + b) ** 6 - (b - a) ** 6) / 64
    S = (U - V) * (V - W) * (W - U)
    H = expand(
        d * D
        + e * U * (V - W) * (U + V + W)
        + f * (V - W) * (U * (V + W) + V * W)
        + B * S
    )
    cyc = lambda p: p.xreplace({a: b, b: c, c: a})
    assert expand(H + cyc(H) + cyc(cyc(H)) - 3 * B * S) == 0

    def form(P):
        poly = Poly(P, a, b, c)
        # Recover coefficients using only monomials in the undivided sextic.
        x = poly.coeff_monomial(a**4 * c**2)
        y = -poly.coeff_monomial(a**2 * c**4)
        z = poly.coeff_monomial(c**6)
        h = poly.coeff_monomial(b**2 * c**4) - z
        assert (
            expand(
                P
                - (W - V) * (x * U**2 - y * U * (V + W) + z * (V + W) ** 2 + h * V * W)
            )
            == 0
        )
        return x, y, z, h

    T = expand((N - 2) * H + (3 * B + 6 * (N - 1) * A / N) * S)
    x, y, z, h = form(H)
    X, Y, Z, L = form(T)

    def pos(v, w, u, p, shift):
        return [shifted(r, shift) for r in (v, w, u, p, 4 * v * u - w * w)]

    change = expand(3 * B + 6 * A * (N - 2) / N - 4 * z - h)
    return dict(
        common=[floor_pos(entry(k, 3)) for k in range(1, 7)],
        paired=pos(x, y, z, h, 2),
        trace=pos(X, Y, Z, L, 5),
        small=[
            [
                floor_pos(r.subs(N, k))
                for r in (
                    Y,
                    X - Y,
                    Y**2 - 4 * X * Z,
                    -T.subs({a: 2, b: 0, c: 3}),
                    T.subs({a: 15, b: 0, c: 16}),
                )
            ]
            for k in (3, 4)
        ],
        complement=[shifted(3 * B - x, 3), shifted(4 * z + h - 3 * B, 3)],
        standard_small=[
            floor_pos((change if k == 3 else -change).subs(N, k)) for k in range(3, 7)
        ],
        standard_large=shifted(change, 7),
    )


def spectrum(n):
    # Symmetric tensors in the basis e_i-e_n of the trace-zero vectors.
    F = eye(n)[:, : n - 1] - eye(n)[:, n - 1 :] * ones(1, n - 1)
    frames = []
    for i, j in combinations_with_replacement(range(n - 1), 2):
        v = F[:, i] * F[:, j].T
        frames.append(v if i == j else v + v.T)
    R = Matrix([list(u) for u in frames])
    D = Matrix([[u[i, i] for u in frames] for i in range(n)])
    traces = ones(1, n) * D
    ginv = (R * R.T).inv()
    gram = ginv * D.T * D
    pair = ginv * traces.T * traces
    # Measure their joint eigenvalues with a separating linear combination.
    expected = {Rational(n - 1, n) + n - 1: 1}
    if n >= 3:
        expected[Rational(n - 2, n)] = n - 1
    if n >= 4:
        expected[0] = n * (n - 3) // 2
    assert gram * pair == pair * gram == Rational(n - 1, n) * pair
    assert pair * pair == (n - 1) * pair
    assert (gram + pair).eigenvals() == expected
    return [n, len(frames), [[str(v), m] for v, m in expected.items()]]


if __name__ == "__main__":
    print(
        json.dumps(
            dict(checks=contact(), spectra=[spectrum(n) for n in range(2, 9)]), indent=2
        )
    )
