"""Core 58, a terminal and a second star sharing two vertices."""

from pathlib import Path
from itertools import product
import json
import sympy as sp
from fiber import grounded, entries, routing

here = Path(__file__).resolve().parent
y, z, rho, s, w, l = sp.symbols("y z rho sigma W lambda")


def tree(S, W, q, L):
    return sp.Matrix([S / L, (1 - S) / L, W * q - S * (1 - S) / L, W * (1 - q)])


def identities():
    a, b, c, m, n = sp.symbols("a b c m n")
    Z = tree(s, w, rho, l)
    assert sp.factor(Z.jacobian([s, w, rho, l]).det() * l**3 / w) in (1, -1)
    u, v, t, r = Z
    R = sp.Matrix([[u + v, u], [u, r + t + u]])
    F = sp.Matrix([-s, 1])
    assert sp.simplify(R.inv() - sp.diag(l, 0) - F * F.T / w) == sp.zeros(2)
    d = sp.Matrix([s * (1 - rho), rho])
    assert sp.simplify(R * d - sp.Matrix([u, t + u])) == sp.zeros(2, 1)
    assert sp.simplify(t + u - d.dot(R * d) - w * rho * (1 - rho)) == 0
    H = sp.Matrix([[a + l, b], [b, c]]).inv()
    assert sp.factor(entries(H).jacobian([a, b, c]).det() / H.det() ** 3) in (1, -1)
    A = y + z + a
    D = (b - y) * A + (m - y) * (n - y)
    assert (
        sp.factor(
            sp.discriminant(sp.expand(D.subs(z, c - a - y)), y)
            - (c * c - 2 * c * (2 * b - m - n) + (m - n) ** 2)
        )
        == 0
    )
    return 6


def main():
    edges = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][58]["edges"]
    row = json.loads((here / "fiber.json").read_text())["cores"]["58"]
    E = list(map(tuple, edges))
    rem = [(1, 9), (0, 9), (1, 8), (4, 8), (0, 8), (0, 7)]
    S = [(2, 4), (2, 7), (2, 9)]
    assert set(rem + S) == set(e for e in E if not set(e) & set(row["triangle"]))
    terms = [4, 7, 1]
    ini = list(map(sp.Integer, [E.index(e) + 1 for e in rem + S]))
    Y, Z, u, v, t, r = ini[:6]
    H0, U = grounded(rem + S, ini, terms)
    assert U == sp.Rational(row["determinant"])
    L = 1 / (u + v)
    sig = u * L
    W = t + r + u * (1 - sig)
    q = 1 - r / W
    B = H0.inv() - sp.diag(L, 0)
    F = sp.Matrix([-sig, 1])
    N = sp.Matrix([sig * (1 - rho), rho])
    E0 = routing(rem, terms)
    K = E0[:1, :].col_join(routing(rem, [4, 7, 9])[1:, :])
    count = 0
    fixed = {}
    for i, j, k in product((0, -1, 1), repeat=3):
        f = lambda n: 1 + sp.Rational(n, 100000)
        L1, W1, q1 = L * f(i), W * f(j), q * f(k)
        H = (B + sp.diag(L1, 0)).inv()
        G = (B - F * F.T / W1).inv()
        u, v, t, r = tree(sig, W1, q1, L1)
        R = sp.Matrix([[u + v, u], [u, r + t + u]])
        assert G == (H.inv() - R.inv()).inv()
        d = G * N
        h = d[0] - d[1]
        sign = sp.sign(h.subs(rho, q1))
        target = sp.factor((2 * G[0, 1] - sum(d)) / (sign * h))
        shape = target.subs(rho, q1)
        deriv = target.diff(rho).subs(rho, q1)
        assert deriv and shape**2 != 1
        eq = sp.fraction(sp.cancel(target - shape))[0]
        assert -eq.subs(rho, 0) / eq.diff(rho) == q1
        n = N.subs(rho, q1)
        m = G * n
        J = W1 * q1 * (1 - q1)
        A = Y + Z + J - n.dot(m)
        C = Z + Y * (1 - sig) * (1 - q1) + J
        delta = m - Y * sp.ones(2, 1)
        recovered = entries(G - Y * sp.ones(2) + delta * delta.T / A)
        lens = [Y, Z, u, v, t, r]
        Q = sp.diag(*lens)
        a, b = A * (R - H).det(), C * R.det()
        assert a == (E0 * Q * E0.T - sp.diag(0, H)).det()
        assert b == abs((E0 * Q * K.T).det())
        assert min(lens + list(recovered) + list(entries(H)) + [A, C]) > 0
        assert grounded(rem + S, lens + list(recovered), terms) == (H, b * b / a)
        assert (
            a**9 / b**24 * (H.det() ** 3 * W1 / L1**3) ** 2
            == A**9 / C**24 * L1**9 * H.det() ** 15 / W1**13 / G.det() ** 9
        )
        if not i:
            fixed[j, k] = (recovered, A, C, shape, deriv)
        else:
            assert (recovered, A, C, shape, deriv) == fixed[j, k]
        if (i, j, k) == (0, 0, 0):
            assert lens + list(recovered) == ini
            out = dict(
                tree=list(map(str, [sig, W, q, L])),
                pencil=list(map(str, [A, C, a, b])),
                shape=str(shape),
                derivative=str(deriv),
                cycle=int(U),
            )
        count += 1
    return dict(identities=identities(), base=out, checks=count)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
