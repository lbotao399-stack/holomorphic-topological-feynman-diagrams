"""Core 64 three triangles, two pending arms and affine angle transport."""

from pathlib import Path
from itertools import product
import json
import sympy as sp
from fiber import grounded, entries
from doubled import D, delta

here = Path(__file__).resolve().parent


def face():
    A, a, s, v = sp.symbols("A a s v", positive=True)
    phi = sp.atan(sp.sqrt(A * (s + a) / (s * a)))
    N = A * (s + a) + s * a
    assert (
        sp.simplify(phi.diff(s) * 2 * sp.sqrt(s * a * (s + a)) * N + a**2 * sp.sqrt(A))
        == 0
    )
    assert sp.simplify(phi.diff(A) * 2 * N * sp.sqrt(A) - sp.sqrt(s * a * (s + a))) == 0
    # Model angular moment and primitive at the shifted negative pole.
    r = s * a / (s + a)
    alpha = r * v * v
    assert sp.factor((s * a + alpha * (s + a)) / (s * a) - 1 - v * v) == 0
    Q = sp.sqrt(s + a)
    assert sp.simplify((2 * Q).diff(s) - 1 / Q) == 0
    c = A * a / (A + a)
    assert (
        sp.simplify(
            (2 * sp.atan(sp.sqrt(s / c)) / sp.sqrt(c)).diff(s)
            - 1 / (sp.sqrt(s) * (s + c))
        )
        == 0
    )
    return 5


def graph():
    E = list(
        map(
            tuple,
            json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
                "core_rows"
            ][64]["edges"],
        )
    )
    P = [(5, 6), (1, 6), (1, 5)]
    Q = [(2, 4), (2, 9), (4, 9)]
    L = [(3, 5), (2, 6), (3, 4)]
    T = P + Q + L
    assert set(T) == {e for e in E if not set(e) & {0, 7, 8}}

    def inverse(y):
        return sp.Matrix([sp.prod(y) / (sum(y) * c) for c in y])

    count = 0
    for j, h, k in product((0, 1, 2), repeat=3):
        p, q, line = [
            sp.Matrix(
                [sp.Integer(E.index(e) + 1) * (1 + sp.Rational(n, 17)) for e in block]
            )
            for n, block in ((j, P), (h, Q), (k, L))
        ]
        a, alpha, s = inverse(p)
        b, beta, t = inverse(q)
        M = line + sp.Matrix([alpha, s + t, beta])
        # opposite c,3,d corresponds to C,B,A
        u, v, w = inverse(list(reversed(M)))
        H, Z = grounded(T, list(p) + list(q) + list(line), [1, 3, 9])
        assert entries(H) == sp.Matrix([a + u, v, b + w])
        assert Z == sum(p) * sum(q) * sum(M)
        assert delta([a, alpha, s]) == p and delta([b, beta, t]) == q
        assert delta([w, v, u]) == M
        assert sum(M) == D([u, v, w]) ** 2 / (u * v * w)
        if count == 0:
            base = dict(
                left=list(map(str, [a, alpha, s])),
                right=list(map(str, [b, beta, t])),
                middle=list(map(str, [u, v, w])),
                response=list(map(str, entries(H))),
                cycle=int(Z),
            )
        count += 1
    return dict(base=base, settings=count)


def simplex():
    L = sp.Rational(5, 2)
    val = (1 / L) ** 2 * sp.gamma(L) ** 2 / sp.gamma(1 + 2 * L)
    assert sp.simplify(val - 3 * sp.pi / 4000) == 0
    return str(val)


if __name__ == "__main__":
    print(json.dumps(dict(face=face(), graph=graph(), control=simplex()), indent=2))
