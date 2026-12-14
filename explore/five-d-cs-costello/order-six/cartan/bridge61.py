"""Conic and simultaneous cubic transport coordinates for six-loop core 61."""

from pathlib import Path
from itertools import product
import json
import sympy as sp
from fiber import grounded, entries
from doubled import D, delta

here = Path(__file__).resolve().parent
a, H, G, K, v, w, z, p = sp.symbols("a H G K v w z p")
T = H * (G + K) + G * K
d1 = (v + w) * z + v * w
d2 = (G + K - v - w) * (H - z) + (G - v) * (K - w)
F = z + a * d1
J = H - z + a * d2
Q = (
    H * (v + w) * (G + K - v - w)
    + (G + K - v - w) * v * w
    + (v + w) * (G - v) * (K - w)
)
Y = z * (H - z) + a * (H - z) * d1 + a * z * d2
m = (T - 2 * H * v) / (H + G)
n = (T * v - (H + K) * v**2) / (H + G)


def graph():
    E = list(
        map(
            tuple,
            json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
                "core_rows"
            ][61]["edges"],
        )
    )
    tri = [(3, 6), (4, 6), (3, 4)]
    E1 = [(4, 8), (1, 8), (0, 8)]
    E2 = [(3, 9), (1, 9), (0, 9)]
    assert set(tri + E1 + E2) == {e for e in E if not set(e) & {2, 5, 7}}
    jac = sp.factor(sp.Matrix([m, n]).jacobian([H, G]).det())
    assert (
        sp.factor(jac + v**2 * (G * H - G * K + H * K + 2 * K * v) / (G + H) ** 3) == 0
    )
    count = 0
    for i, j, k in product((0, 1, 2), repeat=3):
        s, b, c = [
            sp.Matrix(
                [sp.Integer(E.index(e) + 1) * (1 + sp.Rational(h, 31)) for e in group]
            )
            for h, group in [(i, tri), (j, E1), (k, E2)]
        ]
        r = sp.Matrix([sp.prod(s) / (sum(s) * q) for q in s])
        assert delta(r) == s
        B = b + sp.Matrix([r[0], 0, 0])
        C = c + sp.Matrix([r[1], 0, 0])
        g = B / D(B)
        f = C / D(C)
        tot = g + f
        M, U = grounded(tri + E1 + E2, list(s) + list(b) + list(c), [0, 1, 6])
        assert entries(M) == sp.Matrix(list(reversed(tot))) / D(tot) + sp.Matrix(
            [0, 0, r[2]]
        )
        assert U == sum(s) * D(tot) / (D(g) * D(f))
        scale = tot[2]
        test = {
            H: tot[0] / scale,
            G: tot[1] / scale,
            K: 1,
            z: g[0] / scale,
            v: g[1] / scale,
            w: g[2] / scale,
            a: r[2] * scale,
        }
        assert jac.subs(test) != 0
        assert sp.factor(Y.subs(test)) > 0
        if not count:
            out = dict(
                point={str(q): str(u) for q, u in test.items()},
                det=int(U),
                shape=[str(b.subs(test)) for b in (m, n)],
                jacobian=str(jac.subs(test)),
            )
        count += 1
    return dict(checks=count, base=out)


def root(q):
    return -q.subs(z, 0) / q.diff(z)


def classes():
    S = z * (H - z)
    poles = [d1, d2, F, J]
    assert (
        sp.factor(Y - (z * J + a * (H - z) * d1))
        == sp.factor(Y - ((H - z) * F + a * z * d2))
        == 0
    )
    assert sp.expand(Y.diff(w) - a * (H * v - G * z)) == 0
    Yp = Y.subs(z, p)
    w0 = -Yp.subs(w, 0) / Yp.diff(w)
    assert sp.cancel(Yp.subs(w, w0)) == 0
    assert sp.cancel(Q - (H + G) * (-w * w + m * w + n)) == 0
    assert (
        sp.factor(
            (d1 * J).subs(z, root(d2)) + Q * (G - v) * (K - w) / (G + K - v - w) ** 2
        )
        == 0
    )
    assert sp.factor((d2 * F).subs(z, root(d1)) + Q * v * w / (v + w) ** 2) == 0
    checks = 0
    for q in poles:
        sq = sp.factor(S.subs(z, root(q)) * q.diff(z) ** 2)
        assert sp.degree(sq, w) <= 2
        checks += 1
    for poly in (d1 * d2, d1 * J, d2 * F):
        for f in (poly.subs(z, 0), poly.subs(z, H), sp.expand(poly).coeff(z, 2)):
            assert sp.degree(f, w) <= 2
            checks += 1
    return dict(conics=checks, affine_inverse=str(sp.factor(w0)))


def transport():
    u, r, s = sp.symbols("u r s")
    for P in (w * (w * w - u * w - r), (w - 1) * (w * w - u * w - r)):
        R = P.subs(w, p)
        assert (
            sp.cancel(
                (R - P) / (w - p) ** 2
                + (P.diff(w) + R.diff(p)) / (2 * (w - p))
                - (w - p) / 2
            )
            == 0
        )
    # A rational scalar in the Y channel becomes a fixed conic by using p as coordinate.
    expr = sp.cancel((H * s * s / (1 + s * s)) * (H - H * s * s / (1 + s * s)))
    assert expr == sp.cancel((H * s / (1 + s * s)) ** 2)
    return 3


if __name__ == "__main__":
    print(
        json.dumps(
            dict(graph=graph(), classes=classes(), transport=transport()), indent=2
        )
    )
