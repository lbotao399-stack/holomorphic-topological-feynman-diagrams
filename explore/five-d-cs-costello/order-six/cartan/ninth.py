"""A fixed-curve coordinate on every triangular chart and meromorphic transport checks."""

from pathlib import Path
import json
import sympy as sp
from itertools import product
from fiber import routing, entries, star

here = Path(__file__).resolve().parent
y, z, r, t = sp.symbols("y z r t")


def parameterization(E, row):
    s, m, v = row["chosen"]
    R = [e for e in E if not set(e) & set(row["triangle"] + [s])]
    pair = [E[j] for j in row["lengths"]]
    free = [e for e in R if e not in pair]
    E0 = routing(R, row["terminals"])
    U = row["neighbours"]
    V = routing(R, U)[1:, :]
    W = routing(R, [i for i in U if i != m] + [m])[1:, :]
    col = E0[:, R.index(pair[0])]
    H = star(list(map(sp.Rational, row["metric"])))

    def data(sub):
        L = sp.diag(*[sp.Rational(sub[e]) if e in sub else E.index(e) + 1 for e in R])
        D = E0 * L * E0.T - sp.diag(0, H)
        A = D.det()
        J = V * L * E0.T
        idx = row["neighbours"].index(m)
        M = entries(J * D.adjugate() * J.T - A * V * L * V.T)[idx]
        c = ((W[0, :] - W[1, :]) * L * E0.T * D.adjugate() * col)[0]
        c -= (W[0, :] - W[1, :])[R.index(pair[0])] * A
        B = (E0 * L * E0[:1, :].col_join(V).T).det()
        return sp.Matrix(
            [A, M, c, B, *entries(J * D.adjugate() * J.T - A * V * L * V.T)]
        )

    return pair, free, data


def pencil(data, edges):
    grid = list(product([0, 1], repeat=4))
    values = {g: data(dict(zip(edges, g))) for g in grid}
    for j in range(4):
        for g in grid:
            if g[j]:
                values[g] -= values[g[:j] + (0,) + g[j + 1 :]]
    A, D, h, B, *arms = sum(
        (w * sp.prod(x**b for x, b in zip((y, z, r, t), g)) for g, w in values.items()),
        sp.zeros(7, 1),
    )
    A, D = sp.expand(A), sp.expand(D)
    g = A.diff(y)
    assert sp.expand(g - A.diff(z)) == sp.expand(g + D.diff(y, z)) == 0, (
        g,
        A.diff(z),
        D.diff(y, z),
    )
    zero = {y: 0, z: 0}
    a = A.subs(zero)
    b = D.subs(zero)
    d, e = D.diff(y).subs(zero), D.diff(z).subs(zero)
    assert h.diff(y) == h.diff(z) == 0
    return a, g, b, d, e, h, A, B, arms


def control(arms, A, B, k):
    eps = sp.Rational(1, 100)
    scale = sp.Rational(547600, 5469)
    s = sp.Rational(6, 5) * r
    assert sp.cancel(k.subs(t, s) + sp.Rational(443, 37)) == 0
    assert sp.cancel(k.diff(t).subs(t, s) + 81200 / (1369 * r)) == 0
    A, B, *arms = [sp.expand(f.subs(t, s)) for f in [A, B, *arms]]
    g = A.diff(y)
    assert sp.expand(B + 2 * r * (6 * r + 11 * z)) == 0
    assert sp.expand(g - 20 * (1573 * r - 2455) / 5469) == 0
    a = A.subs({y: 0, z: 0})
    u, w = sp.symbols("u w")
    Z = (74 * w - 6 * r) / 11
    Y = (scale * u**2 - a) / g - Z
    assert sp.cancel(A.subs({y: Y, z: Z}) - scale * u * u) == 0
    assert sp.cancel(B.subs({y: Y, z: Z}) + 148 * r * w) == 0
    minima = []
    for f in [Y, Z] + [h.subs({y: Y, z: Z}) for h in arms]:
        pol = sp.Poly(sp.cancel(g * f).subs({u: 1 + u, w: 1 + w, r: 5 + r}), u, w, r)
        bound = pol.nth(0, 0, 0) - sum(
            abs(v) * eps ** sum(m) for m, v in pol.terms() if sum(m)
        )
        assert bound > 0
        minima.append(str(bound))
    R = (1573 * r - 2455) / r
    f = sp.log(R) / 2455
    assert sp.cancel(f.diff(r) - 1 / (r * (1573 * r - 2455))) == 0
    multiplier = 2 * eps**2 * 1369 * 5469 / (148 * (1 + eps) * 81200 * 22 * 20 * 2455)
    return dict(
        lower=minima,
        coefficient=str(multiplier),
        log_argument=str(R.subs(r, 5 + eps) / R.subs(r, 5)),
    )


def equations():
    v, p, k = sp.symbols("v p k")
    P = v**4 - 2 * k * v * v + 1
    Q = P.subs(v, p)
    # Multiply the equation for d_p nu by sqrt(P)*sqrt(Q).
    change = Q.diff(p) / (2 * (v - p)) + Q / (v - p) ** 2
    exact = -P.diff(v) / (2 * (v - p)) + P / (v - p) ** 2
    assert sp.cancel(change - exact - (v * v - p * p)) == 0
    # Sqrt(P) times derivative of sqrt(P)*g.
    for j in range(20):
        u = v**j
        f = P * u.diff(v) + P.diff(v) * u / 2
        assert sp.Poly(f, v).LC() == j + 2
    for j in range(1, 20):
        u = (v - p) ** (-j)
        f = sp.cancel((P * u.diff(v) + P.diff(v) * u / 2) * (v - p) ** (j + 1))
        assert sp.expand(f.subs(v, p) + j * Q) == 0
        assert (
            sp.expand(f.diff(v).subs(v, p) - (sp.Rational(1, 2) - j) * Q.diff(p)) == 0
        )
    return 59


def main():
    rows = json.loads((here / "fiber.json").read_text())["cores"]
    census = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    out = {}
    for k, row in rows.items():
        E = list(map(tuple, census[int(k)]["edges"]))
        pair, free, data = parameterization(E, row)
        a, g, b, d, e, h, A, B, arms = pencil(data, pair + free[:2])
        vals = {r: E.index(free[0]) + 1, t: E.index(free[1]) + 1}
        c = sp.expand(a + d + e)
        D = sp.expand(d * e + g * b)
        assert sp.expand(c * c - 4 * D - h * h) == 0
        assert h.subs(vals)
        assert (D == 0) == row["box"]["split"]
        entry = dict(
            lengths=[E.index(e) for e in free], c=str(sp.factor(c)), h=str(sp.factor(h))
        )
        if D:
            sign = sp.sign(h.subs(vals))
            ratio = sp.cancel(c / (sign * h))
            deriv = ratio.diff(t).subs(vals)
            assert deriv and ratio.subs(vals) ** 2 != 1
            # Fix the normalized shape, eliminate t and verify the recovered test point.
            target = sp.Symbol("target")
            F = c - target * sign * h
            inv = sp.factor(-F.subs(t, 0) / F.diff(t))
            assert sp.cancel(F.subs(t, inv)) == 0
            assert inv.subs({r: vals[r], target: ratio.subs(vals)}) == vals[t]
            assert all(sp.degree(g, r) <= 1 for g in sp.fraction(inv))
            entry.update(
                shape=str(ratio.subs(vals)), derivative=str(deriv), inverse=str(inv)
            )
        if k == "50":
            entry["control"] = control(arms, A, B, ratio)
        out[k] = entry
    return dict(cores=out, checks=equations())


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
