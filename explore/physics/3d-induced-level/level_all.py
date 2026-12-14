"""Full finite-spin check with B and all positive ghosts retained."""

import json
from flint import fmpq
from pure_bound import apply, basis, insert, word


def shifted(m, q):
    out = apply({m: 1}, q)
    for j, (h, d) in enumerate(m):
        if h:
            break
        word(out, ((5, d + 1),) + m[:j] + m[j + 1 :], fmpq(1))
    return out


def check(J, q):
    result = {}
    classes = {}
    for R in (0, 1, 2):
        tab = {}
        rows = []
        for a in range(J + 1):
            D = {}
            last = len(tab)
            n = 0
            for m in basis(a, R, J):
                n += 1
                insert(D, apply({m: 1}, q))
                insert(tab, shifted(m, q))
            if n:
                rows.append([a, n, len(D), len(tab) - last])
        result[R] = rows
        classes[R] = sum(n - r for a, n, d, r in rows) - sum(
            r for a, n, d, r in result.get(R - 1, [])
        )
    for R in (0, 1):
        assert all(d == r for a, n, d, r in result[R])
    for a, n, d, r in result[2]:
        expected = (
            0 if a < 3 else (int(J >= a + 2) - int(a == 3 and J >= 5)) + int(J >= a + 3)
        )
        assert r - d == expected
    assert classes[0] == int(J == 0)
    assert classes[1] == 2 * int(J >= 1) + int(J >= 2)
    assert classes[2] == ([0, 0, 0, 3, 7][J] if J < 5 else 3 * ((3 * J - 5) // 2))
    return dict(J=J, q=q, counts=result, cohomology=list(classes.values()))


def ring():
    import sympy as sp

    u, v, x, y = sp.symbols("u v x y")
    # Solve the actual four-step lifting test over the rational function field.
    G = sp.groebner(
        [u * x * x + v * y * y, u * x**3 + v * y**3],
        x,
        y,
        order="lex",
        domain=sp.QQ.frac_field(u, v),
    )
    assert (
        sp.simplify(G.reduce((u * x + v * y) ** 3)[1] - v * (v**2 - u**2) * y**3) == 0
    )
    assert all(G.reduce(x**i * y ** (4 - i))[1] == 0 for i in range(5))
    # The nontrivial coefficient relations in (1)--(3).
    s, t, r, T = sp.symbols("s t r T")
    f, A, D = map(sp.Function, ("f", "A", "D"))

    def G1(s, t):
        return (r + (s + t - T / 2) / 2) * t * (f(s + t) - f(s))

    def b(s, t):
        return t * (A(s + t) - A(s)) + D(t)

    def L(s, t):
        return -t * (s**2 + s * (t - T / 2)) * f(t) / (2 * v) - s * (t * A(t) + D(t))

    assert (
        sp.expand(
            L(r + s, t)
            - L(r, t)
            - L(r + t, s)
            + L(r, s)
            - (t * G1(t, s) - s * G1(s, t)) / v
            - (t * b(t, s) - s * b(s, t))
        )
        == 0
    )
    return dict(
        reduced_basis=[str(p.as_expr()) for p in G.polys],
        cubic=str(sp.factor(G.reduce((u * x + v * y) ** 3)[1])),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                symbolic=ring(),
                raw=[check(j, q) for q in ((1, 2), (1, -3)) for j in range(11)],
            ),
            indent=2,
        )
    )
