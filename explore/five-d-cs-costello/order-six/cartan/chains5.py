"""Logarithmic transport in the two adjacent five-loop terminal charts."""

from itertools import combinations
from pathlib import Path
import json

import sympy as S
from diagonal5 import u, l, w, g, f, h, D, a, b, c, d, e, G

here = Path(__file__).resolve().parent
v, L, z = S.symbols("v L z")


def eq(x, y=0):
    diff = S.cancel(x - y)
    assert diff == 0, diff


def inner():
    X = v - w
    Y = L - w
    A = X + Y
    B = w * A + X * Y
    R = h * A - (g - f) ** 2
    W = f * X + g * Y
    C = D.subs({u: v, l: L})
    eq(A * C, B * R - W**2)
    arms = [B - W, R - W, W]
    pairs = [R, B, B + R - 2 * W]
    for i, T in enumerate(arms):
        eq(A * C + T * T, pairs[i - 1] * pairs[i - 2])
    row = [A, C, *arms, *pairs]
    assert len(row) == 8
    for p in row:
        assert S.degree(p, v) == S.degree(p, L) == 1
    for p, q in combinations(row, 2):
        r = S.resultant(p, q, v)
        assert r != 0 and S.degree(r, L) <= 2
    for p in row:
        t = -p.subs(v, 0) / p.diff(v)
        for q in [A, C]:
            if q == p:
                continue
            y = S.cancel(q.subs(v, t))
            num, den = y.as_numer_denom()
            assert S.degree(den, L) <= 1 and S.degree(num, L) <= 2
    return dict(sites=len(row), pairs=len(list(combinations(row, 2))))


def exterior():
    checks = json.loads((here / "diagonal5.json").read_text())
    p = a * b + (a + b) * G
    eq((c + d) * p + (a + b) * c * d, D * (D - e * u))
    eq((a + b) * c * (b + d) - (c + d) * b * (a + c), (b - c) * (b * c - a * d))
    eq(G * (a + b) + b * (a + c), g * D)
    eq(G * (a + b) * c + e * G * (a + c), (h - f) * G * D)
    eq(G * (c + d) + c * (b + d), (u - w) * D)
    eq(G * (c + d) * b + e * G * (b + d), (l - w + g - f) * G * D)
    # Square identities, with each shifted numerator replaced as checked above.
    for prod, rep, ratio in [
        (
            G * (a + b) * g * D * (h - f) * G * D / (b**3 * c * (a + c) ** 3),
            g * (h - f) * (w - g) * (a + b) * (a + c),
            D**2 * G / (b**2 * c * (a + c) ** 2),
        ),
        (
            G
            * (c + d)
            * (u - w)
            * D
            * (l - w + g - f)
            * G
            * D
            / (b * c**3 * (b + d) ** 3),
            (w - g) * (c + d) * (u - w) * (l - w + g - f) * (b + d),
            D**2 * G / (b * c**2 * (b + d) ** 2),
        ),
    ]:
        assert S.factor((w - g) * D**2 * prod / (b * c * rep * ratio**2)) == 1
    out = {}
    for k in [1, 2]:
        ex = [a, b, c, d, e, G, D, a + b, c + d]
        ex.extend(
            [a + c, b + d, u - w, l - w + g - f, b - c] if k == 1 else [p, D - e * u]
        )
        assert all(S.degree(x, u) <= 1 and S.degree(x, l) <= 1 for x in ex)
        m = [x for x in ex if x.has(u)]
        assert len(m) == (9 if k == 1 else 7)
        assert all(S.resultant(x, y, u) != 0 for x, y in combinations(m, 2))
        rec = checks["cores"][str(k)]
        counts = {i: 0 for i in ([3] if k == 1 else [3, 4])}
        for mark, (amount, shift, perm) in rec["mark_maps"].items():
            assert perm[int(mark)] == shift
            counts[shift] += amount
        assert list(counts.values()) == ([17] if k == 1 else [29, 16])
        out[str(k)] = dict(marks=counts, factors=len(ex), moving=len(m))
    return out


def classes():
    rows = {
        "V": [b, c, e, G, D],
        "F": [a + b, a + c],
        "S": [c + d, u - w, l - w + g - f, b + d],
    }
    for j, mark in [(d, "3"), (c, "4")]:
        rows[mark + "G"] = [D, j, e, a, b]
        rows[mark + "0"] = [D, j, e, a * b + (a + b) * G]
        rows[mark + "p"] = [j, e, D - e * u, c + d]
    out = {}
    for name, row in rows.items():
        moving = [p for p in row if p.has(u)]
        k = len(moving)
        m = sum(p.has(l) for p in moving)
        factors = [S.LC(p, u) for p in row]
        factors.extend(S.resultant(p, q, u) for p, q in combinations(moving, 2))
        sites = set()
        for p in factors:
            assert p != 0
            for v0, j0 in S.factor_list(p, l, w, g, f, h)[1]:
                if v0.has(l):
                    sites.add(v0 if S.LC(v0, l, w, g, f, h) > 0 else -v0)
        n = sum(int(S.degree(p, l)) for p in sites)
        r = 2 if name == "V" else 1
        # A, B, C distinguish the coupled, inner-site and exterior-site cases.
        active = [
            r * (k + 1) ** 2 * (n + m),
            r * (k + 4) * (n + 4 * m),
            r * 3 * (n + 2 * k + 1),
        ]
        single = [
            r * (k + 1) * (n + m + 1 + k + 1 + m),
            r * (n + m + 1 + k + 4 + m),
            r * (n + 2 * k + 6),
        ]
        out[name] = dict(
            r=r,
            k=k,
            m=m,
            n=n,
            sites=sorted(map(str, sites)),
            active=active,
            single=single,
            max=max(active + single),
        )
    assert max(row["max"] for row in out.values()) == 128
    return out


def transfer():
    s, t, p, q, r = S.symbols("s t p q r")
    # Higher finite poles and polynomial moments.
    for j in range(1, 8):
        eq(
            1 / ((s - p) ** j * (s - q)),
            1 / ((q - p) ** j * (s - q))
            - sum(1 / ((q - p) ** (j + 1 - i) * (s - p) ** i) for i in range(1, j + 1)),
        )
        eq(
            s**j / (s - q),
            q**j / (s - q) + sum(s**i * q ** (j - 1 - i) for i in range(j)),
        )
    # Collision identities after a shared fractional linear substitution.
    A, B, C, E = S.symbols("A B C E")
    H = lambda q: (A * q + B) / (C * q + E)
    eq(H(p) - H(q), (p - q) * (A * E - B * C) / ((C * p + E) * (C * q + E)))
    return dict(orders=7)


def positive():
    p, q, t, r = S.symbols("p q t r", positive=True)
    J = w - g * f
    U0 = (1 - g) * J / (1 - f)
    U1 = g * J / f
    X0 = (1 - f) * J / (1 - g)
    X1 = f * J / g
    eq(U0 * X0, J**2)
    eq(U1 * X1, J**2)
    eq(D.subs(h, 1), (u - g**2) * (l - f**2) - J**2)
    eq(c.subs(h, 1), (1 - f) * (u - g**2 - U0))
    eq(G.subs(h, 1), f * (u - g**2 - U1))
    eq(b.subs(h, 1), g * (l - f**2 - X1))
    eq(e.subs(h, 1), (1 - g) * (l - f**2 - X0))
    t0 = U1 / U0
    eq(t0, X0 / X1)
    U = U0 / p
    X = X1 / q
    Y = X1 / r
    # Density after v in p,q,r before multiplying by 2g^2/(3f).
    sq = (
        (1 - f)
        * (U - U0)
        / ((1 - g) * (X - X0) * J * g * (X - X1) * (U * X - J**2) * (U * Y - J**2) ** 3)
    )
    jac = U0 * X1**2 / (p * q * r) ** 2
    scale = (1 - f) / ((1 - g) * f * J**2)
    # Check normalizations in two small identities to avoid dense expansion.
    raw = S.factor(sq * jac**2 / (g * scale**2))
    target = (1 - p) / (
        p * q * r * (1 - q) * (1 - t0 * q) * (1 - t0 * p * q) * (1 - t0 * p * r) ** 3
    )
    assert S.factor(raw / target) == 1
    primitive = 2 * S.sqrt(r / (1 - t * p * r))
    eq(primitive.diff(r) ** 2, 1 / (r * (1 - t * p * r) ** 3))
    # p=sin²(theta), tan(theta)=z.
    Z = t * q
    eq(
        2 / ((1 + z**2) * (1 + (1 - Z) * z**2)),
        2 / Z * (1 / (1 + z**2) - (1 - Z) / (1 + (1 - Z) * z**2)),
    )
    # q=1-s², y=s/(1+sqrt(1-tq)/sqrt(1-t)), or directly as below.
    y, B0 = S.symbols("y B0")
    denom = 1 + B0 - (1 - B0) * y**2
    eq(2 / ((1 - y**2) * (1 + B0 * (1 + y**2) / (1 - y**2))), 2 / denom)
    upper = (1 - B0) / (1 + B0)
    eq((1 + upper) / (1 - upper), 1 / B0)
    fv = g / (g + (1 - g) * t)
    eq(t0.subs(f, fv), t)
    eq(-fv.diff(t), fv**2 * (1 - g) / g)
    eq(
        (g**2 / fv)
        * S.sqrt(g)
        * (1 - fv)
        / ((1 - g) * fv)
        * 1
        / (fv * (1 - g))
        * (-fv.diff(t))
        / t,
        S.sqrt(g),
    )
    value = 4 * S.pi / 3 * S.Rational(2, 3)
    return dict(moving_finite_roots=4, value=str(value))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                inner=inner(),
                exterior=exterior(),
                degrees=classes(),
                transfer=transfer(),
                control=positive(),
            ),
            indent=2,
        )
    )
