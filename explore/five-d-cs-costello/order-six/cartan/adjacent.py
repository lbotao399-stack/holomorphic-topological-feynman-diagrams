"""Five-length transport checks on the six triangle-free cores."""

import json
from collections import Counter
from itertools import combinations

import sympy as sp

from four_lengths import cotrees, here, pencil


def identities():
    x, y = sp.symbols("x y")
    a, b, m, c, f, n = [sp.Function(w)(y) for w in ("a", "b", "m", "c", "f", "n")]
    A, B, C = m * (x + a), n * (x + b), f * (x + c)
    lam = (a.diff(y) - b.diff(y)) / (a - b)
    F = lam * (x + a) - a.diff(y)

    def W(z):
        return z.diff(y) + F * z.diff(x)

    def exact(z):
        assert sp.cancel(z) == 0

    # Divide by h, using the logarithmic derivative of p.
    P = m * (a - b)
    exact(P.diff(y) / (2 * P) - W(A) / (2 * A) - W(x + b) / (x + b) + F.diff(x))
    exact(W(B) / B - W(A) / (2 * A) - n.diff(y) / n - lam / 2 + m.diff(y) / (2 * m))
    # Remove common sqrt(AC) and common denominator AC+B^2.
    exact(
        (C * W(B) - B * (C * W(A) / A + W(C)) / 2) / (x + b)
        - n * (C * (n.diff(y) / n + lam / 2 - m.diff(y) / (2 * m)) - W(C) / 2)
    )
    exact(
        A * C * B.diff(x)
        - B * (C * m + A * f) / 2
        - A * C * (B.diff(x) - B * (A.diff(x) / A + C.diff(x) / C) / 2)
    )
    s, q = sp.symbols("s q")
    exact(sp.log((s + q) / (s - q)).diff(s) / q + 2 / (s**2 - q**2))
    z = sp.Function("z")(y)
    u = sp.Function("u")(y)
    exact(
        sp.log((z + u) / (z - u)).diff(y) * u * z
        - (z**2 * (u**2).diff(y) - u**2 * (z**2).diff(y)) / (z**2 - u**2)
    )
    return 6


def squareclass(t, y):
    # Irreducible factors having odd valuation, with infinity appended.
    factors = set()
    for h in sp.fraction(sp.cancel(t)):
        assert h != 0
        for g, e in sp.factor_list(h, y)[1]:
            if e % 2:
                factors.symmetric_difference_update([sp.Poly(g, y).monic().as_expr()])
    if sum(sp.degree(g, y) for g in factors) % 2:
        factors.add(sp.oo)
    return factors


def size(v, y):
    return int(sum(1 if h == sp.oo else sp.degree(h, y) for h in v))


def genus(v, y):
    group = {frozenset()}
    for g in v:
        group.update([frozenset(h ^ g) for h in group])
    branches = size(set.union(*v), y)
    assert branches <= 6 and len(group) <= 8
    result = 4 + len(group) * (branches - 4)
    assert result % 4 == 0 and result >= 0
    return result // 4


def check(E):
    assert all(len(set(u + v + w)) > 3 for u, v, w in combinations(E, 3))
    arms = list(range(3))
    assert all(0 in E[i] for i in arms)
    f, h = [i for i, e in enumerate(E) if E[0][1] in e and i not in arms]
    cots = list(cotrees(E))

    def table(k):
        return sp.Matrix(
            pencil(
                [(s, t // (h + 1) * k if s >> h & 1 else t) for s, t in cots], arms, f
            )
        )

    y = sp.Symbol("y")
    mat0, mat1 = table(0), table(1)
    assert min(mat0) >= 0 and min(mat1) > 0 and min(mat1 - mat0) >= 0
    M = mat0 + y * (mat1 - mat0)
    A, C, *B = [M[:, i] for i in range(5)]
    D = [sum(B, sp.zeros(2, 1)) - b for b in B]
    pencils = [A, C, *B, *D]

    def det(a, b):
        return sp.expand(a[0] * b[1] - a[1] * b[0])

    assert all(det(a, b) != 0 for a, b in combinations(pencils, 2))
    assert all(not squareclass(det(A, d), y) for d in D)

    def root(a, b):
        return squareclass(det(a, b) / b[1], y)

    w, z = map(lambda t: squareclass(t[0], y), (A, C))
    words = []
    for i, b in enumerate(B):
        p = root(A, b)
        for j, d in enumerate([*D, A]):
            if j == i:
                continue
            q = w if j == 3 else root(C, d)
            if j != 3:
                assert q == squareclass(d[1], y)
            assert max(size(t, y) for t in (p, p ^ q, q ^ z)) <= 4
            words.append(genus([p, q, z], y))
    elementary = []
    for r in [A, *B, *D]:
        q = root(C, r)
        assert max(size(t, y) for t in (q, q ^ z)) <= 4
        elementary.append(genus([q, z], y))
    return dict(
        pair=[f, h],
        constant=mat0.tolist(),
        linear=(mat1 - mat0).tolist(),
        trees=len(cots),
        transport=words,
        rational=elementary,
    )


def main():
    cores = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    rows = {k: check(cores[k]["edges"]) for k in (49, 52, 53, 54, 57, 65)}
    hist = Counter(g for r in rows.values() for g in r["transport"])
    assert max(hist) == 5
    result = dict(
        identities=identities(),
        pairs=28 * len(rows),
        rayleigh=3 * len(rows),
        genus=hist,
        cores=rows,
    )
    print(json.dumps(result, indent=2, default=int))


if __name__ == "__main__":
    main()
