"""Exact ideal calculations for the first higher Koszul arrow."""

import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from transport import S, act, bases, character, dh, norm, singular, transport


def apply_exact(v, operator, sign):
    out = Counter()
    for w, a in v.items():
        for c, u in operator(w):
            if u is not None:
                x, y = norm(u, sign)
                out[y] += Q(a) * x * c
    return {k: v for k, v in out.items() if v}


def add(v, w, c):
    for key, a in w.items():
        x = v.get(key, 0) + c * a
        if x:
            v[key] = x
        else:
            v.pop(key, None)


def insert(P, v, w=None):
    while v:
        u = min(v)
        c = v[u]
        if u not in P:
            P[u] = (
                {k: a / c for k, a in v.items()},
                {k: a / c for k, a in w.items()} if w else None,
            )
            return True
        a, b = P[u]
        add(v, a, -c)
        if w is not None:
            add(w, b, -c)
    return False


def rational(v):
    sig = (-1) ** ((7 - v) % 2)
    ker = {}
    image = {}
    piv = {}
    for (g, _, s, t), w in bases(2, v):
        if s != sig or g not in (-3, -2):
            continue
        sign = s * (-1) ** (t % 2)
        x = apply_exact({w: 1}, dh, sign)
        if g == -3:
            insert(image.setdefault(t, {}), x)
        else:
            y = {w: Q(1)}
            if not insert(piv.setdefault(t, {}), x, y):
                ker.setdefault(t, []).append(y)
    reps = {}
    for t, U in ker.items():
        P = image.get(t, {}).copy()
        for y in U:
            if insert(P, y.copy()):
                reps.setdefault(t, []).append(y)
    dims = {t: len(U) for t, U in reps.items()}
    print("rational ideal", v, sorted(dims.items()))
    if not reps:
        return
    n = -1 - v
    assert n in (2, 3)
    assert dims == {t: 1 + int(n == 3 and abs(t) <= 1) for t in range(-n, n + 1)}
    u = reps[n][0]
    if v == -3:
        for w, c in sorted(u.items()):
            print(w, c)
    x = u
    for t in range(n, -n - 1, -1):
        assert insert(image[t].copy(), x.copy())
        x = apply_exact(x, lambda w: act(S, w), sig * (-1) ** ((t - 1) % 2))
    assert not insert(image.get(-n - 1, {}).copy(), x.copy())
    if n == 3:
        for y in reps[1]:
            z = apply_exact(y, lambda w: act(S, w), sig)
            z = apply_exact(z, lambda w: act(S, w), -sig)
            assert insert(image[-1], z)
    return u


def short_string():
    # K=0 or 1, only cubics. The position equals 13-K minus
    # the sum of the y exponents. The only scalar exterior test is S.
    W = [{}, {}]
    for k in range(2):
        for m in combinations_with_replacement(range(4), 8):
            t = 13 - k - sum(m)
            if -1 <= t <= 1:
                W[k][t, m] = len(W[k])
    P = {}
    for t, m in W[0]:
        col = Counter()
        if t > -1:
            col[W[1][t - 1, m]] += Q(1)
        for i, l in enumerate(m):
            if not l:
                continue
            u = tuple(sorted(m[:i] + (l - 1,) + m[i + 1 :]))
            col[W[1][t, u]] += Q(4 - l)
        assert insert(P, col)
    assert len(P) == len(W[1]) == 37
    print("short scalar rank", len(P))


def highest(u):
    # C+ C- terms are the only ones surviving multiplication by A1 A2 E.
    selected = {(q, n): c for (g, q, tr, n), c in u.items() if g == (2, 3)}
    assert selected == {((1, 8), (0, 0, 1)): 1, ((0, 0), (0, 0, 1)): Q(1, 4)}
    # The metric entries on Uy,Wy and UW,UW are 4c and -4(4ac-b^2).
    # y^3 contributes 6 to the a derivative and 6 y to the vertical field.
    normal = selected[(0, 0), (0, 0, 1)] * (-6) * (-16)
    field = selected[(1, 8), (0, 0, 1)] * (-6) * 4
    print("highest coefficient", normal, field, normal + field)
    assert normal + field == 0


# Exterior monomials on the five real shear ghosts are represented by tuples.
def identities():
    from itertools import combinations, product

    from transport import orient

    def wedge(a, b):
        out = Counter()
        for (i, r), (j, s) in product(a.items(), b.items()):
            if len(set(i + j)) == len(i + j):
                out[tuple(sorted(i + j))] += orient(i + j) * r * s
        return out

    J = {}
    for v, (i, j) in enumerate([(0, 2), (1, 2), (3, 0), (3, 1), (3, 2)]):
        J[i, j] = {(v,): 1}
        J[j, i] = {(v,): -1}
    I = range(4)
    for i, j in product(I, repeat=2):
        J.setdefault((i, j), {})

    def beta(r):
        B = {}
        for i, j in combinations(I, 2):
            k, l = sorted(set(I) - {i, j})
            z = Counter()
            for a, b in product((2, 3), repeat=2):
                if a + b - 4 == r:
                    add(z, wedge(J[k, a], J[l, b]), orient((i, j, k, l)))
            B[i, j] = z
            B[j, i] = {key: -c for key, c in z.items()}
        return B

    E = {(4,): 1}
    B = [beta(r) for r in range(3)]
    f = [wedge(E, b[2, 3]) for b in B]
    assert f == [{(0, 1, 4): 1}, {(1, 2, 4): 1, (0, 3, 4): -1}, {(2, 3, 4): 1}]
    for r in range(3):
        # The horizontal derivatives of the displacement of H.
        C = [
            {},
            {},
            f[0] if r == 0 else f[1] if r == 1 else {},
            f[0] if r == 1 else f[1] if r == 2 else {},
        ]
        # 2 Phi and 2 Psi, with f[0]=Phi and f[1]=2 Psi.
        C = [{k: v * (2 if k == (0, 1, 4) else 1) for k, v in x.items()} for x in C]
        for i in I:
            z = {}
            for j in I:
                if i != j:
                    add(z, wedge(J[j, 2], B[r][j, i]), 1)
            if i == 2:
                add(z, f[r], 1)
            add(z, C[i], 1)
            assert not z
            z = {}
            for j in I:
                add(z, wedge(J[i, j], C[j]), 1)
            add(z, wedge(J[i, 2], f[r]), 1)
            assert not z
    # Third derivatives indexed by the number of t slots. Compare
    # separately every coefficient q_k of the horizontal gradient.
    for r, k in product(range(4), I):
        df = [{} if i < 2 or not 0 <= r - i + 2 <= 2 else f[r - i + 2] for i in I]
        z = {}
        for i in I:
            add(z, wedge(J[i, k], df[i]), 1)
        assert not z
        for i, j in combinations(I, 2):
            z = {}
            for l in (2, 3):
                if 0 <= r - l + 2 <= 2:
                    add(z, wedge(J[l, k], B[r - l + 2][i, j]), 1)
            if j == k:
                add(z, df[i], 1)
            if i == k:
                add(z, df[j], -1)
            assert not z
    print("ideal substitution verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    identities()
    for v in range(1, -5, -1):
        if v >= -2:
            assert not singular(2, v, {(-2, (-1) ** ((7 - v) % 2))})
    for v, items in character(2, 8, 16).items():
        assert v >= -4
        if any(g == -1 for g, *_ in items):
            assert not singular(2, v, {(-1, (-1) ** ((7 - v) % 2))})
    transport[0] = [(7, Q(1, 2), 3)]
    transport[1] = [(8, Q(1, 2), 3)]
    u = rational(-3)
    rational(-4)
    highest(u)
    short_string()
