"""Degree-three image ranks via independent polynomial moments and localized pivots."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement as multi
from math import factorial
from pathlib import Path
import json, sys
from flint import fmpq as Q, fmpq_poly as P

base = Path(__file__).resolve().parents[2] / "explore" / "physics" / "3d-induced-level"
sys.path.insert(0, str(base))
from derivatives import q0, q2, X, Y, B, G, add

t = P([0, 1])
avoid = t * (t - 1) * (t + 1) * (t + 2) * (2 * t + 1) * (1 + t**2)


@cache
def jets(x, y, n):
    vals = []
    for row in multi(range(1, n + 1), x):
        if sum(row) + y > n:
            continue
        for col in multi(range(1, n - sum(row) + 1), y):
            if sum(row) + sum(col) == n:
                vals.append(tuple(X(0, i) for i in row) + tuple(X(1, i) for i in col))
    return vals


def basis(n, target):
    for extra in range(1 + int(target) + 1):
        for slots in [(), (2,), (2, 2)] + [(r,) for r in range(1, n) if r != 2]:
            for i in range(3):
                if i < 2:
                    if (extra, slots) not in (
                        [(0, ())] + ([(1, ()), (0, (2,))] if target else [])
                    ):
                        continue
                    choices = (
                        [Y(i, j) for j in range(n)]
                        if target and not (extra or slots)
                        else [Y(i, 1)]
                    )
                else:
                    if not target and (extra, slots) not in [
                        (0, ()),
                        (0, (2,)),
                        (1, ()),
                    ]:
                        continue
                    if target and not (
                        (extra == 0)
                        or (extra == 1 and slots in ((), (2,)))
                        or (extra == 2 and not slots)
                    ):
                        continue
                    choices = [G(j) for j in range(1, n)]
                for mark in choices:
                    for a in range(extra + 1):
                        for pair in jets(
                            1 + a + (i == 0),
                            1 + extra - a + (i == 1),
                            n - mark[2] - sum(slots),
                        ):
                            yield tuple(
                                sorted(tuple(B(k) for k in slots) + pair + (mark,))
                            )


def poles(w):
    c = Counter(z[0] for z in w)
    return c["p0"] - c["s0"], c["p1"] - c["s1"]


def act(w, h, two=False):
    j = sum(i == "B" or i[:1] == "s" for i, _, _ in w)
    m = (B(),) * (h - j) + w
    x, y = poles(w)
    assert min(x, y) > 0
    # Continue the ordinary polynomial action from added powers (0,0),(1,1),(1,2).
    samples = [(0, 0, 1 + x), (1, 1, y - 2 * x), (1, 2, x - y)] if two else [(0, 0, 1)]
    result = {}
    for a, b, c in samples:
        if not c:
            continue
        z = tuple(sorted(m + (X(0),) * a + (X(1),) * b))
        for v, f in (q2(z) if two else q0(z)).items():
            key = tuple(q for q in v if not (q[0] in ("p0", "p1", "B") and not q[2]))
            if min(poles(key)) <= 0:
                continue
            adjust = Q(c * factorial(v.count(B())), factorial(m.count(B())))
            add(result, key, f * adjust)
    return result


def matrices(n, h):
    s = list(basis(n, False))
    p = list(basis(n + 2, True))
    assert len(set(s)) == len(s) and len(set(p)) == len(p)

    def tag(v, i):
        return {(i, w): c for w, c in v.items()}

    D = [tag(act(w, h), 1) for w in s]
    T = [tag(act(w, h, True), 0) for w in s]
    A = [tag(act(w, h - 2), 0) for w in p]
    return A, D, T


@cache
def unit(coeffs):
    p = P(list(coeffs))
    return (avoid ** p.degree()) % p == 0


def rank(cols, ratio=None):
    pivots = Counter()
    if ratio is None:
        left = [v.copy() for v in cols if v]
    else:
        left = [{j: p(ratio) for j, p in v.items() if p(ratio)} for v in cols]
    r = 0
    while True:
        left = [v for v in left if v]
        if not left:
            return r, dict(sorted(pivots.items()))
        counts = Counter(k for v in left for k in v)
        if ratio is not None:
            _, a, j = min(
                (len(v) * counts[j], a, j) for a, v in enumerate(left) for j in v
            )
        else:
            cand = [
                ((len(v) - 1) * (counts[j] - 1), p.degree(), a, j)
                for a, v in enumerate(left)
                for j, p in v.items()
                if unit(tuple(p.coeffs()))
            ]
            if not cand and len(left) > 1:
                # A unit column ideal supplies a pivot after invertible
                # Bezout row combinations. No coefficient division is used.
                for v in left:
                    g = P(0)
                    for f in v.values():
                        g = g.gcd(f)
                    if not unit(tuple(g.coeffs())):
                        continue
                    j, *others = tuple(v)
                    for k in others:
                        p, q = v[j], v[k]
                        g, c, d = p.xgcd(q)
                        for w in left:
                            a, b = w.get(j, P()), w.get(k, P())
                            w.pop(j, None)
                            w.pop(k, None)
                            add(w, j, c * a + d * b)
                            add(w, k, (p // g) * b - (q // g) * a)
                        if unit(tuple(g.coeffs())):
                            break
                    assert unit(tuple(v[j].coeffs()))
                    pivots["Bezout"] += 1
                    break
                else:
                    raise ValueError(("no admissible column", r, len(left)))
                continue
            if not cand:
                # A single remaining column never vanishes if the
                # gcd of all its entries is a unit.
                assert len(left) == 1
                g = P(0)
                for f in left[0].values():
                    g = g.gcd(f)
                assert unit(tuple(g.coeffs()))
                for f, d in g.factor()[1]:
                    pivots[str(f)] += d
                pivots["terminal gcd"] = 1
                return r + 1, dict(sorted(pivots.items()))
            _, _, a, j = min(cand)
        v = left.pop(a)
        p = v[j]
        if ratio is None:
            for f, d in p.factor()[1]:
                pivots[str(f)] += d
        for i, w in enumerate(left):
            if j not in w:
                continue
            q = w[j]
            if ratio is None:
                g = p.gcd(q)
                a = p // g
                c = q // g
                u = {k: a * x for k, x in w.items()}
                for k, x in v.items():
                    add(u, k, -c * x)
                if u:
                    g = next(iter(u.values()))
                    for x in u.values():
                        g = g.gcd(x)
                        if not g.degree():
                            break
                    if g.degree() and unit(tuple(g.coeffs())):
                        for f, d in g.factor()[1]:
                            pivots[str(f)] += d
                        u = {k: x // g for k, x in u.items()}
                    norm = next(iter(u.values())).leading_coefficient()
                    u = {k: x / norm for k, x in u.items()}
            else:
                u = w
                for k, x in v.items():
                    z = u.get(k, 0) - (q / p) * x
                    if z:
                        u[k] = z
                    elif k in u:
                        del u[k]
            left[i] = u
        r += 1


def trial(n):
    A, D, T = matrices(n, 7)
    assert (A, D, T) == matrices(n, 6)
    q0.cache_clear()
    q2.cache_clear()
    rows = []
    for b in ([None, Q(-2), Q(-1, 2)] if n in (7, 8) else [Q(-1, 2)]):
        diagonal = rank(A + D, b)
        combined = rank(A + [u | v for u, v in zip(D, T)], b)
        expected = {
            6: (226, 226),
            7: (392, 394) if b is None else (391, 394),
            8: (616, 619) if b is None else (615, 618),
            9: (914, 917),
            10: (1293, 1296),
        }
        assert (diagonal[0], combined[0]) == expected[n]
        rows.append(
            dict(
                b=str(b) if b is not None else "real nonresonant",
                diagonal=diagonal,
                combined=combined,
                image=combined[0] - diagonal[0],
            )
        )
    return dict(n=n, target=len(A), source=len(D), tests=rows)


import sympy as s
from math import comb, prod

x1, x2, y1, y2, z, A0, A1 = s.symbols("x1 x2 y1 y2 z A0 A1")
x, p, y, q = s.symbols("x p y q")
w = y - z
Q3 = -(8 * w * w - 2 * w * z - 4 * z * z - 2 * q) / 3
Q4 = w - z
l3 = x**3 - 3 * p * x - 2 * (y**3 - 3 * q * y) + z**3
l4 = x**4 - 4 * p * x * x + 2 * p * p - 2 * (y**4 - 4 * q * y * y + 2 * q * q) + z**4
R = Q3 * l3 + Q4 * l4 + 2 * z * (z * z - x * z + p) * (z * z - y * z + q)
E = s.Poly(
    R.subs(p, (x * x - 2 * y * y + 4 * q + z * z - A1) / 2).subs(x, A0 + 2 * y - z),
    A0,
    A1,
)
U = sum(c * A0 ** (a - 1) * A1**b for (a, b), c in E.terms() if a)
V = sum(c * A1 ** (b - 1) for (a, b), c in E.terms() if not a and b)
f = x - 2 * y + z
g = x * x - 2 * p - 2 * y * y + 4 * q + z * z
assert s.expand(R - U.subs({A0: f, A1: g}) * f - V.subs(A1, g) * g) == 0
coordinates = x1, x2, y1, y2, z


def pairings(m):
    return {
        j: s.Poly(
            (w ** (m - 3) * H).subs({x: x1 + x2, p: x1 * x2, y: y1 + y2, q: y1 * y2}),
            *coordinates
        ).as_dict()
        for j, H in enumerate([-U.subs({A0: f, A1: g}), -V.subs(A1, g), Q3, Q4], 1)
    }


def pair_resonance(m):
    """Act on the full Taylor product first, then extract each ghost curl."""
    M = pairings(m)
    source = {}
    target = {}

    def push(out, w, c):
        if min(poles(w)) > 0:
            add(out, tuple(sorted(w)), P(c))

    a = 6
    for d in range(m + 4):
        for e in range(m + 4 - d):
            f = m + 3 - d - e
            F = tuple(q for q in (X(0, d), X(0, e), X(1, f)) if q[2])
            amp = Q(1, factorial(d) * factorial(e) * factorial(f))
            push(source, F + (Y(0, 1),), amp)
            push(source, F + (G(1),), amp)
            push(target, F + (Y(0, 1), B(2)), 2 * amp / 3)
            push(target, F + (G(1), B(2)), 2 * amp / 3)
            for i in range(2):
                push(target, F + (Y(0, 1), X(i, 2)), -2 * amp / 3)

    def image(out, w, h, two=False, sign=1):
        for v, c in w.items():
            for x, y in act(v, h, two).items():
                add(out, x, sign * c * y(-2))

    out = {}
    image(out, source, a)
    assert not out
    image(out, source, a, True)
    image(out, target, a - 2, False, -1)
    record = Counter()
    for v, c in out.items():
        ghosts = [d for t, _, d in v if t == "c"]
        assert ghosts
        if len(ghosts) == 2:
            continue
        i, k = next((int(t[1]), d) for t, _, d in v if t[0] == "s")
        j = ghosts[0]
        assert not any(t == "B" for t, _, d in v)
        if not k:
            continue
        assert poles(v) == (1, 1)
        if j not in M:
            continue
        coeff = Q(-1) if i == 0 else Q(-1, 2)
        for r in range(1, k + 1):
            order = [
                d
                for l in range(2)
                for t, _, d in sorted(v + (X(1 - i, r),))
                if t == X(l)[0]
            ]
            p = tuple(b - 1 for b in order) + (k - r,)
            z0 = M[j].get(p, 0)
            if not z0:
                continue
            value = (
                coeff
                * c[0]
                * comb(k, r)
                * factorial(j)
                * prod(factorial(d) for d in p)
                * prod(order)
            )
            record[j] += value * Q(int(z0.p), int(z0.q))
    assert sum(record.values()) == 10
    return dict(m=m, ghosts=[str(record[j]) for j in range(1, 5)], pairing=10)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                ranks=[trial(n) for n in range(6, 11)],
                resonance=[pair_resonance(m) for m in range(4, 10)],
            ),
            indent=1,
        )
    )
