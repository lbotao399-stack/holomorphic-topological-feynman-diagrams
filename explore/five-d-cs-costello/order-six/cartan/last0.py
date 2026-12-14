"""Apparent collisions and terminal square classes for the inner marks on core zero."""

from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sympy as s

here = Path(__file__).resolve().parent
H, G, K, v, w, a, b = s.symbols("H G K v w a b")
V = G - v
A = v + w
B = G + K - A
T = H * (G + K) + G * K
Y = H * B + V * (K - w)
D = v * w * Y
Q = A * Y + B * v * w
W = H * (G + K) + V * (K + v)
L = T + 4 * v * V
tests = Counter()


def eq(group, value):
    assert s.cancel(value) == 0
    tests[group] += 1


def monic(poly, variable):
    return s.Poly(poly, variable, domain="EX").monic().as_expr()


def divisors(x):
    return {
        monic(t, v)
        for p in s.fraction(s.cancel(x))
        for t, _ in s.factor_list(p)[1]
        if t.has(v)
    }


def moving():
    roots = [0, K, -v, G + K - v, K + H * V / (H + V)]
    eq("poles", Y.subs(w, roots[4]))
    pts = [0, G, -K, G + K, G + H, T / (H + K), -H * K / (H + K)]
    support = {monic(v - t, v) for t in pts}
    support |= {monic(x, v) for x in (L, W)}
    found = set()
    for x, y in combinations(roots, 2):
        found |= divisors(x - y)
    for x in roots:
        found |= divisors(Q.subs(w, x))
    eq("poles", s.discriminant(Q, w) - T * L)
    found |= divisors(s.discriminant(Q, w))
    found |= divisors(Q.subs(w, v * K / G))
    assert found == support
    eq("poles", D.subs(w, -v) + v**2 * W)
    eq("poles", D.subs(w, G + K - v) + v * (G + K - v) * V**2)
    eq("poles", D.subs(w, K) - H * K * v * V)
    # The two choices of conjugate numerator are rational on Q=0 after sqrt(-T).
    eq(
        "poles",
        s.rem(
            s.expand(T * A * A * D + (G * w - v * K) ** 2 * v**2 * w**2), s.expand(Q), w
        ),
    )
    for p in pts:
        assert not divisors(v - p) & {monic(W, v), monic(L, v)}
    assert s.resultant(W, L, v) != 0
    for X in W, L:
        assert s.discriminant(X, v) != 0
        for t in pts:
            assert s.cancel(X.subs(v, t)) != 0
    return pts


def closure(pts):
    E = a * b + a + b

    def factors(q):
        n, d = s.fraction(s.cancel(q))
        r = frozenset(f for f, e in s.factor_list(n * d, a, b)[1] if f.has(b) and e % 2)
        assert all(s.degree(t, b) == 1 for t in r)
        return r

    def show(classes):
        return sorted(str(s.prod(x)) for x in classes)

    states = [
        s.S.One,
        (v + K) * V,
        v * B.subs(w, 0),
        H * K * v * V,
        W,
        v * (H + V),
        T,
        L,
    ]
    classes = set()
    ex = {}
    for F in states:
        vals = [F.subs(v, i) for i in pts]
        if s.degree(F, v) % 2 == 0:
            vals.append(s.LC(F, v))
        row = {factors(r.subs({H: 1, G: b, K: a})) for r in vals if r != 0}
        classes |= row
        ex[str(F)] = show(row)
    assert len(classes) == 13 and max(map(len, classes)) == 1
    inner = {
        "opposite": [
            b**i * (b + 1) ** j * E**k for i, j, k in product(range(2), repeat=3)
        ],
        "outgoing": [s.S.One, b, b - 1, b + 1, b + a, E],
    }
    marked = json.loads((here / "triangle5.json").read_text())["cores"]["0"]["counts"]
    summary = {}
    for key, vals in inner.items():
        ext = {factors(y) for y in vals}
        total = {x ^ y ^ factors(E) for x, y in product(classes, ext)}
        assert len(total) == (80 if key == "opposite" else 64)
        assert factors(b * (b + 1) * E * (a + b if key == "opposite" else 1)) in total
        summary[key] = dict(
            terms=marked[key],
            degrees=[sum(len(x) == j for x in total) for j in range(5)],
        )
    return dict(exterior=ex, classes=show(classes), summary=summary)


def motion():
    d, e, k, p, x = s.symbols("d e k p x")
    F = x * x + d * x + e
    for derivative in (d, e):
        # Interpolate modulo F rather than adjoining its roots.
        # First two rows below are actual remainders in x.
        mat = s.Matrix(
            [
                [s.rem(x**j * F.diff(x), F, x).coeff(x, i) for j in range(3)]
                for i in range(2)
            ]
            + [[1, p, p * p]]
        )
        co = mat.inv() * s.Matrix(
            [-F.diff(derivative).coeff(x, j) for j in range(2)] + [k]
        )
        vel = sum(co[i] * x**i for i in range(3))
        eq("motion", s.cancel(vel.subs(x, p) - k))
        assert (
            s.rem(
                s.cancel(F.diff(derivative) + vel * F.diff(x)).as_numer_denom()[0], F, x
            )
            == 0
        )
        raw = F.subs(x, p) / ((x - p) ** 2 * F)
        eq(
            "motion",
            raw.diff(derivative)
            + k * raw.diff(p)
            + vel * raw.diff(x)
            + 2 * vel.diff(x) * raw,
        )


def controls():
    E = a * b + a + b
    eq("controls", s.diff(E / (a + b), a) - b**2 / (a + b) ** 2)
    t = s.symbols("t")
    R = (1 - t) / (b + 1)
    eq("controls", R.diff(t) ** 2 / (R * (1 - R)) - 1 / ((b + t) * (1 - t)))
    eq("controls", E.subs(a, t / (1 - t)) - (b + t) / (1 - t))
    q = (1 - t**2) / t**2
    eq("controls", q.diff(t) ** 2 / (q * (1 + q)) - 4 / (t**2 * (1 - t**2)))
    eq(
        "controls",
        2 * s.gamma(s.Rational(1, 2)) * s.gamma(1) / s.gamma(s.Rational(3, 2)) - 4,
    )
    return dict(quartic=4, cubic="8*Catalan")


if __name__ == "__main__":
    pts = moving()
    motion()
    print(
        json.dumps(
            dict(
                poles=list(map(str, pts)),
                table=closure(pts),
                positive=controls(),
                checks=tests,
            ),
            indent=2,
        )
    )
