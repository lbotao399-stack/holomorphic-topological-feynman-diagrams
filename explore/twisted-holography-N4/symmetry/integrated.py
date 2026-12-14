"""Integrated variational identities tested by slot perturbations, with exact signs."""

from importlib import import_module
from itertools import combinations_with_replacement, combinations
from math import factorial
import json

c = import_module("current-extension")
one, x, z, y = c.one, c.x, c.z, c.y
plus, times, scale, d, diff, cut, odd, sign = (
    c.plus,
    c.times,
    c.scale,
    c.d,
    c.diff,
    c.cut,
    c.odd,
    c.sign,
)


def make_C():
    terms = []
    for s in range(8):
        u = (
            (s + 2)
            + (5 - s) * x
            + (s - 3) * z
            + (s % 3) * x * z
            + (s % 5) * x * x
            + (s % 2) * z * z
        )
        m = [0, 3, 5, 6].index(s) + 5 if s in (0, 3, 5, 6) else None
        terms.append({s + (0 if m is None else 1 << m): u})
    return plus(*terms)


C = make_C()
W = [scale(-1, cut(i, C)) for i in range(3)]
V = [diff(i, C) for i in range(2)]


def integrate(a):
    return cut(2, cut(1, cut(0, a)))


def insert(i, normal, tangent):
    a, e, f = i
    return times(a, *(normal[j] for j in e), *(tangent[j] for j in f))


def delta(F):
    a, e, f = F
    for j, i in enumerate(e):
        yield cut(i, a), e[:j] + e[j + 1 :], f
    for j, i in enumerate(f):
        coeff = {s: (-1) ** (s.bit_count() + j) * u.derivative(i) for s, u in a.items()}
        yield coeff, e, f[:j] + f[j + 1 :]


def eval_symbol(F):
    return plus(*(insert(t, W, V) for t in delta(F)))


def replacement(F):
    # Differentiate the density with respect to C_S and its first jets at
    # fixed point, then move derivative hits back to the coefficient.
    base = integrate(insert(F, W, V))
    pieces = []
    for s in range(8):
        r = s.bit_count()
        e = odd(9) if r % 2 == 0 else {0: y[0]}
        B = times({s: one}, e)

        def change(w, v):
            t = plus(integrate(insert(F, w, v)), scale(-1, base))
            return (
                cut(9, t)
                if r % 2 == 0
                else {i: v.subs({2: 0}) for i, v in diff(2, t).items()}
            )

        val = change([plus(H, scale(-1, cut(i, B))) for i, H in enumerate(W)], V)
        for i in (0, 1):
            Q = V.copy()
            Q[i] = plus(Q[i], B)
            val = plus(val, scale(-1, diff(i, change(W, Q))))
        pair = (-1) ** (r + 1) * sign(s, 7 - s)
        pieces.append(times({7 - s: one}, scale(pair, val)))
    return plus(*pieces)


def image(symbol, form):
    a, e, f = symbol
    for i in reversed(f):
        form = cut(i + 3, form)
    for i in reversed(e):
        form = scale(-1, diff(i + 2, form))
    return times(a, form)


def inputs(m):
    for s in range(8):
        for r in range(3):
            for f in combinations(range(2), r):
                for e in combinations_with_replacement(range(3), m - r):
                    yield {s: one + x + z + x * z}, e, f


def verify(F, m):
    out = replacement(F)
    assert out == scale(-1, eval_symbol(F)), F
    for p in (2, 3):
        source = times(*([d(C)] * (p + m - 2)))
        branch = plus(*(image(t, source) for t in delta(F)))
        eff = times(d(out), *([d(C)] * (p - 1)))
        assert scale(factorial(p - 1), d(branch)) == scale(-factorial(p + m - 2), eff)
    return int(bool(out))


def integrated(F, G):
    # Vary the integrated density of G, compare with the product of
    # the divergences after restoring the exact tangent derivative.
    f = (next(iter(F[0])).bit_count() + len(F[2])) % 2
    a, e, b = G
    r = eval_symbol(F)
    var = []
    tangent = []
    for k, i in enumerate(e):
        v = W.copy()
        v0 = times(a, *[v[j] for j in e[:k]])
        rest = times(*[v[j] for j in e[k + 1 :]], *[V[j] for j in b])
        term = times(v0, cut(i, r), rest)
        var.append(scale((-1) ** (f * next(iter(a)).bit_count()), term))
    for k, i in enumerate(b):
        before = times(a, *[W[j] for j in e], *[V[j] for j in b[:k]])
        rest = times(*[V[j] for j in b[k + 1 :]])
        s = (-1) ** (1 + f + f * (k + next(iter(a)).bit_count()))
        var.append(scale(s, times(before, diff(i, r), rest)))
        tangent.append(scale(s, diff(i, times(before, r, rest))))
    actual = integrate(plus(*var))
    expected = integrate(plus(scale((-1) ** f, times(r, eval_symbol(G))), *tangent))
    assert actual == expected, (F, G)
    return int(bool(actual))


def main():
    counts = {}
    for m in (2, 3):
        forms = list(inputs(m))
        counts[m] = [len(forms), sum(verify(F, m) for F in forms)]
    loop = []
    for m, n in ((2, 2), (2, 3), (3, 3)):
        P = list(inputs(m))
        Q = list(inputs(n))
        loop.append(
            [
                m,
                n,
                len(P),
                sum(integrated(F, Q[(37 * i + 19) % len(Q)]) for i, F in enumerate(P)),
            ]
        )
    print(json.dumps(dict(variational=counts, compositions=loop), indent=2))


if __name__ == "__main__":
    main()
