"""Endpoint constants for the ordered fifth-order two-square scalar."""

import json
from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as sy


@lru_cache(None)
def sh(x, y):
    if not x or not y:
        return (x + y,)
    return tuple(x[0] + w for w in sh(x[1:], y)) + tuple(y[0] + w for w in sh(x, y[1:]))


def words(n):
    return ["".join(w) for w in product("01", repeat=n)]


@lru_cache(None)
def Z(w):
    if not w:
        return sy.Integer(1)
    if w[0] == "0" and w[-1] == "1":
        return sy.Symbol("z" + w)
    x, y = (w[0], w[1:]) if w[0] == "1" else (w[-1], w[:-1])
    c = Counter(sh(x, y))
    d = c.pop(w)
    return -sum(map(Z, c.elements()), sy.Integer(0)) / d


x = sy.symbols("x")


def inverse(p):
    return sy.expand(sum((-1) ** i * sy.diff(p, x, i) for i in range(8)))


@lru_cache(None)
def jet(w, b):
    if not w:
        return (sy.Integer(0) + 1, sy.Integer(0))
    a, y = jet(w[1:], b)
    s = 1 - 2 * b
    r = int(w[0]) == b
    u = Z(w) if b else 0
    return (
        u + s * sy.integrate(a, x) if r else sy.Integer(0) + u,
        s * inverse(y if r else a),
    )


@lru_cache(None)
def I(w, e, p):
    if p == 1:
        return Z(str(e) + w)
    A, B = jet(w, 0), jet(w, 1)
    res = (B[1] - A[0] if e else A[1] - B[0]).subs(x, 0)
    if w:
        a, r = int(w[0]), w[1:]
        res += (1 - 2 * e) * (I(r, e, 2) if a == e else I(r, 0, 1) + I(r, 1, 1))
    return res


t = sy.symbols("t")
u = 1 - t
A = [(1 + t, "", "01"), (2 * u, "", "1"), (-3 * t, "", "")]
A = [(c / t**2, a, b) for c, a, b in A]
B = [
    (-(1 + 3 * t) / u**2, "01", "0"),
    (-(1 + 3 * t) / u**2, "", "010"),
    (-(1 + 3 * t) / u**2, "", "000"),
    (-2 * (1 + 3 * t) / u**2, "001", ""),
    (-(9 + 5 * t) / u**2, "", "0"),
    (-14 / u, "", ""),
    (-4 / u, "01", ""),
    (-4 / u, "", "10"),
    (-4 / u, "", "00"),
]


def integral():
    out = 0
    for a, i, r in A:
        for b, j, s in B:
            c = sy.expand(a * b * t**2 * u**2)
            l = [
                (0, 2, c.subs(t, 0)),
                (1, 2, c.subs(t, 1)),
                (0, 1, sy.diff(c, t).subs(t, 0) + 2 * c.subs(t, 0)),
                (1, 1, -sy.diff(c, t).subs(t, 1) + 2 * c.subs(t, 1)),
            ]
            assert (
                sy.cancel(sum(v / (u if e else t) ** p for e, p, v in l) - a * b) == 0
            )
            z = Z(i) * Z(j)
            out += z * sum(v * I(w, e, p) for w in sh(r, s) for e, p, v in l if v)
    return sy.expand(out)


def indices(w):
    return tuple(1 + len(u) for u in w.split("1")[:-1])


def word(s):
    return "".join("0" * (a - 1) + "1" for a in s)


@lru_cache(None)
def stuff(x, y):
    if not x or not y:
        return (x + y,)
    return (
        tuple(x[:1] + w for w in stuff(x[1:], y))
        + tuple(y[:1] + w for w in stuff(x, y[1:]))
        + tuple((x[0] + y[0],) + w for w in stuff(x[1:], y[1:]))
    )


def reduce(out):
    vals = {}
    counts = []
    for n in range(2, 7):
        S = ["0" + w + "1" for w in words(n - 2)]
        E = []
        for w in S:
            E.append(Z(w) - Z("".join(str(1 - int(c)) for c in w[::-1])))
        for m in range(2, n):
            for w in ["0" + w + "1" for w in words(m - 2)]:
                if m == n - 1:
                    E.append(
                        sum(Z(v) for v in sh(w, "1"))
                        - sum(Z(word(v)) for v in stuff(indices(w), (1,)))
                    )
                    continue
                for r in ["0" + w + "1" for w in words(n - m - 2)]:
                    z = Z(w) * Z(r)
                    E.append(z - sum(Z(v) for v in sh(w, r)))
                    E.append(z - sum(Z(word(v)) for v in stuff(indices(w), indices(r))))
        E = [sy.expand(e.xreplace(vals)) for e in E]
        V = [Z(w) for w in S if n not in (2, 3, 5) or w != "0" * (n - 1) + "1"]
        sol = sy.solve(E, V, dict=True)
        assert not V or (len(sol) == 1 and len(sol[0]) == len(V))
        if sol:
            vals.update(sol[0])
        counts.append([n, len(E), len(V)])
        assert all(sy.expand(e.xreplace(vals)) == 0 for e in E)
    return counts, sy.expand(out.xreplace(vals))


if __name__ == "__main__":
    v = integral()
    counts, r = reduce(v)
    z = Z("01")
    assert r == 93 * z**3 / 35 + 259 * z**2 / 10 + 56 * z - 174
    value = sy.expand(r.subs(z, sy.pi**2 / 6))
    assert (
        value == 31 * sy.pi**6 / 2520 + 259 * sy.pi**4 / 360 + 28 * sy.pi**2 / 3 - 174
    )
    print(
        json.dumps(
            dict(
                convergent_words=str(v),
                weight_equations_unknowns=counts,
                reduced=str(r),
                period=str(value),
            ),
            indent=2,
            sort_keys=True,
        )
    )
