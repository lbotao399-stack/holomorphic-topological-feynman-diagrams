"""Reversed radial and quotient-ring checks for both Wilson prism channels."""

from importlib import import_module
from functools import cache
from math import prod
import json
from flint import fmpq as Q

adj = import_module("2026-12-13-square-adjacent")
opp = adj.opp


@cache
def rational(u, e, n, E, s, t):
    r = opp.x
    L = (s + t) * r + s * t
    quotient, rest = divmod(r**u * (E - r) ** e, L**n)
    a = sum(w * E ** (i + 1) / (i + 1) for i, w in enumerate(quotient))
    b = Q(0)
    if n:
        basis = [L ** (n - j) for j in range(1, n + 1)]
        for j, w in enumerate(opp.linear(basis, rest, n), 1):
            if j == 1:
                b = w / (s + t)
            else:
                a += w * (L(E) ** (1 - j) - L(0) ** (1 - j)) / ((1 - j) * (s + t))
    return a, b


def radial(q, a, b, C, D, A, B):
    assert (B + C) * (A + C) == D**2 + C**2
    u, v = adj.moment(q, a, b, D / C, (B + C) / C)
    x, y = adj.moment(q, b, a, D / C, (A + C) / C)
    assert (x, y) == (u, v)
    w = (D**2 / C) ** (a + b + 2) / D**q
    return u * w, v * w


def probe(X, H, Y, P, q, x, h, y, alpha, beta):
    d = x**4
    F = (1 - d) / (1 + h**2)
    E = h**2 * F
    a0, b0 = Q(7, 5), Q(5, 9)
    r, s = E / 3, alpha * F
    D = x**2 * F * h / y
    w = (D**2 / d - E * F) / (E + F)
    t = beta * w
    A, B, C = d * E, d * F, E * F + w
    assert D**2 == A * B + (A + B) * C
    L = r * s + r * t + t * s
    z = (a0, b0, w - t, d, E - r, F - s, L / s, L / r, L / t)

    def at(f):
        return sum(
            int(v) * prod(t ** int(u) for t, u in zip(z, row)) for row, v in f.terms()
        )

    assert at(X) == at(H) == sum(z[-3:])
    assert at(Y) == at(X) * (D**2 + (B + C) * a0 + (A + C) * b0 + a0 * b0)
    jac = 4 * x**3 * 2 * E / ((1 + h**2) * h) * 2 * D**2 / (d * (E + F) * y)
    totals = [Q(0)] * 4
    m = (q - 3) // 2
    rad = {
        (a, b): radial(q, a, b, C, D, A, B) for a in range(m + 1) for b in range(m + 1)
    }
    for powers, c in P.terms():
        a, b, l, j, e, f, g, i, k = map(int, powers)
        v = (
            int(c)
            * (w - t) ** l
            * d**j
            * (F - s) ** f
            * s ** (m + 1 - g)
            * t ** (m + 1 - k)
        )
        for row, U in enumerate(rad[a, b]):
            for col, V in enumerate(
                rational(m + 1 - i, e, 2 * m + 3 - g - i - k, E, s, t)
            ):
                totals[2 * row + col] += v * U * V
    return [str(jac * b / 1179648) for b in totals]


def verify():
    key, X, H, Y, channels, rows = list(opp.resistance.cores())[5]
    data = json.loads((opp.BASE / "prism/check.json").read_bytes())
    cases = []
    for P, q in channels:
        assert len(P) == {7: 2330, 9: 14820}[q]
        for rec in data["channels"][str(q)]["examples"]:
            v = probe(X, H, Y, P, q, *map(Q, rec["point"]))
            assert v == rec["coefficients"]
            cases.append(dict(q=q, point=rec["point"], coefficients=v))
    return dict(
        probes=cases,
        divisions=rational.cache_info().currsize,
        moments=adj.moment.cache_info().currsize,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=1))
