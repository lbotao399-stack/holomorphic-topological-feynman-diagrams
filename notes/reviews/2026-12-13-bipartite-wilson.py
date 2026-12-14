"""Both unfolded pole systems and reversed terminal integration on graph 6."""

from importlib import import_module
from math import prod
from flint import fmpq as Q
import json

prism = import_module("2026-12-13-prism-wilson")
opp = prism.opp


def verify(X, H, Y, poly, k, x, y, s, t):
    q = 1 / (1 + k * k)
    p = 1 - q
    D = k * q / x
    R = p * q * (1 / x**2 - 1)
    c = y ** (-2) - 1
    A, B, C = p / D**2, q / D**2, R / D**2 + c
    delta = 1 / (D * y)
    assert delta**2 == A * B + (A + B) * C
    rad = {
        (a, b): prism.radial(7, a, b, C, delta, A, B)
        for a in range(3)
        for b in range(3)
    }
    u, v, w = p * s, q * s * t, R / 3
    U, V, W = p - u, q - v, R - w
    L = opp.jac((u, v, w))
    N = opp.jac((U, V, W))
    a, b = Q(2, 11), Q(1, 5)
    values = (a, b, c, u / L, U / N, v / L, V / N, w / L, W / N)

    def at(f):
        return sum(
            int(h) * prod(z ** int(r) for z, r in zip(values, T)) for T, h in f.terms()
        )

    assert at(X) == at(H) == D**2 / (L * N)
    assert at(Y) == at(X) * (a * b + (B + C) * a + (A + C) * b + delta**2)

    def columns(u, v, U, V, reverse):
        sums = [[Q(0)] * 5 for _ in range(2)]
        for key, h0 in poly.terms():
            a, b, j, d, e, f, g, h, i = map(int, key)
            m = d + f + h - 2
            n = e + g + i - 2
            factors = opp.split(h, i, m, n, u / R, v / R, U / R, V / R)
            r = (
                int(h0)
                * c**j
                * u**d
                * v**f
                * U**e
                * V**g
                * R ** (1 + h + i - 2 * m - 2 * n)
            )
            for z, vals in zip(rad[b, a] if reverse else rad[a, b], sums):
                for j0, value in enumerate(factors):
                    vals[j0] += z * r * value
        return sums

    direct = columns(u, v, U, V, False)
    assert direct == columns(v, u, V, U, True)
    exchanged = columns(U, V, u, v, False)
    jac = 2 * (2 * k * q * q) * (2 * D**2 / x) * (2 / y**3) * (p * q * s)
    out = []
    for l, r in zip(direct, exchanged):
        assert l == r[:1] + r[3:] + r[1:3]
        out.extend([l[0] + l[1] + r[3], l[2] + r[4]])
    return [str(v * jac / (2359296 * D**10)) for v in out]


def check():
    key, X, H, Y, (b, d), rows = list(opp.resistance.cores())[6]
    assert b is None and d[1] == 7 and len(d[0]) == 3972
    cases = []
    for rec in json.loads((opp.BASE / "bipartite/check.json").read_bytes())["examples"]:
        val = verify(X, H, Y, d[0], *map(Q, rec["point"]))
        assert val == rec["coefficients"]
        cases.append(dict(point=rec["point"], coefficients=val))
    return dict(
        probes=cases,
        divisions=opp.split.cache_info().currsize,
        moments=prism.adj.moment.cache_info().currsize,
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
