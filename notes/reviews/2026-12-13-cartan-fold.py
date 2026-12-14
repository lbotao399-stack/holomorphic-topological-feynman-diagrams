"""Duffy rule on all ordered placements and a symmetric marked integral."""

from pathlib import Path
from itertools import product
from hashlib import sha256
from math import comb
import sys, json, runpy
from flint import arb, ctx, nmod_mat
import sympy as sp

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "explore/five-d-cs-costello/order-six/cartan"
sys.path.insert(0, str(BASE))
import fold

p = 10**9 + 7


def control():
    w = sp.symbols("w", positive=True)
    r = 3 - 2 * sp.sqrt(2)
    W = sp.sqrt(3) + sp.sqrt(2)
    u = (w - 1) / (w + 1)
    R = (1 - 2 * u * u) / (u * u * (2 - u * u))
    H = -4 / (w * w - 1) + 12 * (w * w - 1) / (w**4 - 34 * w * w + 1)
    assert sp.cancel(sp.diff(R, w) / R - H) == 0
    G = sum(
        sp.Rational((-1) ** i * comb(12, 6 + i), 2 * i) * (w ** (2 * i) - w ** (-2 * i))
        for i in range(1, 7)
    )
    assert sp.cancel(sp.diff(G, w) + 924 / w - (w - w**-1) ** 12 / w) == 0
    a = [429590474, 12642506, 373256, 10744, 346, 10]
    F = -sum(s * (w ** (2 * i) + w ** (-2 * i - 2)) / 15 for i, s in enumerate(a))
    f = (w + 1 / r) * (w - r) / ((w + r) * (1 / r - w))
    assert sp.simplify(f.subs(w, 1)) == 1 and sp.simplify(f.subs(w, W)) == 3
    c = sp.Integer(295068984) * sp.sqrt(2) / 5
    assert sp.cancel(-G * H - F - c * sp.diff(f, w) / f, extension=sp.sqrt(2)) == 0
    value = -sum(
        sp.Rational(s, 15 * (2 * i + 1))
        * (W ** (2 * i + 1) - (sp.sqrt(3) - sp.sqrt(2)) ** (2 * i + 1))
        for i, s in enumerate(a)
    )
    assert sp.expand(value) == -sp.Integer(3369685924784) * sp.sqrt(2) / 51975
    ctx.prec = 512
    z = arb(2).sqrt()
    W = z + arb(3).sqrt()
    r = 3 - 2 * z

    def L(x):
        return x.polylog(2) - (-x).polylog(2)

    Q = arb.pi() ** 2 / 2 - 2 * L(1 / W) + L(r / W) - L(r * W)
    ans = (
        924 * Q + 295068984 * z * arb(3).log() / 5 - 3369685924784 * z / 51975
    ) / 54525952
    return int((ans * 10**70).floor().unique_fmpz())


def grids():
    t = zip(
        [142712643, 249595260, 696002683, 911689422],
        [263420264, 221268268, 487987655, 27323821],
    )
    s = zip(
        [197611840, 233184363, 400893910, 607801468, 736307465, 824198456],
        [312837827, 260151037, 420918058, 389817738, 422893892, 693381466],
    )
    t, s = list(t), list(s)
    for nodes, m, d in [(t, 0, 6), (s, 1, 9)]:
        assert all(
            (i + 1 + m) * sum(w * pow(x, i, p) for x, w in nodes) % p == 1
            for i in range(d + 1)
        )
    a = [(x, y, z, u * v * w % p) for (x, u), (y, v), (z, w) in product(t, repeat=3)]
    b = [
        (x, x * y % p, z, u * v * w % p) for (x, u), (y, v), (z, w) in product(s, t, t)
    ]
    rational = fold.ordered()
    assert all(0 < y < x < 1 and 0 < z < 1 for x, y, z, w in rational)
    for i, j, k in product(range(7), repeat=3):
        if i + j + k <= 9:
            assert (
                sum(w * x**i * y**j * z**k for x, y, z, w in rational)
                * (i + j + 2)
                * (j + 1)
                * (k + 1)
                == 1
            )
    return a, b, [(z, x, y, w) for x, y, z, w in b]


def verify(path):
    prior = runpy.run_path(str(HERE / "2026-12-13-cartan-star.py"))
    _, extra, _, cores = fold.get(path)
    rules = grids()
    rows = [
        [str(len(rule))] + [" ".join(map(str, entry)) for entry in rule]
        for rule in rules
    ]
    for j, g, m, D, W in extra:
        group = 0 if 2 not in m else 1 if m.index(2) < m.index(1) else 2
        E = []
        u = 10
        for (a, b), n in zip(cores[g], m):
            loc = [a, *range(u, u + n), b]
            E.extend(zip(loc, loc[1:]))
            u += n
        C, route = prior["frame"](E)
        if prior["sign"](E, C) < 0:
            C[0] = [-v for v in C[0]]
        terms = [g, j, D, *m] + sum(
            C + [route(10, 12), route(11, 12)] + list(map(list, W)), []
        )
        rows[group].append(" ".join(map(str, terms)))
    raw = fold.compile_run(["\n".join(block) + "\n" for block in rows])
    before = json.loads((BASE / "core.json").read_text())["ranks"]
    total = {int(k): sum(v["values"], []) for k, v in before.items()}
    for line in "".join(raw).splitlines():
        g, j, *values = map(int, line.split())
        total[g] = [(x + y) % p for x, y in zip(total[g], values, strict=True)]
    ranks = [nmod_mat(3, 3, total[g], p).rank() for g in sorted(total)]
    assert sum(ranks) == 33
    return dict(
        nodes=list(map(len, rules)),
        terms=[len(b) - 1 - len(a) for a, b in zip(rules, rows)],
        digest=sha256("".join(raw).encode()).hexdigest(),
        ranks=ranks,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(control_floor_10_70=control(), placements=verify(sys.argv[1])),
            indent=2,
        )
    )
