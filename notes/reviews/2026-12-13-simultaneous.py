"""Direct action on seven changing slots, carrying their odd parities."""

import json
from pathlib import Path
import itertools as it
from math import prod
import sympy as sp
from collections import Counter
from functools import cache
from flint import fmpz_mat

R = range(5)
E = tuple(tuple(int(i == j) for i in R) for j in R)
P = (E[0], E[1], (-1, -1, 0, 0, 0))
G = tuple(it.combinations(R, 2))


@cache
def D(*x):
    return int(fmpz_mat(x).det())


@cache
def flip(i, p, u, par):
    a, b = G[i]
    if par:
        return tuple(u[b] * E[a][j] - u[a] * E[b][j] for j in R)
    return tuple(D(x, E[a], E[b], p, u) for x in E)


def planar():
    x, y, z = sp.symbols("x y z")
    differences = [a - b for a, b in it.combinations((x, y, z, 0), 2)]
    target = prod(differences) * sum(a * a for a in differences)
    lhs = sum(a * b**7 + a**7 * b for a, b in ((z, x - y), (-y, x - z), (y - z, x)))
    assert sp.expand(lhs - 7 * target) == 0
    return len(sp.Poly(lhs, x, y, z).terms())


def run(wv, order):
    a, b, c = [P[i] for i in order]
    (u, v, w, r, s, t), (_, _, _, _, i, j) = zip(*wv)

    def seed(ax):
        x, y, z = ax
        return (
            D(a, x, b, u, v) * D(b, y, c, w, r) * D(c, z, a, s, i) * D(b, a, t, j, s),
            D(a, x, b, y, u) * D(b, c, v, s, i) * D(c, a, w, t, j) * D(c, z, a, r, s),
        )

    # State keys hold the seven current parities and the three moving
    # polarizations. The first four contributions contract as soon as
    # their unique action has turned a potential into a vector.
    values = {(0, tuple(E[h + 2] for h in order)): 1}
    for step in range(10):
        nxt = Counter()
        for (mask, ax), val in values.items():
            if not val:
                continue
            sgn = 1
            for k in range(7):
                old = (mask >> k) & 1
                if k < 4:
                    if not old:
                        p = (a, b, c, t)[k]
                        z = flip(step, *wv[k], 0)
                        weight = sum(h * l for h, l in zip(p, z))
                        if weight:
                            nxt[mask | 1 << k, ax] += weight * val * sgn
                else:
                    y = flip(step, (a, b, c)[k - 4], ax[k - 4], old)
                    if any(y):
                        new = ax[: k - 4] + (y,) + ax[k - 3 :]
                        nxt[mask ^ 1 << k, new] += sgn * val
                if old:
                    sgn = -sgn
        values = nxt
        if not nxt:
            return (0, 0)
    ans = [0, 0]
    for (mask, ax), val in values.items():
        if mask == 15 and val:
            h = seed(ax)
            for z in range(2):
                ans[z] += val * h[z]
    return tuple(ans)


if __name__ == "__main__":
    a, b, c = E[2:]
    results = []
    for test in [[(a, c), (b, c)] * 3, [(a, b), (b, c), (c, a)] * 2]:
        out = []
        for h in it.permutations(range(3)):
            vals = [0, 0]
            for w, t in Counter(it.permutations(test)).items():
                v = run(w, h)
                vals[0] += t * v[0]
                vals[1] += t * v[1]
            out.append(vals)
        results.append(out)
    root = (
        Path(__file__).resolve().parents[2]
        / "explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine"
    )
    src = json.loads((root / "simultaneous.json").read_text())
    for series, name in zip(results, ["pair", "cycle"]):
        assert series == [src[name]["per_hard_order"]] * 6
        assert list(map(sum, zip(*series))) == src[name]["total"]
    x, z = results[0][0]
    y, t = results[1][0]
    assert (x, t, y, z) == (-144, -48, -24, -72)
    assert x * t - y * z == 5184
    print(
        json.dumps(
            dict(
                planar_terms=planar(), orders=results, determinant=(x * t - y * z) * 36
            ),
            indent=2,
        )
    )
