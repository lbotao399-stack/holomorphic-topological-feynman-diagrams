"""Full weighted face on core 28 via 19-segment currents and cofactor products."""

from flint import fmpq_mpoly_ctx, fmpq

from itertools import combinations
from fractions import Fraction as F
from collections import Counter
from math import factorial, prod
import runpy
from math import comb
from pathlib import Path
import json

lib = runpy.run_path(str(Path(__file__).with_name("2026-12-14-periods.py")))
vcore, Z, Q, sign, G = [lib[k] for k in ("vcore", "Z", "Q", "sign", "G")]
active = tuple(range(15))
I = tuple(range(14))
unit = tuple(range(6))


def evaluate(graph, word, priority=None, point=None):
    paths = G[graph]["chains"]
    index = [[j for j in range(len(p) - 1)] for p in paths]
    edges = [a for p in paths for a in zip(p, p[1:])]
    V = vcore.Net(14, tuple(edges))
    C = Z(V.cycle_basis())
    B = Z(V.Bmat()).transpose()
    p = Q(
        [[0, 0]] * 10
        + [[int(w == 0) - int(w == 1), int(w == 2) - int(w == 3)] for w in word[:3]]
    )
    R = Q(B).transpose() * (B * B.transpose()).inv() * p
    assert B * R == p
    route = [[F(str(x)) for x in a] for a in R.tolist()]
    groups = []
    k = 0
    for h in index:
        groups.append([k + i for i in h])
        k += len(h)
    assert groups[-1][-1] == 18
    reps = [s[-1] for s in groups]
    C0 = Z([[r[e] for e in reps] for r in C.tolist()])

    def metric(inds):
        S = Z([[row[i] for i in inds] for row in C0.tolist()])
        return S * S.transpose()

    determinants = {D: int(metric(D).det()) for D in combinations(active, 6)}
    assert set(determinants.values()) <= {0, 1}
    u = sum(prod(t[i] for i in D) for D in determinants if determinants[D])
    J = [[{} for _ in range(15)] for _ in range(15)]
    for D in combinations(active, 5):
        # The adjugate on a five-column metric is determined by its signed minors.
        rows = C0.tolist()
        v = Z(
            [
                [
                    (-1) ** j
                    * int(Z([[rows[i][k] for k in D] for i in unit if i != j]).det())
                ]
                for j in unit
            ]
        )
        a = v * v.transpose()
        H = C0.transpose() * a * C0
        cost = D
        for i, row in enumerate(H.tolist()):
            for j, v in enumerate(row):
                if v:
                    J[i][j][cost] = int(v)
    Y = [{}, {}]
    mandatory = [{}, {}]
    for i, s in enumerate(groups):
        for e in s[:-1]:
            for k in range(2):
                v = route[e][k] - route[e + 1][k]
                if v:
                    assert abs(v) == 1
                    mandatory[k][e] = (i, int(v))
    L = [[sum(prod(t[i] for i in D) * v for D, v in p.items()) for p in r] for r in J]
    for k in range(2):
        for e in I:
            y = u * fmpq(str(route[reps[e]][k]))
            for i in active:
                s = groups[i]
                w = fmpq(str(route[s[-1]][k]))
                for a in s[:-1]:
                    w += (
                        fmpq(str(route[a][k] - route[s[-1]][k]))
                        * Zeta[edges[a][1] - 10]
                    )
                y -= t[i] * L[e][i] * w
            if y:
                Y[k][e] = y

    def minpair(poly):
        if not poly:
            return (10**9, 0)
        d = poly.to_dict()
        W = lambda e: sum(x * y for x, y in zip(e, weights))
        a = min(map(W, d))
        if point is not None:
            assert len(point) == 15 and min(point) > 0
            terms = Counter()
            for k, v in d.items():
                if W(k) == a:
                    terms[(0,) * 15 + k[15:]] += v * prod(
                        x ** int(r) for x, r in zip(point, k)
                    )
            return a, ctx.from_dict(dict(terms))
        return a, ctx.from_dict({k: v for k, v in d.items() if W(k) == a})

    weights = [
        1000 * (int(i in [0, 1, 2, 5, 8, 11]) - int(i in [13, 14]))
        + int(i in [3, 4, 12])
        for i in range(15)
    ]
    floor = -4000
    if priority is not None:
        weights, floor = priority
    udegree, u = minpair(u)
    Y = [{e: minpair(p) for e, p in z.items()} for z in Y]
    L = [[minpair(p) for p in row] for row in L]
    bundles = []
    for k in range(2):
        fixed = tuple(mandatory[k])
        pre = tuple(t[0] for t in mandatory[k].values())
        m = prod(t[1] for t in mandatory[k].values())
        block = {}
        for A in combinations(sorted(Y[k]), 4):
            rows = pre + A
            z = int(Z([[r[e] for e in rows] for r in C0.tolist()]).det())
            if z:
                block[A] = (
                    sum(Y[k][i][0] for i in A),
                    prod(Y[k][i][1] for i in A),
                    z * m,
                    fixed + tuple(reps[e] for e in A),
                )
        bundles.append(block)
    count = 0
    P = 0
    deg = 10**9
    for K in combinations(I, 6):
        det = int(Z([[r[e] for e in K] for r in C0.tolist()]).det())
        if not det:
            continue
        w = [(sum(L[K[i]][K[j]][0] for i, j in r), r) for r in lib["pairs"]]
        val = min(x for x, y in w)
        if val >= 10**9:
            continue
        rest = [e for e in I if e not in K]
        h = None
        for A in combinations(rest, 4):
            D = tuple(e for e in rest if e not in A)
            if A not in bundles[0] or D not in bundles[1]:
                continue
            l, a, r, pos = bundles[0][A]
            q, b, c, j = bundles[1][D]
            if l + q + val > deg:
                continue
            if l + q + val < deg:
                deg = l + q + val
                count = P = 0
            if h is None:
                h = sum(
                    prod(L[K[i]][K[j]][1] for i, j in w2) for v, w2 in w if v == val
                )
            z = sign(pos + j + tuple(reps[i] for i in K))
            P -= det * h * a * b * (z * r * c)
            count += 1
    deg += (
        sum(weights[i] * (len(s) - 1) for i, s in enumerate(groups))
        - 6 * udegree
        - weights[-1]
    )
    out = dict(index=graph, word=word, partitions=count, terms=len(P), bound=deg)
    if deg > floor:
        assert priority is not None or graph != 176
        return out
    assert deg == floor
    T = t if point is None else point
    P = (
        P
        * prod(T[i] ** (len(s) - 1) for i, s in enumerate(groups) if len(s) > 1)
        / (8 * u**6 * T[14])
    )
    pol = Counter()
    for E, w in P.to_dict().items():
        key = E[15:]
        pol[E[:15]] += (
            F(str(w))
            * prod(factorial(a) for a in key)
            / prod(
                factorial(len(s) - 1 + sum(key[edges[h][1] - 10] for h in s[:-1]))
                for s in groups
            )
        )
    pol = {k: v for k, v in pol.items() if v}
    if priority is not None:
        out["face"] = [[list(map(int, k)), str(v)] for k, v in sorted(pol.items())]
        return out
    assert len(pol) == 15
    for x in range(5):
        for y in range(3):
            assert pol[0, x, 6 - x, 0, 0, 0, 2 + y, 4, 0, 4 - y, 4, 0, 0, 5, 5] == -F(
                comb(4, x) * comb(2, y), 3840
            )
    out["face"] = [[list(k), str(v)] for k, v in sorted(pol.items())]
    return out


ctx = fmpq_mpoly_ctx.get(
    ["t" + str(i) for i in active] + ["z" + str(i) for i in range(4)]
)
gens = ctx.gens()
t = dict(zip(active, gens))
Zeta = gens[15:]
if __name__ == "__main__":
    a, b = [0, 3, 1, 2], [0, 2, 3, 1]
    rows = [
        evaluate(i, w)
        for i, w in [(176, a), (177, a), (177, b), (178, a), (178, b), (179, a)]
    ]
    assert [v["bound"] for v in rows] == [-4000, -1999, -1999, -3000, -3000, 1]
    print(json.dumps(rows, indent=2, default=int))
