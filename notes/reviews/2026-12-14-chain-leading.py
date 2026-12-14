"""Leading monomial on the seven zero-power face, in segment coordinates."""

from itertools import combinations
from fractions import Fraction as F
from collections import Counter
from math import factorial, prod
import runpy
from pathlib import Path
import json

lib = runpy.run_path(str(Path(__file__).with_name("2026-12-14-periods.py")))
vcore, Z, Q, sign, G = [lib[k] for k in ("vcore", "Z", "Q", "sign", "G")]
default_priority = (12, 0, 5, 11, 3, 14, 1, 10, 2, 13, 7, 4, 9, 8, 6)
I = tuple(range(14))
unit = tuple(range(6))


def evaluate(graph, word, priority=None):
    powers, limit = priority if priority is not None else (default_priority, 8)
    assert sorted(powers) == list(range(15)) and 0 < limit <= 15
    W = [100**j for j in powers]
    active = tuple(i for i in range(15) if powers[i] < limit)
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
    assert groups[-1] == [18]
    reps = [s[-1] for s in groups]
    C0 = Z([[r[e] for e in reps] for r in C.tolist()])

    def metric(inds):
        S = Z([[row[i] for i in inds] for row in C0.tolist()])
        return S * S.transpose()

    determinants = {D: int(metric(D).det()) for D in combinations(active, 6)}
    assert set(determinants.values()) <= {0, 1}
    u = min(sum(W[i] for i in D) for D in determinants if determinants[D])
    J = [[{} for _ in range(15)] for _ in range(15)]
    for D in combinations(active, 5):
        m = metric(D).tolist()
        a = Z(
            [
                [
                    (-1) ** (i + j)
                    * int(
                        Z(
                            [[m[k][l] for l in unit if l != i] for k in unit if k != j]
                        ).det()
                    )
                    for j in unit
                ]
                for i in unit
            ]
        )
        H = C0.transpose() * a * C0
        cost = sum(W[i] for i in D)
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
    for e in I:
        for k in range(2):
            ans = Counter()
            for D in combinations(active, 6):
                if determinants[D]:
                    ans[sum(W[i] for i in D), 0] += route[reps[e]][k]
            for i in active:
                s = groups[i]
                for n, c in J[e][i].items():
                    a = n + W[i]
                    ans[a, 0] -= c * route[s[-1]][k]
                    for v in s[:-1]:
                        j = edges[v][1] - 9
                        ans[a, j] -= c * (route[v][k] - route[s[-1]][k])
            if any(ans.values()):
                b = min(a for (a, j), v in ans.items() if v)
                Y[k][e] = (b, [ans[b, j] for j in range(5)])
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
                    z * m,
                    fixed + tuple(reps[e] for e in A),
                )
        bundles.append(block)
    options = []
    for K in combinations(I, 6):
        det = int(Z([[r[e] for e in K] for r in C0.tolist()]).det())
        if not det:
            continue
        wick = []
        for P in lib["pairs"]:
            factors = [J[K[i]][K[j]] for i, j in P]
            if not all(factors):
                continue
            wick.append(
                (sum(min(z) for z in factors), prod(z[min(z)] for z in factors))
            )
        if not wick:
            continue
        minw = min(w for w, v in wick)
        h = sum(v for w, v in wick if w == minw)
        rest = [e for e in I if e not in K]
        for A in combinations(rest, 4):
            D = tuple(e for e in rest if e not in A)
            if A not in bundles[0] or D not in bundles[1]:
                continue
            a, r, pos = bundles[0][A]
            b, t, v = bundles[1][D]
            z = sign(pos + v + tuple(reps[i] for i in K))
            options.append((a + b + minw, -det * h * r * t * z, A, D))
    weight = min(t[0] for t in options)
    assert weight + sum(W[i] * (len(s) - 1) for i, s in enumerate(groups)) < 100**limit

    def moment(A, D):
        terms = {(0, 0, 0, 0): F(1)}
        for k, rows in enumerate([A, D]):
            for row in rows:
                f = Counter()
                for j, c in enumerate(Y[k][row][1]):
                    if c:
                        for i, v in terms.items():
                            f[tuple(x + (l + 1 == j) for l, x in enumerate(i))] += v * c
                terms = f
        return sum(
            x
            * prod(factorial(a) for a in key)
            / prod(
                factorial(len(s) - 1 + sum(key[edges[h][1] - 10] for h in s[:-1]))
                for s in groups
            )
            for key, x in terms.items()
        )

    cost = (
        weight + sum(W[i] * (len(s) - 1) for i, s in enumerate(groups)) - 6 * u - W[-1]
    )
    val = sum(v * moment(a, b) for w, v, a, b in options if w == weight) / 8
    return (
        [cost // i % 100 for i in W],
        str(val),
        len(options),
        sum(1 for z in options if z[0] == weight),
    )


if __name__ == "__main__":
    W = [100**j for j in default_priority]
    rows = {
        i: evaluate(i, w)
        for i, w in [(100, [0, 2, 3, 1]), (101, [0, 2, 3, 1]), (112, [0, 3, 1, 2])]
    }
    goal = [0, 4, 4, 0, 5, 0, 4, 0, 5, 0, 4, 3, 0, 0, 1]
    assert rows[101][0] == goal and rows[101][1] == "-1/17280"
    assert all(
        sum(w * (x - y) for w, x, y in zip(W, rows[i][0], goal)) > 0 for i in (100, 112)
    )
    print(json.dumps(rows, indent=2))
