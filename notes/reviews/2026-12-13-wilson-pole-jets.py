"""Independent original Laplacians at the pole, keeping both test rows."""

from pathlib import Path
import sys, json
from itertools import product, permutations, combinations
from math import prod
from collections import Counter
from flint import fmpq as F, fmpq_poly as P, fmpq_mat as M
import networkx as nx

HERE = (
    Path(__file__).resolve().parents[2] / "explore/line-defects/4d-cs-crossing/chambers"
)
sys.path.insert(0, str(HERE / "arbitrary-poles"))
import jets


def atlas():
    out = []
    for G in nx.graph_atlas_g():
        n = len(G)
        if (
            n < 6
            or not nx.is_connected(G)
            or G.size() != 2 * n - 6
            or max(dict(G.degree).values()) > 3
        ):
            continue
        E = [
            (k, S, sum(G.has_edge(a, b) for a, b in combinations(S, 2)))
            for k in range(1, n + 1)
            for S in combinations(G, k)
        ]
        if any(e and 2 * e > 3 * k - 4 for k, S, e in E):
            continue
        aut = list(nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
        for i, j in permutations(G, 2):
            if G.has_edge(i, j) or set(G[i]) == set(G[j]):
                continue
            if any((a[i], a[j]) < (i, j) for a in aut):
                continue
            d = [3 - G.degree(k) - int(k in (i, j)) for k in range(n)]
            if min(d) < 0 or max(d) > 1:
                continue
            if any(2 * e + sum(d[v] for v in S) > 3 * k - 2 for k, S, e in E):
                continue
            H = nx.Graph(G)
            for v in H:
                H.nodes[v]["root"] = int(v == i) + 2 * int(v == j)
            out.append(H)
    return out


def check_shape(g, atlas):
    U = nx.Graph((a - g.l, b - g.l) for a, b in g.edges[g.l :])
    for v in U:
        U.nodes[v]["root"] = int(v == g.xroot) + 2 * int(v == g.yroot)
    (i,) = [
        i
        for i, J in enumerate(atlas)
        if nx.is_isomorphic(U, J, node_match=lambda a, b: a == b)
    ]
    atlas.pop(i)


def raw(g, alpha, st, k, pair):
    edges, delx, ix = jets.R.simplify(g)

    def heat(u):
        A = [F(x) for x in alpha]
        A[k] += u
        raw = [A[j] for j in ix]
        for h, w in zip(delx, st):
            left = edges[ix[h]][0]
            for i, j in enumerate(ix):
                if j == ix[h]:
                    raw[i] *= w if left in g.edges[i] else 1 - w

        def cov(D):
            R = M(D)
            B = M([[F(c) / x for c in row] for row, x in zip(D, raw)])
            L = R.transpose() * B
            det = L.det() * prod(raw)
            if det:
                T = det * B * L.inv()
            else:
                n = range(L.nrows())
                T = (
                    prod(raw)
                    * B
                    * M(
                        [
                            [
                                (-1) ** (i + j)
                                * M(
                                    [
                                        [L[a, b] for b in n if b != i]
                                        for a in n
                                        if a != j
                                    ]
                                ).det()
                                for j in n
                            ]
                            for i in n
                        ]
                    )
                )
            return det, T, T * B.transpose()

        Y, A, K = cov(g.dy)
        _, B, C = cov(g.dx)
        X = [[A[i, g.xroot], A[i, g.yroot]] for i in range(g.e)]
        weights = {}
        for x, y, z, w in g.choices:
            a, b, c, d = z
            weight = w * (K[a, b] * K[c, d] + K[a, c] * K[b, d] + K[a, d] * K[b, c])
            if g.l == 3:
                weight *= C[x[0], x[1]]
            else:
                i, j = pair
                weight *= B[x[0], j - 1] - (B[x[0], i - 1] if i else 0)
            if not weight:
                continue
            q = [weight]
            for j in y:
                a, b = X[j]
                q = [q[0] * b] + [t * a + h * b for t, h in zip(q, q[1:])] + [q[-1] * a]
            for a, t in enumerate(q):
                weights[a] = weights.get(a, 0) + t
        return Y, X[: g.l], [weights.get(i, F(0)) for i in range(5)]

    return heat


def poly(x, y):
    return P([2 * x - y, y - x])


def interpolate(ys):
    # at 1,...,8, raw products of at most 7 affine entries
    x = P([0, 1])
    out = P()
    w = P([1])
    for i in range(1, 9):
        out += ys[0] * w
        w = w * (x - i) / i
        ys = [b - a for a, b in zip(ys, ys[1:])]
    return out


def bern(q):
    # values at 1/4,1/2,3/4; coefficients of degree 2
    a, b, c = q
    u, v = 3 * a - 3 * b + c, 3 * c - 3 * b + a
    return u, 2 * b - (u + v) / 2, v


def polarity(row):
    B = [
        t for y in zip(*(bern(row[k : k + 3]) for k in range(0, 9, 3))) for t in bern(y)
    ]
    assert any(B) and (min(B) >= 0 or max(B) <= 0), B
    return 1 if max(B) > 0 else -1


def check(index, g, kind, cert, pair, resonance):
    n = g.e - 2
    if kind >= 3:

        def Y(t):
            return raw(g, (t,) + others, (F(1, 3), F(1, 2)), 0, pair)(0)[0]

        j = cert[0]
        others = tuple(a * a + j * a + 1 for a in range(2, n + 1))
        a, b = Y(1), Y(2)
        point = (b - 2 * a,) + tuple((b - a) * u for u in others)
    elif kind:
        point = jets.SPECIAL[jets.SPECIAL_CLASS[index]][pair]
        if resonance:
            point = jets.RESONANCE[jets.SPECIAL_CLASS[index], pair]
    else:
        point = tuple(i + 2 for i in range(n))
    checks = []
    for st in product([F(k, 4) for k in (1, 2, 3)], repeat=2):
        values = raw(g, point, st, 0, pair)
        ev = [values(k) for k in range(1, 9)]
        Y = poly(ev[0][0], ev[1][0])
        assert Y[1] and (not kind or not Y[0])
        R = [
            tuple(poly(u, v) for u, v in zip(x, y)) for x, y in zip(ev[0][1], ev[1][1])
        ]
        Q = []
        for a, col in enumerate(zip(*(u[2] for u in ev))):
            f = interpolate(col)
            if a in (0, 4) or not kind:
                assert not f
                continue
            order = 1 if kind >= 3 else 2
            v, r = divmod(f, Y ** (2 + order) * P([point[0], 1]))
            assert not r
            Q.append(v)
        if not kind:
            continue
        sx, sy = R[0][0][0], R[0][1][0]
        for x, y in R:
            assert x[0] * y[0] > 0 and sx * y[0] == sy * x[0]
        row = [x[0] for x, y in R] + [sy]
        if kind >= 3:
            ratio = F(cert[1])
            assert [a[0] for a in Q] == [
                ratio * v for v in (sy * sy, 2 * sx * sy, sx * sx)
            ]
        else:
            if index in (204, 228):
                Q.reverse()
                R = [(b, a) for a, b in R]
            assert not Q[0]
            A, B = Q[2], Q[1]
            row.extend([A[0], B[0]])
            if kind == 2:
                for x, y in R:
                    v, r = divmod(2 * A * y + B * x, Y)
                    assert not r
                    row.append(v[0])
        checks.append(row)
    if not checks:
        return []
    signs = list(map(polarity, zip(*checks)))
    if kind == 1:
        assert signs[-2:] == cert and cert[0] == cert[1]
    elif kind == 2:
        assert signs[5] == -signs[6]
        if not resonance:
            assert signs[5:7] == cert[:2]
        if resonance:
            assert all(a * b == cert[-1] for a, b in zip(signs, signs[7:]))
    return signs


def main():
    U = atlas()
    assert Counter(map(len, U)) == {6: 12, 7: 30}
    data = json.load(open(HERE / "arbitrary-poles/jets.json"))
    D = {i: (g, o) for i, g, o in jets.shapes()}
    expected = []
    for i, (g, o) in D.items():
        check_shape(g, U)
        expected.extend(
            (i, o, list(pair))
            for pair in (combinations(range(g.l), 2) if g.l == 4 else [()])
        )
    assert not U
    canonical = json.load(open(HERE / "resistance.json"))
    rows = []
    for record, key in zip(data["rows"], expected, strict=True):
        index, order, pair, kind, cert = record
        assert (index, order, pair) == key
        pair = tuple(pair)
        g, o = D[index]
        if g.choices is None:
            g.choices = list(g.exterior())
        # Match each rooted multigraph directly, including parallel spokes
        edges, _, _ = jets.R.simplify(g)

        def marked(edges):
            H = nx.MultiGraph(edges)
            for v in H:
                H.nodes[v]["mark"] = v if v in (0, 1) else 2
            return H

        def root(v):
            return int(v not in pair) if v < g.l else v

        G = marked([(root(a), root(b)) for a, b in edges])
        assert [kind] == [
            j
            for j, row in enumerate(canonical)
            if nx.is_isomorphic(G, marked(row["edges"]), node_match=lambda a, b: a == b)
        ]
        out = [check(index, g, kind, cert, pair, False)]
        if kind == 2:
            out.append(check(index, g, kind, cert, pair, True))
        rows.append([index, pair, kind, out])
    return dict(
        signs=rows, laplacian_pairs=sum(72 * len(r[-1]) + 2 * (r[2] >= 3) for r in rows)
    )


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))
