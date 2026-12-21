"""Fourth-order three-probe static reduction on the prism and bipartite cores."""

import sys
from functools import cache
from importlib import import_module
from itertools import (
    combinations,
    combinations_with_replacement,
    pairwise,
    permutations,
)
from math import prod
from pathlib import Path

import flint
import networkx as nx
from flint import fmpq as Q
from flint import fmpq_mat as Mat

HERE = Path(__file__).resolve().parent
PLANAR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
sys.path[:0] = [str(HERE), str(PLANAR)]
iv = import_module("interval_four")
argv = sys.argv
try:
    sys.argv = sys.argv[:1]
    sc = import_module("soft_common")
finally:
    sys.argv = argv
gs = list(iv.graphset(4, 3))


def div(v, u):
    q, r = divmod(v, u)
    assert not r
    return q


def core(j):
    es, p, _a = gs[j]
    g = nx.Graph(es + tuple((x, 7) for x in p))
    G = nx.MultiGraph()
    for i in range(2, 8):
        for k in g[i]:
            path = [i, k]
            while k < 2:
                k = next(h for h in g[k] if h != path[-2])
                path.append(k)
            if i < k:
                G.add_edge(i, k, markers=tuple(path[1:-1]))
    return G


prism = ((0, 3), (0, 1), (0, 2), (1, 2), (1, 4), (2, 5), (3, 4), (3, 5), (4, 5))
prflow = (
    (0, 0, 1, 0),
    (0, 0, 0, -1),
    (0, 0, -1, 1),
    (1, 0, 0, -1),
    (-1, 0, 0, 0),
    (1, 0, -1, 0),
    (0, 1, 0, 0),
    (0, -1, 1, 0),
    (-1, 1, 0, 0),
)
k33 = tuple((i, j) for i in range(3) for j in range(3, 6))
kflow = (
    (0, 0, 1, 0),
    (0, 0, 0, 1),
    (0, 0, -1, -1),
    (1, 0, 0, 0),
    (0, 1, 0, 0),
    (-1, -1, 0, 0),
    (-1, 0, -1, 0),
    (0, -1, 0, -1),
    (1, 1, 1, 1),
)
ids = [
    j
    for j, (es, p, a) in enumerate(gs)
    if j not in (4, 22) and not iv.profile(es, p)[0]
]


@cache
def formula(j):
    G = nx.Graph(core(j))
    for p, flow in ((prism, prflow), (k33, kflow)):
        E = nx.Graph(p)
        maps = nx.isomorphism.GraphMatcher(E, G).isomorphisms_iter()
        for v in sorted(maps, key=lambda z: tuple(z[i] for i in range(6))):
            if v[0] != 7:
                continue
            if p == k33 and not G[v[2]][v[3]]["markers"]:
                continue
            break
        else:
            continue
        paths = []
        for a, b in p:
            path = nx.shortest_path(
                nx.Graph(gs[j][0] + tuple((x, 7) for x in gs[j][1])).subgraph(
                    [v[a], v[b], 0, 1]
                ),
                v[a],
                v[b],
            )
            paths.append(path)
        marks = tuple(
            next(i for i, path in enumerate(paths) if k in path) for k in range(2)
        )
        assert sum(map(len, paths)) == 20
        C = tuple(zip(*flow))
        for z in range(6):
            assert all(
                sum(r[i] * (int(a == z) - int(b == z)) for i, (a, b) in enumerate(p))
                == 0
                for r in C
            )
        return p, C, marks, paths
    assert False


@cache
def real_minors(C, l1, l2, pivot):
    out = []
    for i, j in combinations([k for k in range(9) if k != pivot], 2):
        M = C[0][i] * C[1][j] - C[1][i] * C[0][j]
        if l1 == l2:
            M *= C[l1][i] * C[l2][j]
        else:
            M *= C[l1][i] * C[l2][j] + C[l2][i] * C[l1][j]
        if M:
            out.append((i, j, M))
    return tuple(out)


def direct(j, T, pivot=0):
    p, C, marks, _paths = formula(j)
    e1, e2 = marks
    m, n = T[9:]
    T = T[:9]
    M = [[sum(t * x * y for t, x, y in zip(T, row, col)) for col in C] for row in C]

    def det(m):
        return sum(
            iv.sign(p) * prod(x[j] for j, x in zip(p, m))
            for p in permutations(range(len(m)))
        )

    U = det(M)
    adj = [
        [
            (-1) ** (i + j)
            * det(
                [
                    [z for h, z in enumerate(row) if h != j]
                    for k, row in enumerate(M)
                    if k != i
                ]
            )
            for i in range(4)
        ]
        for j in range(4)
    ]

    @cache
    def W(i, j):
        return sum(C[r][i] * adj[r][s] * C[s][j] for r in range(4) for s in range(4))

    def currents(e, t):
        path = nx.shortest_path(nx.Graph(p), p[e][1], 0)
        active = set(pairwise(path))
        path = [int(edge in active) - int(edge[::-1] in active) for edge in p]
        return [
            U * path[s]
            - sum(W(s, k) * t0 * c for k, (t0, c) in enumerate(zip(T, path)))
            - t * W(s, e)
            for s in range(9)
        ]

    X = currents(e1, m)
    Y = currents(e2, n)

    @cache
    def bracket(a, b):
        if a == 9:
            return U if b == 10 else Y[b]
        if a == 10:
            return -X[b]
        return div(X[a] * Y[b] - Y[a] * X[b], U)

    @cache
    def minor(i, j):
        J = tuple(k for k in range(9) if k not in (pivot, i, j))
        cols = (9, 10) + J
        q = 0
        for pairs, coef in zip(sc.pairs, sc.coeff(C, (e1, e2) + J)):
            if not coef:
                continue
            v = prod(bracket(cols[a], cols[b]) for a, b in pairs)
            q += v * coef
        return q * iv.sign((pivot, i, j) + J)

    def val(r, s):
        w = sum(c * minor(i, j) for i, j, c in real_minors(C, r, s, pivot))
        if not w:
            return U * 0
        return w

    return U, val, M, X, Y


pairs = tuple(combinations_with_replacement(range(4), 2))


def polar(a, b):
    return [a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in pairs]


@cache
def quadratics(C):
    rows = [polar(c, c) for c in zip(*C)]
    add = [
        int((i, j) == (1, 3) if C == tuple(zip(*prflow)) else (i, j) == (0, 3))
        for i, j in pairs
    ]
    B = Mat(rows + [add]).transpose()
    assert abs(B.det()) == 32
    return B.inv()


@cache
def data(j):
    _p, C, _marks, paths = formula(j)
    es, pr, _aut = gs[j]
    allE = es + tuple((i, 7) for i in pr)
    rows = []
    for dx in range(9):
        path = paths[dx]
        for u, v in pairwise(path):
            pos = next(i for i, e in enumerate(allE) if u in e and v in e)
            sg = 1 if (u, v) == allE[pos] else -1
            ds = [int(i == dx and u >= 2) for i in range(9)] + [
                int(u == i) - int(v == i) for i in range(2)
            ]
            rows.append((pos, dx, sg, ds))
    rows = sorted(rows)
    assert [x[0] for x in rows] == list(range(11))
    jac = Mat([x[3] for x in rows])
    _, orig, flags, sigma = iv.frame(es, pr)
    Cfull = Mat([[sg * r[dx] for pos, dx, sg, ds in rows] for r in C])
    R = Cfull * orig.transpose() * (orig * orig.transpose()).inv()
    assert Cfull == R * orig and abs(R.det()) == 1
    R0 = iv.take(R, range(2), range(2))
    assert abs(R0.det()) == 1 and abs(jac.det()) == 1
    ori = sigma * int(jac.det()) * int(R0.det())
    return rows, jac, R, flags, ori


def chart(j):
    p, _C, marks, _paths = formula(j)
    first = list(marks)
    if p == k33:
        e = 6
    elif 3 in marks:
        e = 3
    elif 8 in marks:
        e = 8
    elif set(marks) & {1, 2}:
        e = next(i for i in marks if i in (1, 2))
        assert set(marks) & {6, 7}
    else:
        e = marks[0]
    first.remove(e)
    return first[0], e


def reduced(j, T, tails):
    """Returns twice the edge-square and constant coefficients, clearing halves."""
    p, C, marks, _paths = formula(j)
    pivot, e = chart(j)

    def calc(t):
        return direct(
            j,
            list(t)
            + [
                div(t[a] * int(s.numerator), int(s.denominator))
                if isinstance(s, Q)
                else t[a] * s
                for a, s in zip(marks, tails)
            ],
            pivot,
        )

    U, val, M, X, Y = calc(T)
    right = [val(*key) * T[e] for key in pairs]
    target = right.copy()
    scale = 0 * U

    def add(w, v):
        for i, y in enumerate(polar(w, v)):
            target[i] += y

    if p == prism:
        r = val(1, 3)
        if e in [3, 8]:
            a, b = (r, 0) if e == 3 else (0, r)
        else:
            t = list(T)
            t[3] = 0 * U
            g1 = calc(t)[1](1, 3) if set(marks) & {1, 2} else 0 * U
            a = div((r - g1) * T[e], T[3])
            b = div(g1 * T[e], T[8])
        add(M[0], (0, a, 0, b))
    else:
        r = val(0, 3) - val(1, 2)
        add(M[0], (r, r, 0, 0))
        scale = -r
    B = quadratics(C) * 2
    assert all(x.denominator == 1 for x in B)
    coeff = [sum(x * int(a) for x, a in zip(target, row)) for row in B.tolist()]
    assert not coeff[9]
    return U, M, X, Y, coeff[:9], scale, pivot, e, right


def restrictions(j):
    """Polynomial identities on the two prism loci, with the marks left free."""
    p, _C, marks, _paths = formula(j)
    if p != prism or 3 in marks or 8 in marks:
        return 0
    pivot, _e = chart(j)
    ctx = flint.fmpz_mpoly_ctx.get(tuple("abcdefghiuv"))
    T = list(ctx.gens()[:9])
    u, v = ctx.gens()[9:]
    T[3] = T[3] * 0
    if set(marks) & {1, 2}:
        T[8] = T[8] * 0
    U, val, *_ = direct(j, T + [u * T[marks[0]], v * T[marks[1]]], pivot)
    assert U and not val(1, 3)
    return 2 if set(marks) & {1, 2} else 1


def margin(C):
    return min(
        4 * mask.bit_count()
        - 9
        * (
            4
            - Mat(
                [[row[i] for i in range(9) if not (mask >> i & 1)] for row in C]
            ).rank()
        )
        for mask in range(1, 511)
    )


def check(j, T, tails):
    _p, C, marks, paths = formula(j)
    rows, jac, R, _flags, ori = data(j)
    if marks[0] == marks[1] and paths[marks[0]][1] == 1:
        tails = tails[::-1]
    assert marks[0] != marks[1] or (tails[0] > tails[1]) == (paths[marks[0]][1] == 0)
    t = jac * Mat([[v] for v in (T + [T[a] * s for a, s in zip(marks, tails)])])
    assert all(x > 0 and x.denominator == 1 for x in t)
    es, pr, _ = gs[j]
    sig, _areas, C0, K, V, g, cov, S, U0, Y0 = iv.geom(es, pr, [int(x) for x in t])
    U, M, X, Y, coef, scale, pivot, e, right = reduced(j, T, tails)
    coef = [Q(x, 2) for x in coef]
    scale = Q(scale, 2)
    assert U0 == U
    Y1 = []
    for i, dx, sg, ds in rows:
        stop = paths[dx].index((es + tuple((x, 7) for x in pr))[i][0 if sg > 0 else 1])
        Y1.append(
            [
                Q(sg * (w[dx] + (k in paths[dx][: stop + 1]) * U), U)
                for k, w in enumerate([X, Y])
            ]
        )
    assert Mat(Y1) == Y0
    H = cov + V * g * V.transpose() / 2
    stencil = list(iv.stencil(C0, K))
    src = sum(v * H[a, b] for (a, b), v in stencil)
    Mg = Mat(M)
    A = iv.take(Mg, range(2), range(2))
    assert A.det() == S
    B = iv.take(Mg, range(2), range(2, 4))
    cov0 = A.inv() / 2
    check = 0
    for i, r in enumerate(zip(*C)):
        v = Mat([[x] for x in r[:2]])
        check += coef[i] * (v.transpose() * cov0 * v)[0, 0]
    check += scale
    factor = Q(ori, T[e] * T[pivot] * U**4)
    assert sig * src / t[0, 0] == -factor * check, (
        j,
        "base",
        sig * src / t[0, 0],
        -factor * check,
    )
    for x, y in [(2, 3), (1, 4), (-3, 2)]:
        top = Mat([[x], [y]])
        bot = -2 * cov0 * B * top
        m = Mat(bot.tolist() + top.tolist())
        r = R.transpose() * m
        G = V * g * iv.take(r, range(2, 4), [0])
        z = sum(v * G[a, 0] * G[b, 0] for (a, b), v in stencil)
        v = sum(
            coef[i] * sum(m[k, 0] * col[k] for k in range(4)) ** 2
            for i, col in enumerate(zip(*C))
        )
        assert sig * z / t[0, 0] == factor * v, (
            j,
            "mean",
            sig * z / t[0, 0],
            factor * v,
        )

    # Check every static pair in its own two external flow coordinates.
    ext = iv.take(Mg, range(2, 4), range(2, 4)) - B.transpose() * A.inv() * B
    pendants = [(sg, dx) for pos, dx, sg, ds in rows[8:]]
    assert all((z * U).denominator == 1 for row in Y1[8:] for z in row)
    currents = [[int(z * U) for z in row] for row in Y1[8:]]
    weights = []
    for i in range(3):
        mid = (i + 1) % 3
        last = (i + 2) % 3
        flows = [currents[x] for x in [i, mid, last]]
        a, b, c = [iv.area(flows[t], flows[(t + 1) % 3]) for t in range(3)]
        q = 2 * a * b - (a + b) * c
        assert (q, 6) == iv.value(flows, 0)
        weights.append(div(q, U**2))
        P = Mat(
            [
                [sg * C[x][dx] for x in (2, 3)]
                for sg, dx in (pendants[i], pendants[last])
            ]
        )
        assert abs(P.det()) == 1
        H = P.inv().transpose() * ext * P.inv()
        lam, mu, nu = H[0, 0], H[0, 1], H[1, 1]
        assert H.det() == Q(U, S) and mu > 0
        mean = Mat((-(A.inv() * B)).tolist() + [[1, 0], [0, 1]]) * P.inv()

        def moment(x, y, mu=mu, lam=lam, nu=nu):
            return (
                mu * x[0, 0] * y[0, 0] / lam
                - x[0, 0] * y[0, 1]
                - x[0, 1] * y[0, 0]
                + mu * x[0, 1] * y[0, 1] / nu
            )

        def row(k, mean=mean):
            return iv.take(mean, [k], range(2))

        static = sum(w * moment(row(k), row(l)) for w, (k, l) in zip(right, pairs))
        deriv = 0
        for coeff, col in zip(coef, zip(*C)):
            x, y = (Mat([list(col)]) * mean).tolist()[0]
            ddet = nu * x * x + lam * y * y - 2 * mu * x * y
            deriv += coeff * (mu * ddet - 2 * H.det() * x * y) / (H.det() + mu * mu)
        assert static == deriv
    assert not sum(weights)
    return ori, pivot, e


def main():
    assert len(ids) == 35 and sum(formula(j)[0] == prism for j in ids) == 26
    for flow, minimum in [(prflow, 3), (kflow, 4)]:
        assert margin(tuple(zip(*flow))) == minimum
    print("510 projective subsets per core, minimum regulator weights 3 and 4")
    print("graph core marks orientation pivot other restriction")
    cases = [
        ([5 * t for t in (2, 3, 5, 7, 11, 13, 17, 19, 23)], [Q(4, 5), Q(1, 5)]),
        ([7 * t for t in (17, 23, 2, 7, 19, 5, 3, 13, 11)], [Q(5, 7), Q(3, 7)]),
        ([11 * t for t in (23, 13, 17, 11, 19, 3, 2, 5, 7)], [Q(7, 11), Q(1, 11)]),
    ]
    for j in ids:
        p, _C, marks, _paths = formula(j)
        restriction = restrictions(j)
        checks = [check(j, T, tails) for T, tails in cases]
        assert len(set(checks)) == 1
        print(j, "prism" if p == prism else "K33", *marks, *checks[0], restriction)
    print("26 prisms, 9 bipartite cores, 105 conditional polynomials, 315 static pairs")


if __name__ == "__main__":
    main()
