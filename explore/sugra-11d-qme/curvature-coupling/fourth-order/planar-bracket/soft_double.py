"""Integrate every remaining cubic soft placement on a core with a hard pair.

The optional first argument specifies the repository root.
"""

import sys
from collections import defaultdict
from contextlib import contextmanager
from fractions import Fraction as F
from functools import cache
from itertools import combinations, pairwise, permutations, product
from math import lcm, prod
from pathlib import Path

import networkx as nx
from flint import fmpq, fmpq_poly, fmpz_mat, fmpz_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from soft_core import Graph, Soft, exact, graphs, multiply, period, sign
from soft_pairs import (
    CTX,
    align,
    angles,
    angular_ring,
    compute,
    ctx,
    div,
    gaussian,
    q0,
    shift,
    split,
)
from soft_pairs import J as star
from soft_sites import aut, census

# Three-input class, single hard edge and paired hard edge.
marked = {16: (1, 3), 18: (1, 4), 29: (0, 1), 30: (0, 5)}
shuffle = {16: 1, 18: 1, 29: -1, 30: -1}
gs = {
    16: {0: 1, 2: 1, 4: 1, 5: 1, 6: 1, 7: 1, 8: 1},
    18: {0: 2, 2: 2, 3: 2, 7: 1},
    29: {3: 2, 5: 2, 6: 2},
    30: {1: 2, 2: 2, 6: 2, 8: 1},
}


def template(i):
    e, f = marked[i]
    chains = [[p[0], p[-1]] for p in graphs[32 if i < 29 else 42]["chains"]]
    chains[e][1:1] = [6, 7]
    chains[f][1:1] = [8, 9]
    return chains


def edges(i):
    e, f = marked[i]
    A, B, C = (
        [(0, 3, 4), (1, 5, 7), (2, 6, 8)]
        if i >= 29
        else [(1, 2, 5), (4, 3, 8), (0, 6, 7)]
    )
    assert e == A[0] and f in B
    order = [j for j in B if j != f] + list(A[1:]) + list(C)
    return e, f, A, B, C, order


# Noncrossing bracket basis of the six-column tensor determinant.
pairs = [
    ((0, 1), (2, 3), (4, 5)),
    ((0, 1), (2, 5), (3, 4)),
    ((0, 3), (1, 2), (4, 5)),
    ((0, 5), (1, 2), (3, 4)),
    ((0, 5), (1, 4), (2, 3)),
]


@cache
def points():
    J = list(combinations(range(6), 3))

    def mat(pick):
        return [prod(int(i in pick) - int(j in pick) for i, j in row) for row in pairs]

    tests = []
    for col in J:
        if fmpz_mat([mat(s) for s in tests + [col]]).rank() > len(tests):
            tests.append(col)
    power = fmpz_mat([mat(s) for s in tests])
    assert abs(power.det()) == 1
    rows = [[int(x) for x in row] for row in power.inv().tolist()]
    return tests, rows


@cache
def coeff(C, f, cols):
    def minor(pick):
        return int(
            fmpz_mat([[r[j] for j in [f] + [cols[u] for u in pick]] for r in C]).det()
        )

    def elem(J):
        K = tuple(i for i in range(6) if i not in J)
        return sign(J + K) * minor(J) * minor(K)

    tests, rows = points()
    values = [elem(J) for J in tests]
    w = tuple(sum(x * y for x, y in zip(row, values)) for row in rows)
    for J in combinations(range(6), 3):
        assert elem(J) == sum(
            t * prod(int(i in J) - int(j in J) for i, j in row)
            for row, t in zip(pairs, w)
        )
    return w


def route(E, i, j):
    path = set(pairwise(nx.shortest_path(nx.Graph(E), E[i][1], E[j][1])))
    return [int(v in path) - int(v[::-1] in path) for v in E]


def core(i, T, b):
    chains = template(i)
    e, f = [j for j, c in enumerate(chains) if len(c) == 4]
    E = [(x[0], x[-1]) for x in chains]
    C = tuple(tuple(row) for row in Graph(6, E).cycle_matrix())
    M = [[sum(t * x * y for t, x, y in zip(T, row, s)) for s in C] for row in C]

    def det(m):
        return sum(
            sign(p) * prod(x[j] for j, x in zip(p, m))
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

    def path(i, j):
        flow = route(E, i, j)
        return [
            U * y - sum(W(k, h) * T[h] * z for h, z in enumerate(flow))
            for k, y in enumerate(flow)
        ]

    B = [T[f] * W(k, f) for k in range(9)]
    D = [T[e] * W(k, e) for k in range(9)]
    start = path(e, f)
    A = [v - d * b for v, d in zip(start, D)]

    def minor(J):
        return int(fmpz_mat([[r[j] for j in J] for r in C]).det())

    terms = []
    for pick in combinations([x for x in range(9) if x != f], 4):
        H = tuple(x for x in range(9) if x != f and x not in pick)
        m = minor(pick)
        if not m:
            continue
        i1, i2, i3, i4 = pick
        pf = (
            sign((f,) + pick + H)
            * m
            * (W(i1, i2) * W(i3, i4) + W(i1, i3) * W(i2, i4) + W(i1, i4) * W(i2, i3))
        )
        if pf:
            terms.append((pf, H))

    def piece(g, twice_a=1):
        # L contains twice the linear perturbation of the scaled current.
        mid = [2 * v - twice_a * T[g] * W(j, g) for j, v in enumerate(path(g, e))]
        L = [v + 2 * b * d for v, d in zip(mid, D)]

        @cache
        def factors(h, k, v=None):
            def flag(j):
                head = int(E[j][1] == v)
                return (
                    A[j] + head * U * (int(j == e) - int(j == f)),
                    B[j],
                    L[j] + 2 * head * U * (int(j == g) - int(j == e)),
                )

            sg = (1 if E[h][1] == v else -1) * (1 if E[k][1] == v else -1)
            p, q, r = flag(h)
            a, c, d = flag(k)
            return (
                sg * div(q * a - p * c, U),
                sg * div(p * d - r * a, U),
                sg * div(q * d - r * c, U),
            )

        Z = [
            factors(*[k for k, xy in enumerate(E) if v in xy][:2], v) for v in range(6)
        ]
        roots = [0] * 5
        for pf, H in terms:
            weights = coeff(C, f, (g, e) + H)
            if not any(weights):
                continue
            for n, ((_, slot), (j, k), (left, m)) in zip(weights, pairs):
                if not n:
                    continue
                if slot == 1:
                    p, q = -U, 0
                else:
                    s = H[slot - 2]
                    p, q = -A[s], -B[s]

                def factor(j, k, H=H):
                    t = H[k - 2]
                    if j == 1:
                        return -B[t], 2 * A[t] + L[t], 2 * B[t]
                    return factors(H[j - 2], t)

                y0, y1, y2 = factor(j, k)
                z0, z1, z2 = factor(left, m)
                h0 = y0 * z0
                h1 = y0 * z1 + y1 * z0
                h2 = y0 * z2 + y2 * z0
                for t, h in enumerate(
                    (p * h0, q * h0, p * h1, p * h2 + q * h1, q * h2)
                ):
                    roots[t] += n * pf * h
        roots = [div(h, U**2 * T[f]) for h in roots]
        return (
            roots,
            Z,
            (
                start[g],
                D[g],
                B[g],
                start[e],
                D[e],
                B[e],
                start[f],
                D[f],
                B[f],
                U,
                mid[e],
                mid[f],
            ),
        )

    return piece


@contextmanager
def temp(i, g, t):
    chains = [[x for x in c if x != 6] for c in template(i)]
    chains[g].insert(1, 6)
    graphs.append({"chains": chains})
    try:
        yield Soft(len(graphs) - 1, t)
    finally:
        graphs.pop()


def stuff(pred, g):
    (p, s, r, t, u), Z, V = pred(g)
    assert not s and not u
    for z, x, y in Z:
        p, r, t = p * z, r * z + p * x, t * z + p * y
    return (p, r, t), V


ring = fmpz_mpoly_ctx.get(
    (
        "Ag",
        "Dg",
        "Bg",
        "Ae",
        "De",
        "Be",
        "Af",
        "Df",
        "Bf",
        "U",
        "Le",
        "Lf",
        "b",
        "c",
        "d",
    )
)


@cache
def terms():
    Ag, Dg, Bg, Ae, _De, Be, Af, Df, Bf, U, Le, Lf, b, c, d = ring.gens()
    y = c - d
    a0 = a1 = a2 = 0
    for q, r in q0:
        chi = d * r + y * q
        S = -r * (Ag - b * Dg) - chi * Bg
        Z = [-y * Be, -Af + b * Df - d * Bf, Af - b * Df + c * Bf - U]
        dz = [
            r * (2 * Ae + Le) + 2 * chi * Be,
            -q * (Lf + 2 * b * Df),
            (q - r) * (Lf + 2 * b * Df),
        ]
        M = prod(Z)
        dM = sum(w * prod(Z[:j] + Z[j + 1 :]) for j, w in enumerate(dz))
        a0 += r * S * y**8 * (dM + 8 * (2 * q - r) * M)
        a1 += r * S * y**7 * r * M
        a2 += r * S * y**7 * chi * M
    return a0, a1, a2


@cache
def basis():
    vals = defaultdict(F)
    for w, h in enumerate(terms()):
        for raw, x in h.terms():
            *key, i, j, k = map(int, raw)
            for m in range(9):
                vals[tuple(key), 9 * w + m] += F(
                    int(x), (i + m + 1) * (k + 1) * (j + k + 2)
                )
    den = lcm(*(v.denominator for v in vals.values()))
    keys = sorted({k for (k, w), v in vals.items() if v})
    return {k: [int(vals[k, j] * den) for j in range(27)] for k in keys}, den


def offdata(i, g, pred):
    _e, f, _A, _B, _C, order = edges(i)
    (P, R, H), V = stuff(pred, g)
    Tf = ctx.gens()[f]

    def reorder(p):
        return p.compose(
            *(
                CTX.gens()[order.index(h)] if h in order else CTX.constant(1)
                for h in range(10)
            )
        )

    def separate(p):
        p0 = p.subs({f: 0})
        p1 = div(p - p0, Tf)
        assert p1.subs({f: 0}) == p1 and p0 + p1 * Tf == p
        return reorder(p0), reorder(p1)

    vv = []
    for p in V:
        vv.extend(separate(p))

    def decompose(p, j=8):
        pieces = split(div(p, Tf**j), 9)
        assert len(pieces) <= 9
        return pieces + [ctx.constant(0)] * (9 - len(pieces))

    pp = decompose(P)
    tt = decompose(H)
    assert all(x == x.subs({f: 0}) for x in pp + tt)
    rr = [separate(p) for p in decompose(R, 7)]
    vals = (
        [reorder(p) for p in pp]
        + [p for p, q in rr]
        + [reorder(t) for t in tt]
        + [q for p, q in rr]
    )
    weight, d = basis()
    records = defaultdict(lambda: [0] * 36)
    for key, w in weight.items():
        choices = []
        for k, v in enumerate(key):
            for _ in range(v):
                choices.append([j for j in [2 * k, 2 * k + 1] if vv[j]])
        for selection in product(*choices):
            off = sum(j % 2 for j in selection)
            row = tuple(sorted(selection, key=lambda j: (len(vv[j]), j)))
            for slot, ww, sz in [
                (8, w[:9], 0),
                (7, w[9:18], 9),
                (8, w[18:], 18),
                (8, w[9:18], 27),
            ]:
                r = records[slot + off, row]
                for j, x in enumerate(ww):
                    r[j + sz] += x
    assert {h for (h, k), v in records.items() if any(v)} <= set(range(8, 13))
    return vals, vv, records, d


def plan(i):
    T = ctx.gens()
    pred = core(i, T[:9], T[9])
    return {g: offdata(i, g, pred) for g in gs[i]}


def combi(i, src, j):
    _e, _f, _A, _B, _C, order = edges(i)
    z = CTX.constant(0)
    for g, reps in gs[i].items():
        part = compute(src[g], j) * CTX.gens()[order.index(g)] * reps
        z.iadd(part)
    assert max(z.degrees()) <= 10 and z.total_degree() + j <= 50
    return z


def angular(s, z, position=1):
    rows = {}
    for raw, c in z.terms():
        i, j, k, h0, x, y, w = map(int, raw)
        a = 52 - s - i - j - k - h0 - x - y - w
        A = (a, k + 1, h0 + 1)
        B = (i + 1, s + 3, j + 1) if position else (s + 3, i + 1, j + 1)
        C = (x + 1, y + 1, w + 1)
        u, v, h = sum(A), sum(B), sum(C)
        assert 2 <= a <= 15 and max(u, v, h) < 31
        low = min(u, v, h)
        if low <= 15:
            p, q, r = a + B[0] + x + 1, k + B[1] + y + 2, h0 + j + w + 3
            if min(p, q, r) > low:
                A, B, C = (
                    (a, B[0], x + 1),
                    (k + 1, B[1], y + 1),
                    (h0 + 1, j + 1, w + 1),
                )
                u, v, h = p, q, r
                assert max(p, q, r) < 31
                low = min(p, q, r)
        if low <= 15:
            if u == low:
                A, B = B, A
            if h == low:
                B, C = C, B
        if B[0] > B[1]:
            A, B, C = [(b, a, c) for a, b, c in (A, B, C)]
        if B[1] > B[2]:
            A, B, C = [(a, c, b) for a, b, c in (A, B, C)]
        if B[0] > B[1]:
            A, B, C = [(b, a, c) for a, b, c in (A, B, C)]
        if A > C:
            A, C = C, A
        if B not in rows:
            rows[B] = {}
        m = rows[B]
        if A not in m:
            m[A] = {}
        m[A][C] = m[A].get(C, 0) + int(c)
    del z
    keys = {a for row in rows.values() for a in row}
    keys.update(c for row in rows.values() for cells in row.values() for c in cells)
    den = lcm(*(star(k)[1] for k in keys))
    outerden = lcm(*(star(k)[1] for k in rows))

    def scalestar(k):
        v, d, _ = star(k)
        return v * (den // d)

    linear = {k: scalestar(k) for k in keys}
    parts = []
    for B, row in rows.items():
        x, d, bs = star(B)
        mix = angular_ring.constant(0)
        for A, cells in row.items():
            z = angular_ring.constant(0)
            for C, w in cells.items():
                z.iadd(linear[C] * w)
            if not z:
                continue
            assert all(
                h + j + k < 3 * shift + 31
                for h, j, k in zip(bs, star(A)[2], z.degrees())
            )
            mix.iadd(linear[A] * z)
        x = x * mix * (outerden // d)
        while parts and len(parts[-1]) <= len(x):
            x += parts.pop()
        if x:
            parts.append(x)
    total = sum(parts)
    return angles(
        {
            tuple(3 * shift - int(j) for j in k): fmpq(v, den * den * outerden)
            for k, v in total.terms()
        }
    )


def testoff(i, g):
    e, f, *_ = edges(i)
    a, b, c, d = F(3, 7), F(2, 5), F(7, 9), F(2, 9)
    T = list(map(F, [3, 4, 7, 12, 9, 13, 16, 19, 25]))
    T[e] = F(10)
    T[f] = F(18)
    T[g] = F(14)
    t = []
    for j, h in enumerate(T):
        x = [1] + ({e: [b], f: [c, d], g: [a]}.get(j, [])) + [0]
        t.extend(h * (p - q) for p, q in pairwise(x))
    assert all(w.denominator == 1 for w in t)
    (gr, gc, h1, h2, h3), Z, (Ag, Dg, Bg, Ae, _De, Be, Af, Df, Bf, U, Le, Lf) = core(
        i, T, b
    )(g, 2 * a)
    with temp(i, g, list(map(int, t))) as obj:
        assert obj.U == U
        assert obj.shuffle == shuffle[i]
        for q, r in q0:

            def factors(tau, q=q, r=r):
                p = [(tau * q, tau * r), (1 - tau * q, -tau * r), (0, 1), (-1, -1)]
                return obj.factors(obj.flow(p))

            (_b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = map(
                factors, (0, 1, -1, 2, -2)
            )
            y = c - d
            chi = d * r + y * q
            g1 = exact(8 * (b1 - bm) - b2 + bn, 12)
            g2 = exact(16 * (b1 + bm) - b2 - bn, 24)
            v1 = y * y * (r * gr + chi * gc)
            v2 = y * (r * r * h1 + r * chi * h2 + chi * chi * h3) / 2
            assert g1 == -v1 and g2 == -v2 and (g1 or g2)
            ny = [y * z[0] for z in Z] + [
                0,
                -y * Be,
                -Af + b * Df - d * Bf,
                Af - b * Df + c * Bf - U,
            ]
            ly = [(r * z[1] + chi * z[2]) / 2 for z in Z] + [
                -r * (Ag - b * Dg) - chi * Bg,
                r * (Ae + Le / 2) + chi * Be,
                -q * (Lf / 2 + b * Df),
                (q - r) * (Lf / 2 + b * Df),
            ]
            assert z0 == ny and [m - n for m, n in zip(z1, z0)] == ly, (
                [m - n for m, n in zip(z1, z0)],
                ly,
            )

        # Physical hard assignments, with the shift on the last momentum.
        lhs = 0
        for perm in permutations(range(4)):
            if perm[0]:
                continue
            vals = []
            for tau in [0, 1, -1, 2, -2]:
                p = [(-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1)]
                vals.append(obj.factors(obj.flow([p[j] for j in perm])))
            (_b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = vals
            pol = [
                0,
                exact(8 * (b1 - bm) - b2 + bn, 12),
                exact(16 * (b1 + bm) - b2 - bn, 24),
                0,
            ]
            for n, v in enumerate(z0):
                pol = multiply(pol, [v, z1[n] - v], 3)
            lhs += sign(perm) * pol[3]
        (p, r, t), V = stuff(lambda _: core(i, T, b)(g, 2 * a), g)

        def ev(poly, point):
            return sum(
                int(x) * prod(z ** int(h) for h, z in zip(key, point))
                for key, x in poly.terms()
            )

        inner = [ev(poly, [*V, b, c, d]) for poly in terms()]
        assert lhs == -sum(x * y for x, y in zip(inner, (p, r, t)))


def reference(i, g, T):
    # Interpolate in the remaining single mark with all lengths fixed.
    rows = []
    for x in range(9):
        values, V = stuff(core(i, list(map(F, T)), F(x)), g)
        assert all(w.denominator == 1 for w in values)
        rows.append(tuple(map(int, values)))
    polys = []
    b = ring.gens()[12]
    for values in zip(*rows):
        poly = fmpq_poly([])
        for x, v in enumerate(values):
            term = fmpq_poly([v])
            for y in range(9):
                if x != y:
                    term = term * fmpq_poly([-y, 1]) / (x - y)
            poly += term
        assert all(w.denominator == 1 for w in poly.coeffs())
        polys.append(
            sum((int(w) * b**j for j, w in enumerate(poly.coeffs())), ring.constant(0))
        )
    assert all(w.denominator == 1 for w in V)
    point = {j: int(w) for j, w in enumerate(V)}
    poly = sum(h.subs(point) * p for h, p in zip(terms(), polys))
    total = F()
    for raw, w in poly.terms():
        j, k, h = map(int, raw[-3:])
        total += F(int(w), (j + 1) * (h + 1) * (k + h + 2))
    return total


def check_slots(i, original, old):
    e, f, *_ = edges(i)
    chains = [[x for x in c if x != 6] for c in template(i)]

    def graph(cs):
        return nx.MultiGraph([edge for p in cs for edge in pairwise(p)])

    G = graph(chains)
    assert nx.is_isomorphic(G, old[i][0])
    divisor = aut(G)
    assert divisor == sum(
        1 for _ in nx.isomorphism.MultiGraphMatcher(G, G).isomorphisms_iter()
    )
    slots = set()
    for k, n in gs[i].items():
        orbit = {
            next(j for j, d in enumerate(chains) if set(d) == {m[x] for x in chains[k]})
            for m in nx.isomorphism.MultiGraphMatcher(G, G).isomorphisms_iter()
        }
        assert len(orbit) == n and orbit.isdisjoint(slots)
        slots.update(orbit)
    assert slots == set(range(9)) - {e, f} - ({2} if i == 29 else set())
    rows = set()
    for k, n in gs[i].items():
        cs = [p[:] for p in chains]
        cs[k].insert(1, 6)
        graph4 = graph(cs)
        images = {
            (j, m[6])
            for j, g in enumerate(original)
            for m in nx.isomorphism.MultiGraphMatcher(graph4, g).isomorphisms_iter()
        }
        assert images and images.isdisjoint(rows)
        assert sum(F(1, graphs[j]["aut"]) for j, v in images) == F(n, divisor)
        rows.update(images)
    if i == 29:
        # The remaining two placements both have identically zero bare jets.
        T = ctx.gens()
        assert not any(core(i, T[:9], T[9])(2)[0])
        graphs.append({"chains": template(i)})
        try:
            assert not any(align(len(graphs) - 1, T[:9], T[9])[3])
        finally:
            graphs.pop()
    assert rows == {(j, v) for j, v in old[i][2] if j not in (32, 35, 42)}
    for k in sorted(slots):
        testoff(i, k)
    print(
        "class",
        i,
        "slots",
        len(rows),
        "bare and area controls",
        3 * len(slots),
        "alternating controls",
        len(slots),
    )
    return divisor


def scalar(i):
    _e, f, A, B, C, order = edges(i)
    alpha = [0] * 9
    for js, vs in zip([A, B, C], [(6, 8, 8), (4, 11, 4), (6, 7, 8)]):
        for j, v in zip(js, vs):
            alpha[j] = v
    if f == B[0]:
        alpha[B[0]], alpha[B[1]] = alpha[B[1]], alpha[B[0]]
    unit = CTX.from_dict({tuple(alpha[j] - 1 for j in order): 1})
    p = angular(8, unit, position=B.index(f))
    for x, y in zip(p, period(42, tuple(alpha))):
        assert x == fmpq(y.numerator, y.denominator)
    print("bipartite scalar control", i, *alpha)


def run(i, divisor):
    e, f, _A, B, _C, order = edges(i)
    T = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    T[e] = 1
    target = sum(n * T[g] * reference(i, g, T) for g, n in gs[i].items())
    src = plan(i)
    total = [fmpq(), fmpq()]
    control = count = 0
    for j in range(8, 13):
        z = combi(i, src, j)
        control += int(z(*(T[k] for k in order))) * T[f] ** j
        count += len(z)
        v = (
            angular(j, z, position=B.index(f))
            if i >= 29
            else gaussian(32 if i == 16 else 35, j, z, minimum=2)
        )
        d = -shuffle[i] * 4 * divisor * basis()[1]
        total = [x + y / d for x, y in zip(total, v)]
        print("bin", i, j, len(z), flush=True)
        del z
    assert F(control, basis()[1]) == target
    print("off-edge", i, "aut", divisor, "monomials", count, *total, flush=True)
    return total, count


if __name__ == "__main__":
    assert __debug__
    keys, d = basis()
    assert len(keys) == 89 and d == 9989179200 and all(sum(k) == 4 for k in keys)
    print("quartic weights", len(keys), "denominator", d)
    old = census()
    original = [
        nx.MultiGraph([edge for p in row["chains"] for edge in pairwise(p)])
        for row in graphs
    ]
    auts = {i: check_slots(i, original, old) for i in gs}
    for i in (29, 30):
        scalar(i)
    totals = [fmpq(), fmpq()]
    count = 0
    for i in gs:
        row, n = run(i, auts[i])
        totals = [x + y for x, y in zip(totals, row)]
        count += n
    print("monomials", count)
    print("off-edge subtotal", *totals)
    totals[0] -= fmpq(
        500691143686710905386094584832241527, 240923841793447015754237962904428800000000
    )
    totals[1] += fmpq(
        3280815189568971262400403768317, 15580866532584163996099871244288000000
    )
    print("24 classes", *totals)
