"""Chart of soft_distinct.py for the nine classes with two hard marks on one edge.

The single mark (1,0) lies on edge e at distance X0 from its head, the marks
(0,1) and (-1,-1) on edge f at distances X1 > X2 from its head. Lengths enter
the starting currents and the bare density through T_f y_f + X1 P1 + X2 P2,
independently of the order on f. Only the incoming area at the head-side mark
sees the order. Import after soft_distinct, which fixes the repository root.
"""

import subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import pairwise
from math import lcm, prod
from unittest.mock import patch

import networkx as nx
from flint import fmpz_mat

import soft_core
import soft_distinct as sd
from soft_common import geo
from soft_core import area, exact, graphs
from soft_pairs import div, q0
from soft_sites import aut, census, flags, reduced

hard = [(1, 0), (0, 1), (-1, -1)]
PAIRS = (11, 14, 16, 17, 18, 25, 26, 29, 30)
marks = {}
groups = {}
binary = None


def core(i):
    return graphs[32 if i < 28 else 42]["chains"]


def chains_for(E, e, f):
    return [
        [x, 6, y] if k == e else [x, 7, 8, y] if k == f else [x, y]
        for k, (x, y) in enumerate(E)
    ]


def class_edges(i):
    e, f, _ = marks[i]
    E = [(p[0], p[-1]) for p in core(i)]
    return [q for c in chains_for(E, e, f) for q in pairwise(c)]


def find():
    old = census()
    for i in PAIRS:
        E = [(p[0], p[-1]) for p in core(i)]
        hit = None
        for e in range(9):
            for f in range(9):
                if e == f or hit:
                    continue
                H = [q for c in chains_for(E, e, f) for q in pairwise(c)]
                if nx.is_isomorphic(nx.MultiGraph(H), old[i][0]):
                    hit = (e, f, f)
        assert hit
        marks[i] = hit
        groups[i] = [((0, 1, 2), [0, 1, 2]), ((3, 4, 5), [3, 4, 5]), ((6, 7, 8), [6, 7, 8])]


find()


def chart(i, T, X):
    e, f, _ = marks[i]
    E, C, U, W, terms = geo(32 if i < 28 else 42, T)
    Ptot = {e: hard[0], f: (hard[1][0] + hard[2][0], hard[1][1] + hard[2][1])}
    chains = chains_for(E, e, f)
    flag = flags([edge for chain in chains for edge in pairwise(chain)])[1]

    def route(s, t):
        path = set(pairwise(nx.shortest_path(nx.Graph(E), E[s][1], E[t][1])))
        return [int(v in path) - int(v[::-1] in path) for v in E]

    def flow(s, t):
        p = route(s, t)
        return [
            U * y - sum(W(k, j) * T[j] * z for j, z in enumerate(p))
            for k, y in enumerate(p)
        ]

    A0 = flow(e, f)
    A = [A0[k] - W(k, e) * X[0] + W(k, f) * X[2] for k in range(9)]
    B = [-W(k, f) * X[1] + W(k, f) * X[2] for k in range(9)]

    def flagpair(v):
        a, b = [h for h, t in enumerate(E) if v in t][:2]

        def curr(k):
            sg = 1 if E[k][1] == v else -1
            x, y = Ptot.get(k, (0, 0)) if sg == 1 else (0, 0)
            return sg * (A[k] + x * U), sg * (B[k] + y * U)

        return a, b, curr(a), curr(b)

    Z = [div(area(x, y), U) for v in range(6) for _a, _b, x, y in [flagpair(v)]]
    Z.append(area(hard[0], (A[e], B[e])))
    Z.append(area(hard[1], (A[f], B[f])))
    Z.append(area(hard[2], (A[f] + hard[1][0] * U, B[f] + hard[1][1] * U)))
    return E, C, U, W, terms, Ptot, flag, flow, A, B, flagpair, Z


def setup(i):
    V = sd.ring.gens()
    return chart(i, V[:9], V[9:])


# ------------------------------------------------------------------ jets


def lattice(slots):
    """Unisolvent points and monomials of total degree at most two."""
    if slots == 0:
        pts = [(t,) for t in (1, 2, 3)]
        basis = [(d,) for d in range(3)]
    elif slots == 1:
        pts = [(t, x) for t in (1, 2, 3) for x in range(t)]
        basis = [(d - j, j) for d in range(3) for j in range(d + 1)]
    else:
        idx = [(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c <= 2]
        pts = [(1 + a + b + c, b + c, c) for a, b, c in idx]
        basis = idx
    mat = fmpz_mat([[prod(p ** k for p, k in zip(pt, mono)) for mono in basis] for pt in pts])
    inv = mat.inv()
    den = lcm(*(int(z.denominator) for row in inv.tolist() for z in row))
    rows = [[int(z * den) for z in row] for row in inv.tolist()]
    return pts, basis, rows, den


def grid(i):
    e, f, _ = marks[i]
    anchor = max(j for j in range(9) if j not in (e, f))
    nodes = []
    for k in range(9):
        if k == anchor:
            continue
        slots = [0] if k == e else [1, 2] if k == f else []
        pts, basis, rows, den = lattice(len(slots))
        nodes.append((k, slots, pts, basis, rows, den))
    return anchor, nodes


def source(i):
    m = marks[i]
    E, C = geo(32 if i < 28 else 42, sd.ring.gens()[:9])[:2]

    def route(s, t):
        path = set(pairwise(nx.shortest_path(nx.Graph(E), E[s][1], E[t][1])))
        return [int(v in path) - int(v[::-1] in path) for v in E]

    data = []

    def put(row):
        data.append(" ".join(str(int(x)) for x in row))

    for row in C:
        put(row)
    put(m)
    for g in range(9):
        put(route(g, m[0]))
    for qr in q0:
        put(qr)
    _, nodes = grid(i)
    for k, slots, pts, _basis, rows, den in nodes:
        put([k, len(slots), *(slots + [0, 0])[:2], len(pts), den])
        for pt in pts:
            put(pt)
        for row in rows:
            put(row)
    return "\n".join(data) + "\n" + terms_block(i)


def terms_block(i):
    """The Pfaffian term table of soft_distinct.source, for these marks."""
    with patch.dict(sd.marks, {i: marks[i]}), patch.object(sd, "grid", lambda i: (None, [])), \
            patch.object(sd, "setup", lambda i: (geo(32 if i < 28 else 42, sd.ring.gens()[:9])[:2])):
        text = sd.source(i)
    lines = text.splitlines()
    # C (4 rows), marks, 9 routes, 3 velocities, no nodes, then the term table.
    return "\n".join(lines[4 + 1 + 9 + 3 :]) + "\n"


@cache
def get(i):
    raw = subprocess.check_output([str(binary), "jets"], input=source(i), text=True)
    anchor, nodes = grid(i)
    size = prod(len(n[2]) for n in nodes)
    rows = [{} for _ in range(81)]
    for line in raw.splitlines():
        w, *v = map(int, line.split())
        assert 0 <= w < size and len(v) == 81
        k = [0] * 12
        for edge, slots, pts, basis, _rows, _den in nodes:
            w, j = divmod(w, len(pts))
            mono = basis[j]
            k[edge] = mono[0]
            for s, x in zip(slots, mono[1:]):
                k[9 + s] = x
        k[anchor] = 9 - sum(k)
        assert 0 <= k[anchor] <= 2, k
        key = tuple(k)
        for t, q in enumerate(v):
            if q:
                rows[t][key] = q
    out = [sd.ring.from_dict(v) for v in rows]
    f = marks[i][1]
    assert not any(out[9 * f : 9 * f + 9])
    return out


# --------------------------------------------------------------- obtain


def obtain(i, T, X, rows):
    """Twice the absolute soft-position integral, after extraction of tau."""
    e, f, _ = marks[i]
    E, _C, U, W, _terms, P, flag, flow, A, B, fp, Z = chart(i, T, X)
    col = 0
    Fv = [0] * 9
    for g in range(9):
        if g == f:
            continue
        base = flow(g, e)
        R = [base[j] + X[0] * W(j, e) for j in range(9)]
        R1 = [R[j] - T[g] * W(j, g) for j in range(9)]
        Xg = X[0] if g == e else 0
        for k, Q in enumerate(q0):
            bare, p0, p1 = rows[9 * g + 3 * k : 9 * g + 3 * k + 3]
            S = area(Q, (A[g], B[g]))
            extra = area(Q, hard[0]) if g == e else 0

            def average(x, y, g=g, S=S, extra=extra, Xg=Xg):
                out = T[g] * S * (x + y)
                if extra:
                    out += U * extra * (2 * Xg * x + Xg**2 * div(y - x, T[g]))
                return out

            col += average(p0, p1)

            def derivatives(R, g=g, Q=Q):
                zs = []
                for v in range(6):
                    a, b, x, y = fp(v)

                    def corr(j, v=v):
                        z = int(E[j][1] == v)
                        return (2 * z - 1) * (R[j] + z * U * (int(j == g) - int(j == e)))

                    zs.append(div(corr(a) * area(Q, y) - corr(b) * area(Q, x), U))
                zs.append(area(hard[0], Q) * R[e] - area(Q, (A[e], B[e])))
                zs.append(area(hard[1], Q) * R[f])
                zs.append(area(hard[2], Q) * R[f])
                return zs

            for j, (x, y) in enumerate(zip(derivatives(R), derivatives(R1))):
                z = average(x, y)
                if g == e and j == 6:
                    z -= 2 * (T[g] - Xg) * S * U * extra
                Fv[j] += bare * z
    return flag, Z, col, Fv


# -------------------------------------------------------------- controls


def segments(i, T, X):
    e, f, _ = marks[i]
    t = []
    for k, h in enumerate(T):
        if k == e:
            t.extend([h - X[0], X[0]])
        elif k == f:
            t.extend([h - X[1], X[1] - X[2], X[2]])
        else:
            t.append(h)
    assert all(int(x) == x and x > 0 for x in t)
    return [int(x) for x in t]


def physical(i, rows, T, X, marked=False):
    r = [F(int(p(*map(int, T + X)))) for p in rows]
    flag, Z, col, Fv = obtain(i, T, X, r)
    mark = sum(z * z for z in Z) if marked else 1
    out = []
    for k, y in enumerate(Fv):
        extra = 2 * Z[k] ** 2 if marked else 0
        out.append(-flag * y * (mark + extra) * prod(Z[:k] + Z[k + 1 :]))
    return out + [-flag * col * mark * prod(Z)]


def compare(i):
    rows = get(i)
    e, f, _ = marks[i]
    T0 = [F(j) for j in [2, 5, 7, 11, 13, 17, 19, 23, 29]]
    T0[e] += 8
    T0[f] += 16
    X0 = [F(3), F(9), F(4)]
    t = segments(i, T0, X0)
    J = class_edges(i)
    unmarked, marked = reduced(J, t)[:2]
    a = physical(i, rows, T0, X0)
    b = physical(i, rows, T0, X0, True)
    assert sum(a) == unmarked and sum(b) == marked and marked and unmarked, (
        i, sum(a), unmarked, sum(b), marked)
    return unmarked, marked


def direct_controls(i):
    """Against the original thirteen-edge determinants at one point."""
    e, f, _ = marks[i]
    T = [F(x) for x in [30, 26, 34, 22, 24, 44, 38, 42, 52]]
    X = [F(9), F(13), F(5)]
    E, _C, U, W, _terms, Ptot, flag, flow, A, B, fp, Z = chart(i, T, X)
    rows = [F(int(p(*map(int, T + X)))) for p in get(i)]
    checks = 0
    for g in range(9):
        for Y in [5, 17] if g == e else [8]:
            chains = []
            t = []
            for h, (v, w) in enumerate(E):
                data = []
                if h == e:
                    data.append((X[0], 6))
                if h == f:
                    data.extend([(X[1], 7), (X[2], 8)])
                if h == g:
                    data.append((F(Y), 9))
                order = sorted(data, reverse=True)
                chains.append([v, *[k for _, k in order], w])
                pts = [T[h], *[y for y, k in order], 0]
                t.extend(a - b for a, b in pairwise(pts))
            t = [int(x) for x in t]
            with patch.object(soft_core, "graphs", [{"chains": chains}]):
                direct = soft_core.Soft(0, t)
            assert direct.shuffle == flag
            if g == f:
                for Q in q0:
                    def factors(tau, q=Q[0], r=Q[1], direct=direct):
                        p = [(1 - tau * q, -tau * r), (0, 1), (-1, -1), (tau * q, tau * r)]
                        return direct.factors(direct.flow(p))
                    vals = list(map(factors, (0, 1, -1, 2, -2)))
                    (_b0, _), (b1, _), (bm, _), (b2, _), (bn, _) = vals
                    assert 8 * (b1 - bm) - b2 + bn == 0 and 16 * (b1 + bm) - b2 - bn == 0
                    checks += 1
                continue
            assert direct.U == U
            R = [z + X[0] * W(j, e) - Y * W(j, g) for j, z in enumerate(flow(g, e))]

            def corr(j, v, R=R, g=g):
                s = int(E[j][1] == v)
                return (2 * s - 1) * (R[j] + s * U * (int(j == g) - int(j == e)))

            for k, Q in enumerate(q0):
                q, r = Q
                bare, p0, p1 = rows[9 * g + 3 * k : 9 * g + 3 * k + 3]
                bare2 = p0 + Y * (p1 - p0) / T[g]

                def factors(tau, q=q, r=r, direct=direct):
                    p = [(1 - tau * q, -tau * r), (0, 1), (-1, -1), (tau * q, tau * r)]
                    return direct.factors(direct.flow(p))

                (_b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = map(
                    factors, (0, 1, -1, 2, -2)
                )
                l1 = exact(8 * (b1 - bm) - b2 + bn, 12)
                l2 = exact(16 * (b1 + bm) - b2 - bn, 24)
                dz = []
                for v in range(6):
                    j, h, x, y = fp(v)
                    dz.append((corr(j, v) * area(Q, y) - corr(h, v) * area(Q, x)) / U)
                d = R[e] + (U if g == e and X[0] < Y else 0)
                dz.append(area(hard[0], Q) * d - area(Q, (A[e], B[e])))
                dz.append(area(hard[1], Q) * R[f])
                dz.append(area(hard[2], Q) * R[f])
                S = area(Q, (A[g], B[g])) + (
                    U * area(Q, hard[0]) if g == e and X[0] > Y else 0
                )
                assert z0 == Z + [0] and [y - x for x, y in zip(z0, z1)] == dz + [S], i
                assert (l1, l2) == (bare, bare2), (i, g, Y, Q, l1, bare, l2, bare2)
                checks += 1
    return checks


# ----------------------------------------------------- pipeline interface

sm = sd.sm
mul = sd.mul
accumulate = sd.accumulate
ring = sd.ring


def ordering(i):
    e, f, _ = marks[i]
    return (e, f) + tuple(j for j in range(9) if j not in (e, f))


def blocks(i, p):
    """Fractions s0 = X0/T_e, s = X1/T_f, t = X2/X1 on the unit cube."""
    order = ordering(i)
    by = defaultdict(dict)
    degree = p.total_degree()
    for raw, w in p.terms():
        assert sum(raw) == degree
        k = [int(raw[j]) for j in order[:-1]]
        b0, b1, b2 = map(int, raw[9:])
        k[0] += b0
        k[1] += b1 + b2
        by[(b0, b1 + b2, b2)][tuple(k)] = int(w)
    return {kk: sm.from_dict(v) for kk, v in by.items()}


def build(i, z, f, c, group, weights):
    """Left factor with the Jacobian s of the ordered pair on f."""
    with patch.object(sd, "blocks", blocks):
        left, right = sd.build(i, z, f, c, group, weights)
    return {(k[0], k[1] + 1, k[2]): v for k, v in left.items()}, right


def plan(i):
    data = []
    for j, (group, selected) in enumerate(groups[i]):
        data.append((group, {v: 1 for v in selected}, not j))
    return data


def reps(i):
    return None, aut(nx.MultiGraph(class_edges(i)))


def sample(i, n):
    T = [2, 3, 5, 7, 11, 13, 17, 19, 23] if n == 0 else [5, 2, 1, 7, 3, 4, 5, 8, 6]
    T[ordering(i)[-1]] = 1
    return T


def oracle_integral(i, T, raw):
    """Fraction integral of one monomial, X0=s0 T_e, X1=s T_f, X2=s t T_f.

    The measure ds0 ds (s dt) omits the lengths T_e T_f^2 carried by the offsets.
    """
    e, f, _ = marks[i]
    a, b, c = map(int, raw[9:])
    return F(T[e] ** a, a + 1) * F(T[f] ** (b + c), (c + 1) * (b + c + 2))
