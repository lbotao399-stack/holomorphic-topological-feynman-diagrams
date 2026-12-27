"""Integrate the nine remaining cubic soft classes at four loops.

The controls rerun the determinants on all 108 ordered insertion sites.
Use --full to regenerate every three-position polynomial and scalar integral.
One class or part can be requested separately with e.g. --case 10 or --case 10a.
"""

import argparse
import os
import subprocess
import sys
from array import array
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, pairwise, product
from math import factorial, lcm, prod
from pathlib import Path
from struct import pack
from tempfile import TemporaryDirectory
from unittest.mock import patch

import networkx as nx
from flint import fmpz_mat, fmpz_mpoly_ctx

here = Path(__file__).resolve().parent
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--full", action="store_true")
    action.add_argument("--sums", type=Path, metavar="LOG")
    action.add_argument("--case", metavar="TAG")
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--root", type=Path, default=here.parents[4])
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("positive thread count required")
    if not __debug__:
        raise RuntimeError("replay requires assertions")
    sys.argv[:] = [sys.argv[0], str(args.root)]
sys.path.insert(0, str(here))
import soft_core
from angular import Collector
from soft_common import geo, ring
from soft_core import area, exact, graphs, gutil, sign
from soft_pairs import div, q0
from soft_sites import at_split, aut, census, flags, reduced

# Indices in the three-input census. The marks carry the hard sources in order.
marks = {
    10: (0, 1, 3),
    12: (0, 1, 4),
    13: (0, 1, 8),
    15: (0, 5, 8),
    19: (1, 2, 3),
    21: (1, 2, 8),
    28: (0, 1, 3),
    31: (0, 1, 6),
    32: (0, 5, 8),
}
hard = [(1, 0), (0, 1), (-1, -1)]


def chart(i, T, X):
    """Starting currents and incoming areas, scaled by the cycle determinant."""
    m = marks[i]
    pic = 32 if i < 28 else 42
    E, C, U, W, terms = geo(pic, T)
    P = dict(zip(m, hard))
    chains = [
        [j, 6 + m.index(k), v] if k in m else [j, v] for k, (j, v) in enumerate(E)
    ]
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

    A0 = flow(m[0], m[2])
    B0 = flow(m[1], m[2])
    A = [A0[k] - W(k, m[0]) * X[0] + W(k, m[2]) * X[2] for k in range(9)]
    B = [B0[k] - W(k, m[1]) * X[1] + W(k, m[2]) * X[2] for k in range(9)]

    def flagpair(v):
        i, j = [h for h, t in enumerate(E) if v in t][:2]

        def curr(k):
            sg = 1 if E[k][1] == v else -1
            x, y = P.get(k, (0, 0)) if sg == 1 else (0, 0)
            return sg * (A[k] + x * U), sg * (B[k] + y * U)

        return i, j, curr(i), curr(j)

    Z = [div(area(x, y), U) for v in range(6) for i, j, x, y in [flagpair(v)]]
    for k in m:
        Z.append(area(P[k], (A[k], B[k])))
    return E, C, U, W, terms, P, flag, flow, A, B, flagpair, Z


def setup(i):
    V = ring.gens()
    return chart(i, V[:9], V[9:])


def reps(i):
    m = marks[i]
    core = graphs[32 if i < 28 else 42]["chains"]
    chains = [
        [p[0], 6 + m.index(k), p[-1]] if k in m else [p[0], p[-1]]
        for k, p in enumerate(core)
    ]
    G = nx.Graph([e for c in chains for e in pairwise(c)])
    maps = list(nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    vv = sorted({tuple(sorted({p[j] for p in maps})) for j in range(9)})
    return vv, len(maps)


groups = {
    10: [((1, 6, 8), [1, 6, 8]), ((4, 5, 6), [4, 5])],
    12: [((1, 6, 8), [1, 6, 8]), ((4, 5, 8), [4, 5])],
    13: [((0, 3, 7), [0, 3, 7]), ((1, 5, 8), [1, 5, 8]), ((2, 4, 6), [2, 4, 6])],
    15: [((2, 6, 7), [2, 6, 7]), ((0, 6, 7), [0])],
    19: [((0, 1, 8), [0, 1, 8]), ((2, 3, 4), [2, 3, 4]), ((5, 6, 7), [5, 6, 7])],
    21: [((0, 1, 6), [0, 1, 6]), ((2, 5, 8), [2, 5, 8])],
    28: [((1, 6, 8), [1, 6, 8]), ((3, 4, 6), [3, 4])],
    31: [((0, 5, 6), [0, 5, 6]), ((1, 2, 8), [1, 2, 8]), ((4, 6, 8), [4])],
    32: [((0, 6, 7), [0, 6])],
}


def plan(i):
    """One vertex in each orbit suffices after integration.

    The first part contains the derivative of the bare determinant.
    The two triples in each entry are the factors on the right and the
    differentiated vertices retained there, respectively.
    """
    ro, _ = reps(i)
    tally = {v: len(orbit) for orbit in ro for v in orbit}
    data = []
    for j, (group, selected) in enumerate(groups[i]):
        data.append((group, {v: tally[v] for v in selected}, not j))
    assert (
        sorted(next(r for r in ro if v in r) for _, sel, _ in data for v in sel) == ro
    )
    return data


def position_grid(m):
    """Total degree at most two in a length and its zero, one or two positions."""
    assert len(set(m)) == 3 or m[0] == m[1] != m[2]
    anchor = max(j for j in range(9) if j not in m)
    blocks = []
    for e in range(9):
        if e == anchor:
            continue
        slot = m.index(e) if e in m else -1
        pts = [(t, x) for t in (1, 2, 3) for x in range(t if slot >= 0 else 1)]
        basis = [(d - j, j) for d in range(3) for j in range(d + 1 if slot >= 0 else 1)]
        if m.count(e) == 2:
            pts = [(t, x, y) for t, x in pts for y in range(x + 1)]
            basis = [(a, b - c, c) for a, b in basis for c in range(b + 1)]
        mat = fmpz_mat(
            [
                [prod(x**b for x, b in zip(pt, key, strict=True)) for key in basis]
                for pt in pts
            ]
        )
        inverse = mat.inv() * 2
        assert all(z.denominator == 1 for row in inverse.tolist() for z in row)
        blocks.append((e, slot, pts, basis, inverse.tolist()))
    return anchor, blocks


def source_data(m, E, C, blocks):
    """Prepare both cycle minors in each monomial of the eight-column determinant."""

    def route(s, t):
        path = set(pairwise(nx.shortest_path(nx.Graph(E), E[s][1], E[t][1])))
        # Route on one copy of a parallel edge.
        return [
            int(E.index(v) == j) * (int(v in path) - int(v[::-1] in path))
            for j, v in enumerate(E)
        ]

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
    for e, slot, pts, _basis, matrix in blocks:
        put([e, slot, len(pts)])
        for pt in pts:
            put(pt)
        for row in matrix:
            put(row)

    def minor(js):
        return int(fmpz_mat([[r[j] for j in js] for r in C]).det())

    picks = []
    for pick in combinations([x for x in range(9) if x != m[0]], 4):
        H = tuple(x for x in range(9) if x != m[0] and x not in pick)
        n = sign((m[0],) + pick + H) * minor(pick)
        if n:
            picks.append((H, pick, n))
    put([len(picks)])
    for H, pick, n in picks:
        put((*H, *pick, n))
        vals = [[[0, 0] for idx in range(27)] for k in range(16)]
        for g in range(9):
            order = (*m, g, *H)
            for sel in combinations(range(8), 4):
                comp = tuple(j for j in range(8) if j not in sel)
                d = (
                    sign(sel + comp)
                    * minor([order[j] for j in sel])
                    * minor([order[j] for j in comp])
                )
                if not d:
                    continue
                b = tuple(int(j not in sel) for j in range(8))
                mask = sum(t << j for j, t in enumerate(b[4:]))
                for qr, Q in enumerate(q0):
                    a = d * hard[1][b[1]] * hard[2][b[2]] * Q[b[3]]
                    vals[mask][g * 3 + qr][0] += a * hard[0][b[0]]
                    vals[mask][g * 3 + qr][1] -= a * Q[b[0]]
        for row in vals:
            put(x for v in row for x in v)
    return "\n".join(data) + "\n"


@cache
def get(i):
    """Interpolate 9 placements times 3 velocities times 3 bare coefficients."""
    return position_jets(marks[i], *setup(i)[:2], binary)


def position_jets(m, E, C, worker):
    anchor, blocks = position_grid(m)
    data = source_data(m, E, C, blocks)
    raw = subprocess.check_output([worker, "jets"], input=data, text=True)
    size = prod(len(block[2]) for block in blocks)
    rows = [{} for k in range(81)]
    for line in raw.splitlines():
        w, *v = map(int, line.split())
        assert 0 <= w < size and len(v) == 81
        k = [0] * 12
        for e, slot, pts, basis, _ in blocks:
            w, j = divmod(w, len(pts))
            k[e], *xs = basis[j]
            if slot >= 0:
                k[9 + slot : 9 + slot + len(xs)] = xs
        k[anchor] = 9 - sum(k)
        assert 0 <= k[anchor] <= 2 and sum(k[9:]) <= 4
        key = tuple(k)
        for t, q in enumerate(v):
            if q:
                rows[t][key] = q
    return [ring.from_dict(v) for v in rows]


def obtain(i, T, X, rows):
    """Twice the absolute soft-position integral, after extraction of tau."""
    m = marks[i]
    E, _C, U, W, _terms, P, flag, flow, A, B, fp, Z = chart(i, T, X)
    col = 0
    Fv = [0] * 9
    for g in range(9):
        base = flow(g, m[0])
        R = [base[j] + X[0] * W(j, m[0]) for j in range(9)]
        R1 = [R[j] - T[g] * W(j, g) for j in range(9)]
        Xg = X[m.index(g)] if g in m else 0
        for k, Q in enumerate(q0):
            bare, p0, p1 = rows[9 * g + 3 * k : 9 * g + 3 * k + 3]
            S = area(Q, (A[g], B[g]))
            extra = area(Q, P.get(g, (0, 0)))

            # Endpoint values of the remaining affine derivative. For Y<Xg the
            # soft vertex sees the additional hard source on this same edge.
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
                        return (2 * z - 1) * (
                            R[j] + z * U * (int(j == g) - int(j == m[0]))
                        )

                    zs.append(div(corr(a) * area(Q, y) - corr(b) * area(Q, x), U))
                for j, h in enumerate(m):
                    zs.append(
                        area(P[h], Q) * R[h] - int(j == 0) * area(Q, (A[h], B[h]))
                    )
                return zs

            for j, (x, y) in enumerate(zip(derivatives(R), derivatives(R1))):
                z = average(x, y)
                # The hard vertex sees the soft source precisely on Y>Xg.
                if g in m and j == 6 + m.index(g):
                    z -= 2 * (T[g] - Xg) * S * U * extra
                Fv[j] += bare * z

    return flag, Z, col, Fv


def reference(i, t):
    m = marks[i]
    edges = graphs[32 if i < 28 else 42]["chains"]
    J = [
        a
        for j, c in enumerate(edges)
        for a in pairwise([c[0], 6 + m.index(j), c[-1]] if j in m else [c[0], c[-1]])
    ]
    value = reduced(J, t)[0]
    # Double all segment lengths so each of the twelve midpoints is integral.
    # Degree 49 in the thirteen lengths and one split Jacobian give degree 50.
    lengths = [2 * u for u in t]
    assert sum(at_split(J, lengths, j, 2)[0] for j in range(12)) == 2**50 * value
    return value


def slots(i, old, original):
    m = marks[i]
    core = graphs[32 if i < 28 else 42]["chains"]
    E = [(p[0], p[-1]) for p in core]
    H = [
        q
        for j, (x, y) in enumerate(E)
        for q in pairwise([x, 6 + m.index(j), y] if j in m else [x, y])
    ]
    G = nx.MultiGraph(H)
    assert nx.is_isomorphic(G, old[i][0])
    assert aut(G) == reps(i)[1]
    positions = set()
    for j, (x, y) in enumerate(H):
        K = nx.MultiGraph(H[:j] + H[j + 1 :] + [(x, 9), (9, y)])
        for k, g in enumerate(original):
            for phi in nx.isomorphism.MultiGraphMatcher(K, g).isomorphisms_iter():
                positions.add((k, phi[9]))
    assert sorted(positions) == sorted(old[i][2])
    assert sum(F(1, graphs[k]["aut"]) for k, v in positions) == F(12, aut(G))
    return len(positions)


def maps(i):
    m = marks[i]
    cs = [
        [p[0], 6 + m.index(k), p[-1]] if k in m else [p[0], p[-1]]
        for k, p in enumerate(graphs[32 if i < 28 else 42]["chains"])
    ]
    G = nx.Graph([e for c in cs for e in pairwise(c)])
    for v in nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter():
        moved = [
            next(h for h, d in enumerate(cs) if set(d) == {v[j] for j in c}) for c in cs
        ]
        rev = [cs[h][0] != v[cs[k][0]] for k, h in enumerate(moved)]
        yield v, moved, rev


def physical(i, rows, T, X):
    r = [F(int(p(*map(int, T + X)))) for p in rows]
    flag, Z, col, Fv = obtain(i, T, X, r)
    return [-flag * y * prod(Z[:k] + Z[k + 1 :]) for k, y in enumerate(Fv)] + [
        -flag * col * prod(Z)
    ]


def compare(i):
    m = marks[i]
    rows = get(i)
    T0 = [F(j) for j in [2, 5, 7, 11, 13, 17, 19, 23, 29]]
    X0 = [F(3), F(7), F(8)]
    for h in m:
        T0[h] += 8
    x0 = physical(i, rows, T0, X0)
    assert all(x0)
    for perm, moved, rev in maps(i):
        T = [F()] * 9
        X = [F()] * 3
        for j, k in enumerate(moved):
            T[k] = T0[j]
            if j in m:
                u = X0[m.index(j)]
                X[m.index(k)] = T0[j] - u if rev[j] else u
        x = physical(i, rows, T, X)
        assert [x[perm[j]] for j in range(9)] + [x[9]] == x0, (
            i,
            perm,
            [x[perm[j]] / x0[j] for j in range(9)] + [x[9] / x0[9]],
        )
    t = []
    for k, h in enumerate(T0):
        if k in m:
            t.extend([int(h - X0[m.index(k)]), int(X0[m.index(k)])])
        else:
            t.append(int(h))
    assert reference(i, t) == sum(x0)


def direct_controls(i):
    """Against all original thirteen-edge determinants, including both orders."""
    m = marks[i]
    T = [F(x) for x in [30, 26, 34, 22, 24, 44, 38, 42, 52]]
    X = [F(9), F(13), F(14)]
    E, _C, U, W, _terms, P, flag, flow, A, B, fp, Z = chart(i, T, X)
    rows = [F(int(p(*map(int, T + X)))) for p in get(i)]
    checks = 0
    for g in range(9):
        gslot = m.index(g) if g in m else None
        for Y in [5, 17] if g in m else [8]:
            chains = []
            t = []
            for h, (v, w) in enumerate(E):
                data = []
                if h in m:
                    data.append((X[m.index(h)], 6 + m.index(h)))
                if h == g:
                    data.append((Y, 9))

                order = sorted(data, reverse=True)
                chains.append([v, *[k for _, k in order], w])
                t.extend(
                    int(a - b) for a, b in pairwise([T[h], *[y for y, k in order], 0])
                )
            with patch.object(soft_core, "graphs", [{"chains": chains}]):
                direct = soft_core.Soft(0, t)
            assert direct.U == U and direct.shuffle == flag
            R = [
                z + X[0] * W(j, m[0]) - Y * W(j, g) for j, z in enumerate(flow(g, m[0]))
            ]

            def corr(j, v, R=R, g=g):
                s = int(E[j][1] == v)
                return (2 * s - 1) * (R[j] + s * U * (int(j == g) - int(j == m[0])))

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
                for j, h in enumerate(m):
                    d = R[h] + (U if g == h and X[j] < Y else 0)
                    dz.append(area(P[h], Q) * d - int(j == 0) * area(Q, (A[h], B[h])))
                S = area(Q, (A[g], B[g])) + (
                    U * area(Q, P[g]) if g in m and X[gslot] > Y else 0
                )
                assert z0 == Z + [0] and [y - x for x, y in zip(z0, z1)] == dz + [S]
                assert (l1, l2) == (bare, bare2), (i, g, Y, Q, l1, bare, l2, bare2)
                checks += 1
    return checks


# After homogeneity one length can be set to one, keeping the three marked
# powers as the leading variables of the eight-variable length polynomials.
sm = fmpz_mpoly_ctx.get([f"T{i}" for i in range(8)])


def mul(P, Q):
    s = {}
    for i, a in P.items():
        for j, b in Q.items():
            k = tuple(x + y for x, y in zip(i, j))
            if k not in s:
                s[k] = sm.constant(0)
            s[k].iadd(a * b)
    return s


def accumulate(P, Q):
    for k, v in Q.items():
        if k in P:
            P[k].iadd(v)
        else:
            P[k] = v


def metric(d, ell):
    return (
        F(factorial(d) ** 2, factorial(d - ell) * factorial(d + ell + 1))
        if d >= ell
        else 0
    )


def ordering(i):
    return marks[i] + tuple(j for j in range(9) if j not in marks[i])


def blocks(i, p):
    """Replace each hard position by its fraction times its edge length."""
    assert p
    order = ordering(i)
    by = defaultdict(dict)
    degree = p.total_degree()
    assert degree in (4, 14, 18)
    for raw, w in p.terms():
        assert sum(raw) == degree
        k = tuple(int(raw[j]) for j in order[:-1])
        beta = tuple(map(int, raw[9:]))
        by[beta][(k[0] + beta[0], k[1] + beta[1], k[2] + beta[2], *k[3:])] = int(w)
    assert sum(map(len, by.values())) == len(p)
    return {k: sm.from_dict(v) for k, v in by.items()}


def build(i, z, f, c, group, weights):
    def mult(subset):
        ans = {(0, 0, 0): sm.constant(1)}
        for j in subset:
            ans = mul(ans, z[j])
        return ans

    left = mult(
        sorted((j for j in range(9) if j not in group), key=lambda j: len(z[j]))
    )
    right = {}
    smallfirst = sorted(group, key=lambda j: len(z[j]))
    for j in smallfirst:
        if not weights.get(j):
            continue
        current = blocks(i, f[j])
        for x in current:
            current[x] *= weights[j]
        for y in smallfirst:
            if y != j:
                current = mul(current, z[y])
        accumulate(right, current)
        del current
    if c is not None:
        current = blocks(i, c)
        for y in smallfirst:
            current = mul(current, z[y])
        accumulate(right, current)
        del current
    return left, right


def trans(P, axis):
    """Project the fraction powers onto shifted Legendre polynomials."""
    nmax = max(k[axis] for k in P)
    L = []
    for h in range(nmax + 1):
        row = [metric(j, h) for j in range(nmax + 1)]
        d = lcm(*(v.denominator for v in row))
        L.append((d, [int(v * d) for v in row]))
    groups = defaultdict(dict)
    for k, v in P.items():
        groups[k[:axis] + k[axis + 1 :]][k[axis]] = v
    P.clear()
    while groups:
        key, row = groups.popitem()
        for h in range(max(row) + 1):
            z = sm.constant(0)
            for d, v in row.items():
                c = L[h][1][d]
                if c:
                    z.iadd(v * c)
            if z:
                P[key[:axis] + (h,) + key[axis:]] = z
    return [d for d, w in L]


def moments(P, Q):
    D = []
    for k in range(3):
        a = trans(P, k)
        b = trans(Q, k)
        D.append([F(2 * j + 1, u * v) for j, (u, v) in enumerate(zip(a, b))])

    weights = {k: prod(D[j][u] for j, u in enumerate(k)) for k in P if k in Q}
    den = lcm(*(v.denominator for v in weights.values()))
    return {k: int(v * den) for k, v in weights.items()}, den


def save(path, P, Q, weights, den):
    """Write integral weighted pairs, checking the signed accumulation bound."""
    assert sys.byteorder == "little" and 0 < den < 2**127
    bound = 0

    def records(f, p):
        total = m = 0
        arr = array("q")
        assert arr.itemsize == 8 and max(p.degrees()) < 16
        for key, v in p.terms():
            c = int(v)
            a = abs(c)
            m = max(m, a)
            total += a
            arr.append(
                int(key[0])
                + (int(key[1]) << 4)
                + (int(key[2]) << 8)
                + (int(key[3]) << 12)
                + (int(key[4]) << 16)
                + (int(key[5]) << 20)
                + (int(key[6]) << 24)
                + (int(key[7]) << 28)
            )
            arr.append(c)
        arr.tofile(f)
        return total, m

    with open(path, "wb") as f:
        f.write(pack("<Q", len(weights)))
        for k in weights:
            assert 0 < weights[k] < 2**127
            f.write(weights[k].to_bytes(16, "little"))
            f.write(pack("<QQ", len(P[k]), len(Q[k])))
            a, b = records(f, P[k])
            c, d = records(f, Q[k])
            bound += min(a * d, b * c) * abs(weights[k])
    assert bound < 2**127


def oracle(i, T, group, weights, do):
    """Expand the three positions only, then integrate each monomial directly."""
    K = ordering(i)
    times = [ring.constant(int(t)) for t in T]
    X = ring.gens()[9:]
    bare = [p.subs(dict(enumerate(T))) for p in get(i)]
    flag, Z, C, Fv = obtain(i, times, X, bare)
    ans = C * prod(Z) if do else ring.constant(0)
    for v, t in weights.items():
        ans += t * Fv[v] * prod(Z[:v] + Z[v + 1 :])
    out = F()
    for raw, c in ans.terms():
        out += int(c) * prod(F(T[x] ** int(k), int(k) + 1) for k, x in zip(raw[9:], K))
    return out, flag


def sample(i, n):
    T = [2, 3, 5, 7, 11, 13, 17, 19, 23] if n == 0 else [5, 2, 1, 7, 3, 4, 5, 8, 6]
    T[ordering(i)[-1]] = 1
    return T


def strict(i, rows):
    """Verify pole 11/2 on the separate bare supports, before any averaging."""
    m = marks[i]
    edges = tuple((x[0], x[-1]) for x in graphs[32 if i < 28 else 42]["chains"])
    _, heights = gutil.subset_table(edges)
    subsets = []
    for mask in range(1, 511):
        S = [j for j in range(9) if mask >> j & 1]
        h = heights[mask]
        # Discarding a bridge leaves loop rank unchanged and decreases the power.
        if h and all(heights[mask ^ (1 << j)] < h for j in S):
            subsets.append((S, h))
    count = 0
    for g in range(9):
        powers = set()
        for row in rows[9 * g : 9 * g + 9]:
            for key, _c in row.terms():
                a = [1 + int(j in m) + int(j == g) + int(key[j]) for j in range(9)]
                for j, e in enumerate(m):
                    a[e] += int(key[9 + j])
                powers.add(tuple(a))
        for u in powers:
            assert sum(u) == 22
            for S, h in subsets:
                assert sum(u[j] for j in S) * 2 > 11 * h, (i, g, S, u, h)
        count += len(powers)
    return count


def quadratic(i):
    """Check cancellation before the three hard-position integrations."""
    m = marks[i]
    V = ring.gens()
    T, X = V[:9], V[9:]
    _, _, U, _, _, P, _, _, A, B, _, _ = setup(i)
    rows = get(i)
    for j, Q in enumerate(q0):
        total = ring.constant(0)
        for g in range(9):
            soft = T[g] * area(Q, (A[g], B[g]))
            if g in m:
                soft += U * X[m.index(g)] * area(Q, P[g])
            total.iadd(soft * rows[9 * g + 3 * j])
        assert not total


def controls(i, original, old):
    n = slots(i, old, original)
    assert direct_controls(i) == 36
    quadratic(i)
    count = strict(i, get(i))
    compare(i)
    ro, divisor = reps(i)
    plan(i)
    flag = setup(i)[6]
    assert flag == (1 if i < 28 else -1)
    print(
        "checks",
        i,
        "slots",
        n,
        "automorphisms",
        divisor,
        "vertex orbits",
        len(ro),
        "flag",
        flag,
        "bare supports",
        count,
        flush=True,
    )
    return n


def receipt(i, part, group, weights, do, Z, C, Fv, folder):
    """Evaluate a single partial derivative group in both rational channels."""
    inputs = folder / "moments.bin"
    output = folder / "powers.bin"
    left, right = build(i, Z, Fv, C if do else None, group, weights)
    weight, den = moments(left, right)
    save(inputs, left, right, weight, den)
    del left, right
    count = int(
        subprocess.check_output(
            [binary, "moments", inputs, output, str(args.threads), str(den)]
        )
    )
    assert count and output.stat().st_size == 24 * count
    inputs.unlink()
    K = ordering(i)
    points = [sample(i, j) for j in range(2)]
    coords = [str(T[k]) for T in points for k in K[:-1]]
    n, *values = map(
        int, subprocess.check_output([binary, "points", output, *coords]).split()
    )
    assert n == count and len(values) == 2
    for T, v in zip(points, values):
        ref, flag = oracle(i, T, group, weights, do)
        assert F(v, den) == ref
    offsets = tuple(1 + int(k in marks[i]) for k in range(9))
    with Collector(i >= 28, batch_limit=8000000) as collector:
        observed = collector.add_file(output, K[:-1], offsets, K[-1])
        assert observed == count
        pair = collector.integral()
    output.unlink()
    print(
        "part",
        part,
        "monomials",
        count,
        "denominator",
        den,
        "point checks",
        len(values),
        "raw",
        *pair,
        flush=True,
    )
    divisor = reps(i)[1]
    return tuple(-flag * F(str(v)) / (4 * divisor * den) for v in pair)


def mach(n, m):
    return sum(F((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(m))


def result(name, values):
    low = 16 * mach(5, 24) - 4 * mach(239, 9)
    high = 16 * mach(5, 25) - 4 * mach(239, 10)
    a, b = values
    u, v = sorted((a + low**2 * b, a + high**2 * b))
    assert u * v > 0 or a == b == 0
    print(name, a, b, "sign", -1 if v < 0 else 1 if u > 0 else 0, flush=True)


def coordinates(total):
    """Eliminate the last unknown in the degree-fourteen alternating polynomial."""
    from flint import fmpq_mat

    from projections import B3, FRAMES, SHAPES, basis, insertions, jacobi

    values = []
    for frame in FRAMES:
        left, right = [insertions(shape, frame, False)[0] for shape in SHAPES]
        q = -(B3**2) * jacobi(frame, 7, 7) - 384 * B3 * (left - right)
        values.append([q, jacobi(frame, 1, 13)])
    rows = fmpq_mat([basis(frame, 6) for frame in FRAMES[:4]])
    data = rows.solve(fmpq_mat(values[:4]))
    assert fmpq_mat([basis(frame, 6) for frame in FRAMES]) * data == fmpq_mat(values)
    data = [[F(str(x)) for x in row] for row in data.tolist()]
    rhs, scale = (162 * x for x in data[0])
    assert rhs == F(1875129833153, 10551270898887468750) and scale == 156
    A, B = total
    u = ((rhs - 384**2 * A) / scale, -(384**2) * B / scale)
    poly = [(q - w * u[0], -w * u[1]) for q, w in data]
    assert tuple(162 * x for x in poly[0]) == (384**2 * A, 384**2 * B)
    for (q, w), frame in zip(values, FRAMES):
        for j in range(2):
            val = sum(k * v[j] for k, v in zip(basis(frame, 6), poly))
            assert val + w * u[j] == (F(str(q)) if j == 0 else 0)
    print("u6", *u)
    for j, row in enumerate(poly):
        print("K6", j, *row)


def verify_coverage():
    """Partition all 200 graph and soft-slot choices by the six earlier receipts
    and the final nine three-input classes.
    """
    old = census()
    assert len(old) == 34 and len(graphs) == 50

    def cases(indices):
        return {p for i in indices for p in old[i][2]}

    def whole(indices):
        return set(product(indices, range(6, 10)))

    first = whole(range(3))
    second = whole(range(3, 11))
    assert first | second == cases(range(10))
    prism = cases((11, 14, 17, 20, 22, 23, 24, 25, 26, 27))
    pairs = whole((32, 35, 42))
    double = cases((16, 18, 29, 30))
    assert pairs < double
    common = cases((33,))
    assert common == {(45, 9)}
    parts = [first, second, prism, pairs, double - pairs, common, cases(marks)]
    assert list(map(len, parts)) == [12, 32, 30, 12, 22, 1, 91]
    assert set.union(*parts) == whole(range(50))


def previous():
    """Re-add the integrated graph and class rows in all six earlier receipts."""
    verify_coverage()

    def read(stem):
        return [
            r.split()
            for r in (here / f"soft_{stem}.log").read_text().splitlines()
            if r.strip()
        ]

    def pair(r):
        return tuple(map(F, r[-2:]))

    def channels(rows):
        return tuple(map(sum, zip(*rows)))

    sp = read("sp")
    graphs0 = {int(r[1]): F(r[2]) for r in sp if r[0] == "graph"}
    assert sorted(graphs0) == [0, 1, 2]
    total = sum(graphs0.values()), F()
    assert total[0] == F(sp[-1][-1])

    k4 = read("k4")
    rows = {
        int(r[1]): (F(r[3]), F(r[5])) for r in k4 if r[0] == "graph" and r[2] == "pi2"
    }
    assert sorted(rows) == list(range(3, 11))
    total = channels([total, *rows.values()])
    assert total == (F(k4[-1][2]), F(k4[-1][4]))

    prism = read("prism")
    rows = {int(r[0]): pair(r) for r in prism if r[0].isdigit()}
    assert sorted(rows) == [11, 14, 17, 20, 22, 23, 24, 25, 26, 27]
    assert channels(rows.values()) == pair(prism[-2])
    total = channels([total, *rows.values()])
    assert total == pair(prism[-1])

    for stem, label, expected in (
        ("pairs", "graph", [32, 35, 42]),
        ("double", "off-edge", [16, 18, 29, 30]),
        ("common", "class", [33]),
    ):
        receipt = read(stem)
        rows = {int(r[1]): pair(r) for r in receipt if r[0] == label and r[1].isdigit()}
        assert sorted(rows) == expected
        if stem != "common":
            assert channels(rows.values()) == pair(receipt[-2])
        total = channels([total, *rows.values()])
        assert total == pair(receipt[-1])
    return total


def finish(sums):
    assert len(sums) == 9
    extra = tuple(map(sum, zip(*sums)))
    result("nine classes", extra)
    total = tuple(map(sum, zip(previous(), extra)))
    result("34 classes", total)
    coordinates(total)


def recorded(path):
    """Repeat the arithmetic from the unnormalized angular integrals."""
    raw = {}
    records = 0
    for row in path.read_text().splitlines():
        if not row.startswith("part "):
            continue
        words = row.split()
        assert len(words) == 12 and words[2:7:2] == [
            "monomials",
            "denominator",
            "point",
        ]
        assert words[7:10] == ["checks", "2", "raw"]
        tag = words[1]
        assert tag not in raw and int(words[3]) > 0 and int(words[5]) > 0
        records += int(words[3])
        raw[tag] = tuple(F(v) / int(words[5]) for v in words[-2:])
    sums = []
    for i in marks:
        parts = [raw.pop(str(i) + j) for j in "abc"[: len(plan(i))]]
        scale = F(-setup(i)[6], 4 * reps(i)[1])
        values = tuple(scale * sum(column) for column in zip(*parts))
        sums.append(values)
        result("class " + str(i), values)
    assert not raw
    print("records", records)
    finish(sums)


def work(folder):
    original = [
        nx.MultiGraph([e for c in row["chains"] for e in pairwise(c)]) for row in graphs
    ]
    old = census()
    selected = [i for i in marks if not args.case or args.case.startswith(str(i))]
    names = [f"{i}{j}" for i in marks for j in "abc"[: len(groups[i])]]
    if args.case and args.case not in names + [str(i) for i in marks]:
        parser.error("unknown class or part")
    n = sum(controls(i, original, old) for i in selected)
    if not args.case:
        assert n == 91
    print(
        "direct bare and area checks",
        len(selected) * 36,
        "quadratic identities",
        len(selected) * 3,
        "assignments",
        len(selected) * 72,
        "slots",
        n,
        flush=True,
    )
    if not (args.full or args.case):
        return
    # Load the matching angular library before the long polynomial products.
    with Collector(selected[0] >= 28):
        pass
    sums = []
    for i in selected:
        V = ring.gens()
        _, Z, C, Fv = obtain(i, V[:9], V[9:], get(i))
        Z = [blocks(i, p) for p in Z]
        parts = []
        for letter, params in zip("abc", plan(i)):
            tag = f"{i}{letter}"
            if args.case in (None, str(i), tag):
                parts.append(receipt(i, tag, *params, Z, C, Fv, folder))
        del Z, C, Fv
        if len(parts) == len(groups[i]):
            values = tuple(map(sum, zip(*parts)))
            result("class " + str(i), values)
            sums.append(values)
    if args.full:
        finish(sums)


if __name__ == "__main__":
    if args.sums:
        recorded(args.sums)
        sys.exit(0)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        binary = tmp / "soft_distinct"
        cmd = [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++20",
            "-pthread",
            "-ftrapv",
            str(here / "soft_distinct.cpp"),
        ]
        if sys.platform == "darwin":
            cmd += ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"]
        subprocess.run([*cmd, "-lgmpxx", "-lgmp", "-o", binary], check=True)
        work(tmp)
