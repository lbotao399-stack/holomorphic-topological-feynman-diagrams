"""Cubic soft integrals for the ten prism classes with an unmarked triangle.

Use Python 3.10+, python-flint, SymPy and NetworkX.
The optional first argument specifies the repository root.
"""

import sys
from collections import defaultdict
from fractions import Fraction as Fr
from functools import cache, lru_cache
from itertools import combinations, groupby, pairwise, product
from math import comb, factorial, lcm, prod
from pathlib import Path

import networkx as nx
from flint import fmpq, fmpz_mpoly, fmpz_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from soft_core import area, gamma, pole
from soft_core import odd_three_point as ot
from soft_k4 import add, dot, scale, wedge
from soft_sites import aut, census, reduced

# Effective tetrahedron. First three leads, then the opposite rim edges.
ctx = fmpz_mpoly_ctx.get([f"t{i}" for i in range(6)] + list("abc"))
P = [(1, 0), (0, 1), (-1, -1)]
Q0 = [(-2, -1), (1, -1), (1, 2)]
cyclic = [(i, (i + 1) % 3, (i + 2) % 3) for i in range(3)]
E = [[int(i == j) for j in range(3)] for i in range(3)]
C = [tuple(x - y for x, y in zip(E[j], E[k])) for i, j, k in cyclic] + E


def division(poly, d):
    if isinstance(poly, fmpz_mpoly):
        v, w = divmod(poly, d)
        assert not w
        return v
    return poly / d


def outer_rows(T, m, g):
    M = [
        [sum(t * w[j] * w[k] for t, w in zip(T, C)) for k in range(3)] for j in range(3)
    ]
    adj = [
        [M[slot][u] * M[h][v] - M[slot][v] * M[h][u] for j, slot, h in cyclic]
        for i, u, v in cyclic
    ]
    U = dot(M[0], adj[0])

    def W(e, f):
        return sum(x * dot(row, f) for x, row in zip(e, adj))

    loads = [(0, 0)] * 6
    for i, p in zip(g, P):
        loads[i] = add(loads[i], p)
    base = loads[:]
    for i, j, k in cyclic:
        base[i] = add(base[i], loads[3 + j])
    b = [scale(t, v) for t, v in zip(T, base)]
    for t, i, p in zip(m, g, P):
        b[i] = add(b[i], scale(-t, p))
    y = [
        add(
            scale(U, p),
            scale(
                -1, tuple(sum(W(c, f) * r[h] for f, r in zip(C, b)) for h in range(2))
            ),
        )
        for c, p in zip(C, base)
    ]
    L = y[:3]
    starts = [add(v, scale(-U, o)) for v, o in zip(y, loads)]
    D = division(area(L[1], L[2]), U)
    Z = []
    legs = []
    for i, j, k in cyclic:
        v = y[3 + j]
        Z.append(-division(area(starts[i], v), U))
        legs.append((scale(-1, starts[i]), v, scale(-1, C[i]), E[j]))
    for i, p in zip(g, P):
        Z.append(-area(starts[i], p))
        legs.append((scale(-1, starts[i]), scale(U, p), scale(-1, C[i]), (0, 0, 0)))
        starts[i] = add(starts[i], scale(U, p))
    psi = []
    for h in range(2):
        for i in range(3):
            row = {
                1 << e: c[i] * z[h]
                for e, (c, z) in enumerate(zip(C[:5], y[:5]))
                if c[i]
            }
            for j, e in enumerate(g):
                row[1 << (5 + j)] = -C[e][i] * P[j][h]
            psi.append({k: v for k, v in row.items() if v})
    out = [{0: 1} for _ in range(7)]
    for k in range(7):
        for j, row in enumerate(psi):
            if j != k:
                out[k] = wedge(out[k], row)
    B = []
    curvature = []
    for i, j, k in cyclic:
        Om = {
            (1 << e) | (1 << f): W(C[e], C[f]) * (C[e][j] * C[f][k] - C[e][k] * C[f][j])
            for e, f in combinations(range(5), 2)
        }
        curvature.append(Om)
        B.append(division(wedge(Om, out[-1]).get(255, 0), T[5]))
    return U, adj, L, D, Z, legs, out, B, curvature


def rational(T, m, g):
    U, adj, L, D, Z, legs, out, B, curvature = outer_rows(T, m, g)
    sym = isinstance(U, fmpz_mpoly)
    main = [0, 0, 0]
    vertex = [0] * 7
    column = 0
    for q in Q0:
        X = [area(q, v) for v in L]
        J = add(scale(X[1], C[2]), scale(-X[2], C[1]))
        V = dot(B, J)
        H = tuple(dot(r, J) for r in adj)
        for i in range(3):
            main[i] += V * X[i] ** 2
        for i, (z, w, c, e) in enumerate(legs):
            local = add(scale(area(q, w), c), scale(-area(q, z), e))
            vertex[i] += V * dot(H, local)
        vertex[6] -= 3 * V * dot(H, J)
        c0 = 0
        for i in range(3):
            for k in range(6):
                slot = k % 3
                if i == slot:
                    continue
                r = {
                    1 << e: dot(H, c) * (J[i] * c[slot] - J[slot] * c[i])
                    for e, c in enumerate(C[:5])
                }
                c0 += (
                    (-1) ** k
                    * q[k // 3]
                    * wedge(wedge(curvature[i], r), out[k]).get(255, 0)
                )
        column += division(c0, T[5])
    if sym:
        main = [division(division(v, U), U) for v in main]
        vertex = [division(division(division(v, U), U), U) for v in vertex]
        column = division(division(column, U), U)
    else:
        main = [v / U**2 for v in main]
        vertex = [v / U**3 for v in vertex]
        column = column / U**2
    return U, D, Z, main, vertex, column


def numerical(T, m, A, u, g):
    U, D, Z, main, v, c = rational(T, m, g)
    w = [u[j] * u[k] for i, j, k in cyclic]
    W = prod(u)
    f = [w[j] * w[k] - w[i] * (w[j] + w[k]) - w[i] ** 2 for i, j, k in cyclic]
    b0 = dot(f, main) * D**2 * prod(Z)
    b1 = -A * W**2 * D**3 * prod(Z) * (sum(x / z for x, z in zip(v, Z + [D])))
    col = -A * W**2 * D**3 * prod(Z) * c
    return b0 + b1, col, U


gs = {
    11: (0, 0, 4),
    14: (0, 0, 3),
    17: (0, 4, 4),
    20: (0, 4, 5),
    22: (0, 3, 4),
    23: (0, 1, 3),
    24: (0, 1, 5),
    25: (0, 3, 3),
    26: (3, 3, 4),
    27: (3, 4, 5),
}


def edgelist(g):
    E = [(i, 3 + i) for i in range(3)] + [(j, k) for i, j, k in cyclic]
    paths = [
        [v, *[6 + h for h, z in enumerate(g) if z == i], w]
        for i, (v, w) in enumerate(E)
    ]
    tri = [(3 + j, 3 + k) for i, j, k in cyclic]
    return [e for p in paths for e in pairwise(p)] + tri


def direct(T, m, A, u, g):
    w = [u[j] * u[k] for i, j, k in cyclic]
    lengths = [T[i] - A * w[i] for i in range(3)] + list(T[3:])
    t = []
    for e, te in enumerate(lengths):
        pts = [0] + [x for x, j in zip(m, g) if j == e] + [te]
        t.extend(y - x for x, y in pairwise(pts))
    t.extend(A * x for x in u)
    E0 = edgelist(g)
    assert min(t) > 0 and all(x.denominator == 1 for x in t)
    total, _, col = reduced(E0, list(map(int, t)))
    a, b, U = numerical(T, m, A, u, g)
    jac = A**2
    assert b
    assert col * jac == A**15 * b and (total - col) * jac == A**15 * a
    assert U > 0


# Ordered mark positions measured from the tail. On a lead the upper
# endpoint is the physical resistance, stored in slot 6+e after integration.
def moment(poly, g):
    den = 1
    for j in [7, 8, 6] if g[1] == g[2] else [8, 6, 7]:
        h, poly = poly.integral(j)
        den *= int(h)
        e = g[j - 6]
        target = j + 1 if j < 8 and e == g[j - 5] else (e if e >= 3 else e + 6)
        if target != j:
            assert target < 6 or target == j + 1 or target < j
            poly = poly.compose(
                *[ctx.gens()[target if i == j else i] for i in range(9)]
            )
    return poly, den


def combine(*args):
    den = lcm(*(d for p, d in args))
    return sum(p * (den // d) for p, d in args), den


def integrated(g):
    T = ctx.gens()
    _U, D, Z, a, v, c = rational(T[:6], T[6:], g)
    zz = prod(Z)
    first = []
    for i, j, k in cyclic:
        if a[i]:
            p, d = moment(a[i] * zz * D**2, g)
            # Align the singled-out index with zero and order by lead powers.
            order = [(slot - i) % 3 + h for h in (0, 6, 3) for slot in range(3)]
            first.append((p.compose(*(T[slot] for slot in order)), d))
    if first:
        yield False, combine(*first)
    del first
    terms = [moment((v[6] + D * c) * zz * D**2, g)]
    if any(v[:6]):
        r = sum(v[j] * prod(Z[:j] + Z[j + 1 :]) for j in range(6))
        terms.append(moment(r * D**3, g))
        del r
    p, d = combine(*terms)
    yield True, (p.compose(*T[:3], *T[6:], *T[3:6]), d)


# Angular moments and the normalized perimeter polynomial.
def mod(q):
    return fmpq(int(q.numerator), int(q.denominator))


@cache
def outer(a):
    d = defaultdict(fmpq)
    for (i, j, k, h), v in ot.star(tuple(x + 1 for x in a), pole).items():
        d[i, j, k] += mod(v) * fmpq(2) ** h
    return {k: v for k, v in d.items() if v}


def seed(second):
    d = defaultdict(fmpq)
    rows = (
        [((3, 3, 3), -1)]
        if second
        else [((3, 2, 2), 1), ((2, 3, 2), -1), ((2, 2, 3), -1), ((1, 3, 3), -1)]
    )
    for beta, sign in rows:
        for (i, j, k, h), v in ot.star(beta, Fr(15 if second else 13, 2)).items():
            d[i - 2, j - 2, k - 2] += mod(v) * sign * fmpq(2) ** h
    return d


@cache
def triangle(powers, h):
    i, j, k = powers
    if not h:
        return tuple(mod(z) for z in ot._triangle(powers, 0))
    s = [fmpq(), fmpq()]
    for a, b, c, d in [
        (i, j, k, -1),
        (i + 1, j + 1, k, 1),
        (i + 1, j, k + 1, 1),
        (i, j + 1, k + 1, 1),
        (i + 1, j + 1, k + 1, -1),
    ]:
        z = triangle(tuple(sorted((a, b, c))), h - 1)
        for slot in range(2):
            s[slot] += d * z[slot]
    return tuple(s)


def angles(d, pole=pole):
    n = int(pole)
    scal = fmpq(2) ** (2 * n) / mod(gamma(pole)[0]) / mod(gamma(Fr(n))[0])
    ans = [fmpq(), fmpq()]
    for k, v in d.items():
        assert min(k) > -2 * pole
        t = triangle(tuple(sorted(x + 1 for x in k)), n - 1)
        for j in range(2):
            ans[j] += t[j] * v
    return tuple(x * scal for x in ans)


angular_ring = fmpz_mpoly_ctx.get(["u", "v", "w"])
X = angular_ring.gens()
SHIFT = 15
DS = 30720


def factors():
    out = []
    for second in range(2):
        terms = seed(second)
        assert all((v * DS).denominator == 1 for v in terms.values())
        d = {tuple(-i for i in k): int(v * DS) for k, v in terms.items() if v}
        out.append(angular_ring.from_dict(d))
    return out


seeds = factors()


@lru_cache(maxsize=8192)
def f(second, b, r):
    if not any(b):
        return seeds[second] * angular_ring.from_dict(
            {tuple(2 * i for i in r): prod(factorial(i) for i in r)}
        )
    i = b.index(max(b))
    a = tuple(x - int(i == j) for j, x in enumerate(b))
    z = f(second, a, r)
    p = z * (7 + 2 * second + 2 * sum(r) + 2 * sum(a))
    for j in range(3):
        m = z.derivative(j) * X[j]
        p -= m
        if j == i:
            p += 2 * X[j] * m
    return X[i] * p


@cache
def outerpoly(a):
    k = outer(a)
    den = lcm(*(int(z.denominator) for z in k.values()))
    return angular_ring.from_dict(
        {tuple(SHIFT - x for x in e): int(z * den) for e, z in k.items() if z}
    ), den


# The variables are inverse side lengths. All inner polynomials include
# the factors 4**sum(b) and DS, with denominator restored only at the end.
def evaluate(second, pair):
    p, d = pair
    m = 0
    aset = set()
    for raw, _ in p.terms():
        k = tuple(map(int, raw))
        assert sum(k) == 40 - int(second)
        aset.add(k[6:])
        m = max(m, sum(k[:3]))
    den = lcm(*(outerpoly(a)[1] for a in aset))
    scaled = {a: x * (den // q) for a in aset for x, q in [outerpoly(a)]}
    degree = {a: tuple(map(int, v.degrees())) for a, v in scaled.items()}
    total = angular_ring.constant(0)
    parts = []

    def emit():
        if parts:
            total.iadd(sum(parts))
        parts.clear()

    for key, group in groupby(p.terms(), lambda x: x[0][:6]):
        key = tuple(map(int, key))
        b, r = key[:3], key[3:]
        z = f(second, b, r)
        sizes = tuple(map(int, z.degrees()))
        y = angular_ring.constant(0)
        for raw, v in group:
            a = tuple(map(int, raw[6:]))
            assert all(i + j - SHIFT < 31 for i, j in zip(sizes, degree[a]))
            y.iadd(scaled[a] * v)
        if not y:
            continue
        w = (z * y) * 4 ** (m - sum(b))
        while parts and len(parts[-1]) <= len(w):
            w += parts.pop()
        if w:
            parts.append(w)
    emit()
    denom = d * den * DS * 4**m
    values = {
        tuple(SHIFT - int(i) for i in k): fmpq(v, denom) for k, v in total.terms() if v
    }
    return len(p), angles(values)


# Compare a shifted moment to the expansion into ordinary prism stars.
def simple(s, b, a, r):
    z = f(s, b, r) * outerpoly(a)[0]
    d = DS * 4 ** sum(b) * outerpoly(a)[1]
    return angles({tuple(SHIFT - int(i) for i in k): fmpq(v, d) for k, v in z.terms()})


def reference(s, b, a, r):
    d = defaultdict(int)
    for beta, sign in (
        [((3, 3, 3), -1)]
        if s
        else [((3, 2, 2), 1), ((2, 3, 2), -1), ((2, 2, 3), -1), ((1, 3, 3), -1)]
    ):
        for m in product(*(range(x + 1) for x in b)):
            h = (8 if s else 9) - sum(m)
            assert h >= 0
            for x in range(h + 1):
                for y in range(h + 1 - x):
                    n = (x, y, h - x - y)
                    p = tuple(beta[i] + sum(m) - m[i] + n[i] for i in range(3))
                    q = tuple(r[i] + b[i] - m[i] + 1 for i in [2, 1, 0])
                    w = (
                        sign
                        * prod(comb(x, k) for x, k in zip(b, m))
                        * comb(h, x)
                        * comb(h - x, y)
                    )
                    d[p, q] += w
    z = [fmpq(), fmpq()]
    ns = 0
    for (p, q), w in d.items():
        if not w:
            continue
        ns += 1
        vals = ot._position_integral((p, tuple(x + 1 for x in a)), q, pole)
        for i, v in enumerate(vals):
            z[i] += mod(v) * w
    print("unshifted prism periods", ns)
    return tuple(z)


def controls():
    for s, b, a, r in [
        (0, (1, 1, 0), (11, 11, 11), (2, 1, 2)),
        (1, (0, 1, 2), (11, 11, 11), (1, 2, 0)),
    ]:
        assert sum((*b, *a, *r)) == 40 - s
        t = simple(s, b, a, r)
        assert t == reference(s, b, a, r)
        print("shifted control", s, *t)


def verify():
    old = census()
    assert {
        k
        for k, (graph, _, _) in enumerate(old)
        if k >= 10 and any(nx.triangles(nx.Graph(graph).subgraph(range(6))).values())
    } == set(gs)
    for k, g in gs.items():
        assert nx.is_isomorphic(nx.MultiGraph(edgelist(g)), old[k][0])
        for j in range(3):
            u = [Fr(1, 6), Fr(1, 3), Fr(1, 2)]
            u = u[j:] + u[:j]
            direct(
                list(map(Fr, [53 + j, 44, 59, 41, 42, 63])),
                list(map(Fr, [3, 8, 17])),
                Fr(36 * (j + 1)),
                u,
                g,
            )
    print("separate vertex and column controls", 3 * len(gs))
    print("class | aut | first, second monomials | pi^2, pi^4")
    sums = [fmpq(), fmpq()]
    n = 0
    for k, g in gs.items():
        div = aut(old[k][0])
        counts = [0, 0]
        ans = [fmpq(), fmpq()]
        for second, pair in integrated(g):
            count, values = evaluate(second, pair)
            counts[int(second)] = count
            for j, v in enumerate(values):
                ans[j] += v / (4 * div)
            del pair
        for j, v in enumerate(ans):
            sums[j] += v
        n += sum(counts)
        print(k, div, *counts, *ans, flush=True)
    print("total monomials", n)
    print("prism subtotal", *sums)
    sums[0] -= fmpq(477892413178422802559, 27527330175232816155427200000000)
    sums[1] += fmpq(5478441360177767, 3284284445253169053696000000)
    print("twenty classes", *sums)


if __name__ == "__main__":
    assert __debug__
    controls()
    verify()
