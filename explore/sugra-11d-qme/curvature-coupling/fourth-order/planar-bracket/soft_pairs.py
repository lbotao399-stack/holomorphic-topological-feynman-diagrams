"""Physical cubic soft integrals on the three cores with two paired marks.

The optional first argument specifies the repository root.
"""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, groupby, pairwise, permutations, product
from math import factorial, lcm, prod
from pathlib import Path

import networkx as nx
from flint import fmpq, fmpz_mat, fmpz_mpoly, fmpz_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from soft_core import (
    Graph,
    Soft,
    exact,
    graphs,
    multiply,
    period,
    pole,
    sign,
)
from soft_core import odd_three_point as ot
from soft_prism import angles, angular_ring

shuffle = {32: 1, 35: 1, 42: -1}

ctx = fmpz_mpoly_ctx.get([f"r{i}" for i in range(9)] + list("b"))
q0 = [(-2, -1), (1, -1), (1, 2)]


def div(a, b):
    if isinstance(a, fmpz_mpoly):
        r, s = divmod(a, b)
        assert not s
        return r
    else:
        return a / b


def align(i, T, b):
    chains = graphs[i]["chains"]
    e, f = [j for j, c in enumerate(chains) if len(c) == 4]
    E = [(x[0], x[-1]) for x in chains]
    G = Graph(6, E)
    C = G.cycle_matrix()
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

    def route():
        D = nx.Graph(E)
        s = nx.shortest_path(D, E[e][1], E[f][1])
        return [
            int(v in set(pairwise(s))) - int(v[::-1] in set(pairwise(s))) for v in E
        ]

    s = route()
    B = [T[f] * W(k, f) for k in range(9)]
    D = [T[e] * W(k, e) for k in range(9)]
    A = [
        U * y - sum(W(k, index) * T[index] * z for index, z in enumerate(s)) - D[k] * b
        for k, y in enumerate(s)
    ]

    def pair(h, other, v=None):
        def a(k):
            return A[k] + U * int(E[k][1] == v) * (int(k == e) - int(k == f))

        sg = (1 if E[h][1] == v else -1) * (1 if E[other][1] == v else -1)
        return (
            sg * div(B[h] * a(other) - a(h) * B[other], U),
            sg * div(D[h] * a(other) - a(h) * D[other], U),
            sg * div(D[h] * B[other] - B[h] * D[other], U),
        )

    Z = [pair(*[k for k, xy in enumerate(E) if v in xy][:2], v) for v in range(6)]

    def minor(J):
        return int(fmpz_mat([[r[j] for j in J] for r in C]).det())

    cores = [0, 0, 0]
    for pick in combinations([x for x in range(9) if x != e], 4):
        if f not in pick:
            continue
        H = tuple(x for x in range(9) if x != e and x not in pick)
        m = minor(pick)
        if not m:
            continue
        i1, i2, i3, i4 = pick
        pf = (
            sign((e,) + pick + H)
            * m
            * (W(i1, i2) * W(i3, i4) + W(i1, i3) * W(i2, i4) + W(i1, i4) * W(i2, i3))
        )
        a0, a1, a2, a3 = H
        for w1, w2, w3, w4, sg in [(a0, a1, a2, a3, 1), (a0, a2, a1, a3, -1)]:
            sg *= minor((e, f, w1, w2)) * minor((e, f, w3, w4))
            if not sg:
                continue
            p, q = pair(w1, w3), pair(w2, w4)
            for t in range(3):
                z = p[0] * q[t]
                if t:
                    z += p[t] * q[0]
                cores[t] += sg * pf * z
    cores = [div(x, U * T[e]) for x in cores]
    if isinstance(b, fmpz_mpoly):
        for z in Z:
            assert z[0].derivative(9) == z[2]
        assert cores[0].derivative(9) == cores[2]
    return U, T[e], T[f], cores, Z, (A[e], A[f], B[e], B[f], D[e], D[f])


def test(i):
    T = list(map(F, [7, 10, 13, 15, 20, 22, 26, 29, 32]))
    e, f = [j for j, c in enumerate(graphs[i]["chains"]) if len(c) == 4]
    T[e] = F(35)
    T[f] = F(42)
    a, b, c, d = F(5, 7), F(2, 7), F(5, 6), F(1, 3)
    t = []
    for j, R in enumerate(T):
        if j in [e, f]:
            x, y = (a, b) if j == e else (c, d)
            t.extend([R * (1 - x), R * (x - y), R * y])
        else:
            t.append(R)
    assert all(x.denominator == 1 for x in t)
    obj = Soft(i, list(map(int, t)))
    U, _Te, _Tf, (G, H, J), Z, (Ae, Af, Be, Bf, De, Df) = align(i, T, b)
    for q, r in q0:

        def factors(n, q=q, r=r):
            p = [(n * q, n * r), (1 - n * q, -n * r), (0, 1), (-1, -1)]
            return obj.factors(obj.flow(p))

        (_b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = map(
            factors, (0, 1, -1, 2, -2)
        )
        y = c - d
        x = a - b
        g1 = exact(8 * (b1 - bm) - b2 + bn, 12)
        g2 = exact(16 * (b1 + bm) - b2 - bn, 24)
        gg1 = r * y**2 * G
        gg2 = r * x * y * (r * H + (d * r + y * q) * J)
        assert (
            obj.shuffle == shuffle[i] and U == obj.U and g1 == gg1 and g2 == gg2 and g1
        )
        A = [y * z[0] for z in Z] + [0, -y * Be, -Af - d * Bf, Af + c * Bf - U]
        D = [x * (r * z[1] + (d * r + y * q) * z[2]) for z in Z] + [
            -(Ae + d * Be) * r - y * Be * q,
            (Ae + d * Be + U - x * De) * r + y * Be * q,
            x * Df * q,
            -x * Df * (q - r),
        ]
        assert A == z0 and [w - v for w, v in zip(z1, z0)] == D, (
            A,
            z0,
            D,
            [w - v for w, v in zip(z1, z0)],
        )


L = fmpz_mpoly_ctx.get(("A", "F", "B", "C", "D", "E", "U", "a", "b", "c", "d"))
gen = L.gens()
A, Ft, B, C, D, E, U, a, b, c, d = gen


@cache
def formula(u):
    x = a - b
    y = c - d
    r0 = rp = r1 = 0
    for q, r in q0:
        chi = d * r + y * q
        soft = -(r * (A - b * D + u * U) + chi * B)
        Z = [-y * B, -Ft + b * E - d * C, Ft - b * E + c * C - U]
        dz = [
            r * (A - b * D + (1 - u) * U - x * D) + chi * B,
            x * E * q,
            x * E * (r - q),
        ]
        M = prod(Z)
        T = sum(z * prod(Z[:j] + Z[j + 1 :]) for j, z in enumerate(dz))
        r0 += r * soft * y**8 * (T + 4 * (2 * q - r) * M)
        rp += r * soft * x * y**7 * chi * M
        r1 += r * soft * x * y**7 * r * M
    return r0, rp, r1


def moment(A, B, u):
    if u:
        return F(1, (A + 1) * (A + B + 2))
    return F(1, (B + 1) * (A + B + 2))


@cache
def assemble():
    fs = defaultdict(F)
    for u in [0, 1]:
        for w, p in enumerate(formula(u)):
            for raw, y in p.terms():
                *key, i, j, k, h = map(int, raw)
                for m in range(9 if w == 0 else 8):
                    fac = moment(i, j + m, u) * F(int(y), (h + 1) * (k + h + 2))
                    if w == 1:
                        fs[0, m + 1, tuple(key)] += (m + 1) * fac
                    else:
                        fs[w // 2, m, tuple(key)] += fac
    den = lcm(*(v.denominator for v in fs.values()))
    return {k: int(v * den) for k, v in fs.items() if v}, den


def base(i, T=None):
    if T is None:
        T = ctx.gens()
    U, Te, Tf, (G, H, _J), Z, V = align(i, T[:9], T[9])
    P = G
    R = H
    for v, (x, y, z) in enumerate(Z):
        R = R * x + P * y
        P = P * x
    return (*[x.subs({"b": 0}) for x in V], U), P, R, Te, Tf


@cache
def group_weights():
    fs, den = assemble()
    keys = sorted({k for w, m, k in fs})
    return [
        (
            k,
            tuple(fs.get((0, m, k), 0) for m in range(9)),
            tuple(fs.get((1, m, k), 0) for m in range(8)),
        )
        for k in keys
    ], den


def split(f, j):
    v = ctx.gens()[j]
    out = []
    while f:
        p = f.subs({j: 0})
        out.append(p)
        f = div(f - p, v)
    return out


CTX = fmpz_mpoly_ctx.get(["b1", "b2", "a1", "a2", "c1", "c2", "c3"])


def edges(i):
    e, f = [j for j, c in enumerate(graphs[i]["chains"]) if len(c) == 4]
    A, B, C = (
        [(0, 3, 4), (1, 5, 7), (2, 6, 8)]
        if i == 42
        else [(1, 2, 5), (4, 3, 8), (0, 6, 7)]
    )
    assert e == A[0] and f in B
    order = [j for j in B if j != f] + list(A[1:]) + list(C)
    return e, f, A, B, C, order


def data(i):
    _e, f, _A, _B, _C, order = edges(i)
    V, P, R, _Te, Tf = base(i)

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
    pp = split(div(P, Tf**8), 9)
    assert all(x == x.subs({f: 0}) for x in pp)
    pp = list(map(reorder, pp))
    rr = [separate(p) for p in split(div(R, Tf**7), 9)]
    assert len(pp) == 9 and len(rr) == 8
    weight, d = group_weights()
    records = defaultdict(lambda: [0] * 25)
    for key, w, z in weight:
        choices = []
        for k, v in enumerate(key):
            for _ in range(v):
                choices.append([j for j in [2 * k, 2 * k + 1] if vv[j]])
        for selection in product(*choices):
            off = sum(j % 2 for j in selection)
            row = tuple(sorted(selection, key=lambda j: (len(vv[j]), j)))
            for slot, ww, sz in [(8, w, 0), (7, z, 9), (8, z, 17)]:
                r = records[slot + off, row]
                for j, x in enumerate(ww):
                    r[j + sz] += x
    vals = pp + [p for p, q in rr] + [q for p, q in rr]
    assert {h for (h, k), v in records.items() if any(v)} == set(range(8, 13))
    return vals, vv, records, d


def compute(src, s):
    vals, vv, records, _d = src
    tree = {}
    for (slot, row), v in records.items():
        if slot != s or not any(v):
            continue
        node = tree
        for j in row:
            node = node.setdefault(j, {})
        node[None] = v

    def ev(node):
        if None in node:
            return sum(x * t for x, t in zip(node[None], vals) if x)
        ans = CTX.constant(0)
        for j, h in node.items():
            part = ev(h)
            if part:
                ans.iadd(vv[j] * part)
        return ans

    z = ev(tree)
    assert max(z.degrees()) <= 12
    return z


shift = 16


@cache
def star(isK, b, pole=pole):
    shift = int(pole) + 1
    t = tuple(pole - x for x in b) if isK else b
    rows = ot.star(t, pole)
    z = defaultdict(F)
    for (i, j, k, h), w in rows.items():
        z[shift - i, shift - j, shift - k] += w * F(2) ** h
    den = lcm(*(w.denominator for w in z.values()))
    return angular_ring.from_dict({k: int(v * den) for k, v in z.items() if v}), den


@cache
def table():
    q = 1
    d = {}
    for a in range(1, 16):
        for b, c in product(range(1, 12), repeat=2):
            if a + b + c <= 15:
                continue
            v, r = star(False, (a, b, c))
            q = lcm(q, r)
            d[a, b, c] = v, r
    dd = {k: v * (q // r) for k, (v, r) in d.items()}
    return dd, {k: tuple(map(int, x.degrees())) for k, x in dd.items()}, q


def gaussian(i, s, z, minimum=3):
    # Prism stars and three direct powers.
    _e, f, _A, B0, _C, _order = edges(i)
    pos = B0.index(f)
    values, degree, q = table()
    total = angular_ring.constant(0)
    fact = tuple(factorial(x) for x in range(15))
    for pair, group in groupby(z.terms(), lambda r: r[0][:2]):
        pair = tuple(int(t) + 1 for t in pair)
        pair = pair[:pos] + (s + 3,) + pair[pos:]
        if pair in values:
            B = values[pair]
            bs = degree[pair]
        else:
            B, d = star(False, pair)
            assert q % d == 0
            B = B * (q // d)
            bs = tuple(map(int, B.degrees()))
        outer = angular_ring.constant(0)
        for key, cell in groupby(group, lambda r: r[0][2:4]):
            x, y = map(int, key)
            pieces = {}
            for raw, v in cell:
                u, w, h = map(int, raw[4:])
                marked = 49 - s - sum(map(int, raw))
                assert minimum <= marked + 3 <= 15
                a = marked + 3
                if a not in pieces:
                    pieces[a] = {}
                powers = 2 * h + 2, 2 * w + 2, 2 * u + 2
                pieces[a][powers] = v * (fact[u] * fact[w] * fact[h])
            for a, p in pieces.items():
                k = (a, x + 1, y + 1)
                p = angular_ring.from_dict(p)
                assert all(
                    t + r + h < 2 * shift + 31
                    for t, r, h in zip(degree[k], bs, p.degrees())
                )
                outer.iadd(values[k] * p)
        total.iadd(B * outer)
    return angles(
        {tuple(2 * shift - int(j) for j in k): fmpq(v, q * q) for k, v in total.terms()}
    )


@cache
def J(k):
    r, d = star(True, k)
    return r, d, tuple(map(int, r.degrees()))


def angular(s, z):
    rows = {}
    for raw, c in z.terms():
        i, j, k, h0, x, y, w = map(int, raw)
        a = 52 - s - i - j - k - h0 - x - y - w
        A = (a, k + 1, h0 + 1)
        B = (i + 1, s + 3, j + 1)
        C = (x + 1, y + 1, w + 1)
        u, v, h = sum(A), sum(B), sum(C)
        assert 3 <= a <= 15 and max(u, v, h) < 31
        low = min(u, v, h)
        if low <= 15:
            p, q, r = a + i + x + 2, s + k + y + 5, h0 + j + w + 3
            if min(p, q, r) > low:
                A, B, C = (
                    (a, i + 1, x + 1),
                    (k + 1, s + 3, y + 1),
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
        if B not in rows:
            rows[B] = {}
        m = rows[B]
        if A not in m:
            m[A] = []
        m[A].append((C, int(c)))
    del z
    keys = {a for row in rows.values() for a in row}
    keys.update(c for row in rows.values() for cells in row.values() for c, v in cells)
    den = lcm(*(J(k)[1] for k in keys))
    outerden = lcm(*(J(k)[1] for k in rows))

    def scaleJ(k):
        v, d, _ = J(k)
        return v * (den // d)

    linear = {k: scaleJ(k) for k in keys}
    parts = []
    for B, row in rows.items():
        x, d, bs = J(B)
        mix = angular_ring.constant(0)
        for A, cells in row.items():
            z = angular_ring.constant(0)
            for C, w in cells:
                z.iadd(linear[C] * w)
            if not z:
                continue
            assert all(
                h + j + k < 3 * shift + 31 for h, j, k in zip(bs, J(A)[2], z.degrees())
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


def choices(k, T, a, b, c, d):
    e, f = [j for j, p in enumerate(graphs[k]["chains"]) if len(p) == 4]
    t = []
    for j, R in enumerate(T):
        if j in [e, f]:
            s, r = (max(a, b), min(a, b)) if j == e else (c, d)
            t.extend((R * (1 - s), R * (s - r), R * r))
        else:
            t.append(R)
    assert all(x.denominator == 1 for x in t)
    obj = Soft(k, list(map(int, t)))
    u = int(a < b)
    lhs = 0
    for perm in permutations(range(4)):
        if perm[u] != 0:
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
        for i, v in enumerate(z0):
            pol = multiply(pol, [v, z1[i] - v], 3)
        lhs += sign(perm) * pol[3]
    U, _Te, _Tf, (p, r, pp), Z, _V = align(k, T, b)
    for v, w, z in Z:
        p, r, pp = p * v, r * v + p * w, pp * v + p * z

    def ev(poly, point):
        return sum(
            int(x) * prod(z ** int(h) for h, z in zip(key, point))
            for key, x in poly.terms()
        )

    v = [*align(k, T, F(0))[-1], U]
    fs = formula(u)
    inner = [ev(p, [*v, a, b, c, d]) for p in fs]

    assert lhs == 2 * (inner[0] * p + inner[1] * pp + inner[2] * r)
    assert obj.shuffle == shuffle[k]


def direct(k):
    test(k)
    E = [edge for p in graphs[k]["chains"] for edge in pairwise(p)]
    g = nx.Graph(E)
    maps = [
        tuple(q[j] for j in range(6, 10))
        for q in nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter()
    ]
    assert len(maps) == graphs[k]["aut"] and (8, 9, 6, 7) in maps
    e, f, *_ = edges(k)
    T = list(map(F, [2, 3, 5, 7, 11, 13, 17, 19, 23]))
    T[e] = F(7)
    T[f] = F(9)
    for a, b in [(5, 2), (2, 5)]:
        choices(k, T, F(a, 7), F(b, 7), F(7, 9), F(2, 9))


def reference(i, T):
    # Multiply before taking the four fractional moments, independently of
    # group_weights and the T_f split. Recover P and R by exact interpolation.
    from flint import fmpq_poly

    rows = []
    for x in range(9):
        _, _, _, (p, r, _), Z, _ = align(i, list(map(F, T)), F(x))
        for y, v, _ in Z:
            p, r = p * y, r * y + p * v
        assert p.denominator == r.denominator == 1
        rows.append((int(p), int(r)))
    polys = []
    for values in zip(*rows):
        poly = fmpq_poly([])
        for x, v in enumerate(values):
            term = fmpq_poly([v])
            for y in range(9):
                if y != x:
                    term = term * fmpq_poly([-y, 1]) / (x - y)
            poly += term
        assert all(w.denominator == 1 for w in poly.coeffs())
        polys.append(sum(int(w) * b**j for j, w in enumerate(poly.coeffs())))
    assert polys[0].degrees()[8] == 8 and polys[1].degrees()[8] <= 7
    numerator = F(0)
    U0, _, _, _, _, v = align(i, list(map(F, T)), F(0))
    point = {j: int(w) for j, w in enumerate((*v, U0))}
    assert all(w.denominator == 1 for w in (*v, U0))
    for u in [0, 1]:
        poly = sum(
            h.subs(point) * p
            for h, p in zip(formula(u), [polys[0], polys[0].derivative(8), polys[1]])
        )
        for raw, w in poly.terms():
            j, k, m, n = map(int, raw[-4:])
            numerator += F(
                int(w), (j + k + 2) * ((j if u else k) + 1) * (n + 1) * (m + n + 2)
            )
    return numerator


def scalar(i):
    _e, f, A, B, C, order = edges(i)
    alpha = [0] * 9
    for js, vs in zip([A, B, C], [(6, 8, 8), (4, 11, 4), (6, 7, 8)]):
        for j, v in zip(js, vs):
            alpha[j] = v
    if f == B[0]:
        alpha[B[0]], alpha[B[1]] = alpha[B[1]], alpha[B[0]]
    assert sum(alpha) == 62 and alpha[f] == 11
    unit = CTX.from_dict({tuple(alpha[j] - 1 for j in order): 1})
    p = angular(8, unit) if i == 42 else gaussian(i, 8, unit)
    for x, y in zip(p, period(i, tuple(alpha))):
        assert x == fmpq(y.numerator, y.denominator)
    print("scalar control", i, *alpha)


def evaluate(i):
    src = data(i)
    e, f, _A, _B, _C, order = edges(i)
    T = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    T[e] = 1
    value = reference(i, T)
    control = 0
    val = [fmpq(), fmpq()]
    count = 0
    for j in range(8, 13):
        z = compute(src, j)
        control += int(z(*(T[k] for k in order))) * T[f] ** j
        a = angular(j, z) if i == 42 else gaussian(i, j, z)
        den = src[-1] * graphs[i]["aut"] * shuffle[i]
        val = [x + y / den for x, y in zip(val, a)]
        count += len(z)
        print("bin", i, j, len(z), flush=True)
        del z
    assert value == F(control, src[-1])
    print("graph", i, "aut", graphs[i]["aut"], "monomials", count, *val, flush=True)
    return val, count


if __name__ == "__main__":
    assert __debug__
    groups, den = group_weights()
    assert (
        len(groups) == 81
        and den == 19978358400
        and all(sum(k) == 4 for k, p, r in groups)
    )
    print("quartic weights", len(groups), "denominator", den)
    for k in shuffle:
        direct(k)
        scalar(k)
    print(
        "bare and area controls",
        3 * len(shuffle),
        "alternating controls",
        2 * len(shuffle),
    )
    counts = 0
    total = [fmpq(), fmpq()]
    for i in shuffle:
        val, n = evaluate(i)
        counts += n
        total = [x + y for x, y in zip(total, val)]
    print("monomials", counts)
    print("paired subtotal", *total)
    total[0] += fmpq(
        387297592632128176568966686977761, 200991550017843173491451128419840000000
    )
    total[1] -= fmpq(7090906904929251208846012663, 36319036206489892764801564672000000)
    print("86 slots", *total)
