"""Integrate cubic soft class 33 on the bipartite core.

The optional first argument specifies the repository root.
"""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, groupby, permutations
from math import lcm, prod
from pathlib import Path

from flint import fmpq, fmpz_mat, fmpz_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from soft_core import Graph, Soft, exact, graphs, period, sign
from soft_pairs import J as star
from soft_pairs import angles, angular_ring, div, q0, shift
from soft_sites import aut, census


# Match all coordinate monomials in the eight-column determinant.
def nc(start, stop):
    if start == stop:
        yield ()
        return
    for j in range(start + 1, stop, 2):
        for a in nc(start + 1, j):
            for b in nc(j + 1, stop):
                yield ((start, j),) + a + b


pairs = list(nc(0, 8))


@cache
def points():
    J = list(combinations(range(8), 4))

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
def coeff(C, cols):
    def minor(pick):
        return int(fmpz_mat([[r[cols[u]] for u in pick] for r in C]).det())

    def elem(J):
        K = tuple(i for i in range(8) if i not in J)
        return sign(J + K) * minor(J) * minor(K)

    tests, rows = points()
    values = [elem(J) for J in tests]
    w = tuple(sum(x * y for x, y in zip(row, values)) for row in rows)
    for J in combinations(range(8), 4):
        assert elem(J) == sum(
            t * prod(int(i in J) - int(j in J) for i, j in row)
            for row, t in zip(pairs, w)
        )
    return w


def geo(i, T):
    E = [(x[0], x[-1]) for x in graphs[i]["chains"]]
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

    def minor(J):
        return int(fmpz_mat([[r[j] for j in J] for r in C]).det())

    def terms(edge, pivot):
        for pick in combinations([x for x in range(9) if x != pivot], 4):
            H = tuple(x for x in range(9) if x not in pick and x != pivot)
            m = minor(pick)
            if not m:
                continue
            i1, i2, i3, i4 = pick
            pf = (
                sign((pivot,) + pick + H)
                * m
                * (
                    W(i1, i2) * W(i3, i4)
                    + W(i1, i3) * W(i2, i4)
                    + W(i1, i4) * W(i2, i3)
                )
            )
            if not pf:
                continue
            weights = coeff(C, tuple(edge) + H)
            for n, pp in zip(weights, pairs):
                if not n:
                    continue
                actual = tuple(
                    (s if s < 4 else H[s - 4] + 4, t if t < 4 else H[t - 4] + 4)
                    for s, t in pp
                )
                yield n * pf, actual

    return E, C, U, W, terms


ring = fmpz_mpoly_ctx.get([f"T{i}" for i in range(9)] + ["x", "y", "z"])


def data(T, X, twice=1):
    E, _C, U, W, terms = geo(45, T)
    hard = [(1, 0), (0, 1), (-1, -1)]

    @cache
    def A(i):
        return W(i, 0) * X[0] - W(i, 2) * X[2]

    @cache
    def B(i):
        return W(i, 1) * X[1] - W(i, 2) * X[2]

    @cache
    def L(i):
        return 2 * (T[0] - X[0]) * W(i, 0) + (2 - twice) * T[3] * W(i, 3)

    @cache
    def Y(i, j):
        return div(A(i) * B(j) - B(i) * A(j), U)

    Z = []
    for v in range(6):
        i, j = [k for k, t in enumerate(E) if v in t][:2]

        def flag(i, v=v):
            sg = 1 if E[i][1] == v else -1
            if not v:
                return -A(i) + hard[i][0] * U, -B(i) + hard[i][1] * U
            return sg * A(i), sg * B(i)

        a, b = flag(i)
        c, d = flag(j)
        Z.append(div(a * d - b * c, U))
    for i, (a, b) in enumerate(hard):
        Z.append(a * B(i) - b * A(i))
    terms0 = list(terms((0, 1, 2, 3), 0))

    def eval(q, r):
        @cache
        def bracket(i, j):
            if j <= 3:
                a, b = hard[i]
                c, d = hard[j] if j != 3 else (q, r)
                return a * d - b * c, -2 * (q * d - r * c) * int(i == 0)
            if i < 4:
                a, b = hard[i] if i != 3 else (q, r)
                return a * B(j - 4) - b * A(j - 4), L(j - 4) * (
                    a * r - b * q
                ) + 2 * int(i == 0) * (r * A(j - 4) - q * B(j - 4))
            i -= 4
            j -= 4
            return Y(i, j), div(
                (r * A(i) - q * B(i)) * L(j) - L(i) * (r * A(j) - q * B(j)), U
            )

        G = H = 0
        for w, pair in terms0:
            degree = sum(i >= 4 for i, j in pair)
            assert degree >= 1
            s, t = 1, 0
            for i, j in pair:
                x, y = bracket(i, j)
                s, t = s * x, s * y + t * x
            if degree == 2:
                s *= U
                t *= U
            G += w * s
            H += w * t
        assert G == 0
        return div(H, U**2 * T[0]), q * B(3) - r * A(3)

    return eval, Z


def test():
    t = list(range(1, 14))
    T = [F(t[2 * i] + t[2 * i + 1]) for i in range(4)] + list(map(F, t[8:]))
    X = list(map(F, t[:6:2]))
    obj = Soft(45, t)
    ev, Z = data(T, X, 2 * F(t[7], T[3]))
    for q, r in q0:

        def factors(h, q=q, r=r):
            p = [(1 - h * q, -h * r), (0, 1), (-1, -1), (h * q, h * r)]
            return obj.factors(obj.flow(p))

        (_b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = map(
            factors, (0, 1, -1, 2, -2)
        )
        x = exact(8 * (b1 - bm) - b2 + bn, 12)
        y = exact(16 * (b1 + bm) - b2 - bn, 24)
        v, S = ev(q, r)
        assert x == 0 and 2 * y == v and v and obj.shuffle == -1
        assert Z == z0[:-1] and S == z1[-1]


def direct(t):
    obj = Soft(45, t)
    T = [F(t[2 * i] + t[2 * i + 1]) for i in range(4)] + list(map(F, t[8:]))
    X = list(map(F, t[:6:2]))
    ev, Z = data(T, X, 2 * F(t[7], T[3]))
    rhs = sum(prod(ev(q, r)) for q, r in q0) * prod(Z)
    lhs = 0
    for perm in permutations(range(4)):
        if perm[-1] != 0:
            continue
        vals = []
        for tau in [0, 1, -1, 2, -2]:
            p = [(-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1)]
            vals.append(obj.factors(obj.flow([p[j] for j in perm])))
        (_b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = vals
        x = exact(8 * (b1 - bm) - b2 + bn, 12)
        y = exact(16 * (b1 + bm) - b2 - bn, 24)
        assert x == 0 and not z0[-1]
        lhs += obj.shuffle * sign(perm) * y * z1[-1] * prod(z0[:-1])
    assert lhs == rhs and lhs


def setup():
    V = ring.gens()
    T = V[:9]
    X = V[9:]
    H = X[0] * X[1] + X[1] * X[2] + X[2] * X[0]
    ev, Z = data(T, X)
    main = 0
    for q, r in q0:
        v, S = ev(q, r)
        assert not v % H
        main += v * S
    G = div(main, H)
    outer = prod(div(x, H) for x in Z[1:6])
    assert all(h.degrees()[j] == 0 for h in [outer] for j in (0, 1, 2, 9, 10, 11))
    return G, Z[0], Z[6:], H, outer


small = fmpz_mpoly_ctx.get([f"z{i}" for i in range(8)])
out = fmpz_mpoly_ctx.get([f"c{i}" for i in range(6)])


def order():
    return [0, 1, 2, 3, 5, 6, 4, 7, 8]


def project(p):
    return p.compose(
        *(
            small.gens()[order().index(i)] if i < 8 else small.constant(1)
            for i in range(12)
        )
    )


def pack(p):
    def rec(q, j, idx):
        if j == 12:
            yield idx, project(q)
            return
        off = 0
        while q:
            w = q.subs({j: 0})
            if w:
                yield from rec(w, j + 1, idx + (off,))
            q = div(q - w, ring.gens()[j])
            off += 1

    return dict(rec(p, 9, ()))


def merge(a, b):
    s = {}
    for k, u in a.items():
        for j, v in b.items():
            p = tuple(x + y for x, y in zip(k, j))
            if p not in s:
                s[p] = small.constant(0)
            s[p].iadd(u * v)
    return s


def moments(G, Y, M, H, W):
    first = pack(G)
    for m in M:
        first = merge(first, pack(m))
    P = merge(first, pack(Y))
    print(
        "residual coefficients",
        len(P),
        "monomials",
        sum(map(len, P.values())),
        flush=True,
    )
    weights = defaultdict(dict)
    d = 1
    for k, p in P.items():
        for r, v in (H**6).terms():
            t = tuple(x + int(y) for x, y in zip(k, r[9:]))
            c = F(int(v), prod(i + 1 for i in t))
            weights[k][t + (0, 0, 0, 0, 0)] = c
            d = lcm(d, c.denominator)
    values = small.constant(0)
    for k, p in P.items():
        h = small.from_dict({t: int(c * d) for t, c in weights[k].items()})
        values.iadd(h * p)
    return values, d, W


def group(values, W):
    rows = {}
    for k, entries in groupby(values.terms(), lambda r: r[0][:3]):
        n = tuple(map(int, k))
        rank = sorted(range(3), key=lambda j: n[j])
        s = tuple(n[r] for r in rank)
        poly = {}
        for raw, c in entries:
            a, b, d, e, f = map(int, raw[3:])
            h = 39 - sum(n) - a - b - d - e - f
            assert h >= 0
            v = (a + 1, b, d, e, f, h)
            key = tuple(v[r] for r in rank) + tuple(v[r + 3] for r in rank)
            poly[key] = int(c) * sign(rank)
        if s not in rows:
            rows[s] = out.constant(0)
        rows[s].iadd(out.from_dict(poly))
    outer = W.compose(
        *(
            out.gens()[order().index(i) - 3] if 3 <= i < 9 else out.constant(1)
            for i in range(12)
        )
    )
    for r in permutations(range(3)):
        assert (
            outer.compose(*(out.gens()[j] for j in (*r, *(x + 3 for x in r))))
            == sign(r) * outer
        )
    return {s: p * outer for s, p in rows.items() if p}


def angular_group(mapping):
    rows = {}
    for base, poly in mapping.items():
        hard = tuple(x + 2 for x in base)
        for raw, c in poly.terms():
            a, b, d, e, f, h = map(int, raw)
            A = (a + 1, b + 1, d + 1)
            B = hard
            C = (e + 1, f + 1, h + 1)
            u, v, w = sum(A), sum(B), sum(C)
            assert max(u, v, w) < 31 and u + v + w == 62 and max(*A, *B, *C) <= 15
            low = min(u, v, w)
            if low <= 15:
                p, q, r = a + e + 2 + B[0], b + f + 2 + B[1], d + h + 2 + B[2]
                if min(p, q, r) > low:
                    A, B, C = (
                        (a + 1, B[0], e + 1),
                        (b + 1, B[1], f + 1),
                        (d + 1, B[2], h + 1),
                    )
                    u, v, w = p, q, r
                    assert max(u, v, w) < 31
                    low = min(u, v, w)
                if low <= 15:
                    if low == u:
                        A, B = B, A
                    if low == w:
                        C, B = B, C
                if B[0] > B[1]:
                    A, B, C = [(y, x, z) for x, y, z in (A, B, C)]
                if B[1] > B[2]:
                    A, B, C = [(x, z, y) for x, y, z in (A, B, C)]
                if B[0] > B[1]:
                    A, B, C = [(y, x, z) for x, y, z in (A, B, C)]
            if A > C:
                A, C = C, A
            if B not in rows:
                rows[B] = {}
            row = rows[B]
            if A not in row:
                row[A] = {}
            cell = row[A]
            cell[C] = cell.get(C, 0) + int(c)
    return rows


def integral(rows):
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


def scalar():
    alpha = (6, 4, 6, 8, 8, 11, 7, 4, 8)
    s = tuple(x - 2 for x in alpha[:3])
    poly = out.from_dict({tuple(alpha[j] - 1 for j in order()[3:]): 1})
    u = integral(angular_group({s: poly}))
    for x, y in zip(u, period(45, alpha)):
        assert x == fmpq(y.numerator, y.denominator)


def compare(G, Y, M, H, W, values, d, mapping):
    # Integrate the three positions after specializing all lengths.
    T = [2, 3, 5, 7, 1, 11, 13, 1, 1]
    point = {j: x for j, x in enumerate(T)}
    p = prod(s.subs(point) for s in [G, Y, *M, H**6])
    ref = F(0)
    for raw, c in p.terms():
        ref += int(c) * prod(F(t ** int(k), int(k) + 1) for k, t in zip(raw[9:], T))
    assert F(int(values(*(T[i] for i in order()[:8]))), d) == ref
    # Compare before and after column sorting, summed on all six images.
    before = after = 0
    for r in permutations(range(3)):
        data = [T[order()[3 * i + j]] for i in range(3) for j in r]
        assert data[-1] == 1
        perm = [data[order().index(i)] for i in range(9)]
        before += int(values(*data[:8])) * int(W(*perm, 1, 1, 1)) * perm[3]
        after += sum(
            int(p(*data[3:])) * prod(t**j for t, j in zip(data, s))
            for s, p in mapping.items()
        )
    assert before == after and before


if __name__ == "__main__":
    assert __debug__
    graph, _, ids = census()[33]
    assert ids == [(45, 9)] and aut(graph) == 12 and graphs[45]["aut"] == 2
    test()
    for t in (
        list(range(1, 14)),
        [7, 2, 9, 4, 12, 6, 7, 9, 8, 7, 4, 5, 6],
        list(range(14, 1, -1)),
    ):
        direct(t)
    scalar()
    print("bare and area controls 3, alternating controls 3, scalar control 1")
    inputs = setup()
    values, d, W = moments(*inputs)
    print(
        "integrated monomials before outer product",
        len(values),
        "denominator",
        d,
        flush=True,
    )
    mapping = group(values, W)
    compare(*inputs, values, d, mapping)
    del values
    print(
        "hard triples",
        len(mapping),
        "monomials",
        sum(map(len, mapping.values())),
        flush=True,
    )
    rows = angular_group(mapping)
    del mapping
    a, b = [x / (8 * d) for x in integral(rows)]
    print("class 33", a, b)
    a -= fmpq(
        269685799368481741622780655656149, 602974650053529520474353385259520000000
    )
    b += fmpq(3998037305665663573723873, 88224379448963302262675865600000)
    print("25 classes", a, b)
