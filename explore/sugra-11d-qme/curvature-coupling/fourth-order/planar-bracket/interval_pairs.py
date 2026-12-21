"""Fourth-order ordered Wilson pairs with both hard ghosts on one edge."""

import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import combinations, permutations
from math import lcm, prod
from pathlib import Path

import flint
import networkx as nx

PLANAR = Path(__file__).resolve().parent
sys.path.insert(0, str(PLANAR))
iv = import_module("interval_four")
sp = import_module("soft_pairs")
sd = import_module("soft_double")
ik = import_module("interval_k4")
ivsign = iv.sign
fmpz_mat = flint.fmpz_mat
div = sp.div


def geo(i, T, b):
    """Two real-row contractions after the paired vertical columns are removed."""
    e, f, *_ = sp.edges(i)
    E = [(x[0], x[-1]) for x in sp.graphs[i]["chains"]]
    C = tuple(tuple(row) for row in sp.Graph(6, E).cycle_matrix())
    M = [[sum(t * x * y for t, x, y in zip(T, row, s)) for s in C] for row in C]

    def det(m):
        return sum(
            ivsign(p) * prod(x[j] for j, x in zip(p, m))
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

    path = sd.route(E, e, f)
    A = [
        v * U - sum(W(i, j) * T[j] * k for j, k in enumerate(path)) - b * T[e] * W(i, e)
        for i, v in enumerate(path)
    ]
    B = [T[f] * W(i, f) for i in range(9)]

    @cache
    def Y(i, j, vertex=None):
        def a(k):
            return A[k] + U * int(E[k][1] == vertex) * (int(k == e) - int(k == f))

        sg = (1 if E[i][1] == vertex else -1) * (1 if E[j][1] == vertex else -1)
        return sg * div(B[i] * a(j) - B[j] * a(i), U)

    Z = [Y(*[k for k, p in enumerate(E) if v in p][:2], v) for v in range(6)]
    D = P = 0
    for picked in combinations([x for x in range(9) if x != e], 3):
        if f not in picked:
            continue
        J = tuple(x for x in range(9) if x != e and x not in picked)
        sgn = ivsign((e,) + picked + J) * minor((e,) + picked)
        if not sgn:
            continue
        x, y, z = picked
        terms = []
        for coef, match in zip(sd.coeff(C, f, (e,) + J), sd.pairs):
            if coef:
                (u, v), (h, k), (index, m) = match
                assert u == 0
                terms.append(
                    -coef
                    * B[J[v - 1]]
                    * Y(J[h - 1], J[k - 1])
                    * Y(J[index - 1], J[m - 1])
                )
        val = sum(terms) * sgn
        D += val * W(x, e) * W(y, e) * W(z, e)
        P += val * (W(x, e) * W(y, z) + W(y, e) * W(x, z) + W(z, e) * W(x, y))
    return U, E, div(D, U**2 * T[e]), div(P, U * T[e]), Z, A[f], B[f], B[e]


def raw(i, T, b, c, d):
    e, f, *_ = sp.edges(i)
    E = [(x[0], x[-1]) for x in sp.graphs[i]["chains"]]
    edges = []
    tt = []
    for j, (r, s) in enumerate(E):
        if j == f:
            edges.extend([(r, 6), (6, 7), (7, s)])
            tt.extend([T[j] * (1 - c), T[j] * (c - d), T[j] * d])
        elif j != e:
            edges.append((r, s))
            tt.append(T[j])
    edges = tuple(tuple((v + 2) % 8 for v in edge) for edge in edges)
    probes = tuple((v + 2) % 8 for v in E[e])
    tt.extend([T[e] * (1 - b), T[e] * b])
    return edges, probes, tt


def fr(z):
    return F(int(z.numerator), int(z.denominator))


def check(i, T, b, c, d):
    U, _E, D, P, Z, A, B, V = geo(i, T, b)
    edges, probes, tt = raw(i, T, b, c, d)
    den = lcm(*(h.denominator for h in tt))
    ts = [int(t * den) for t in tt]
    D0, P0, U0, _S = iv.pair(edges, probes, ts)
    sigma, F0, _C0, _K, _W, _g, _cov, _S0, _U1, Y = iv.geom(edges, probes, ts)
    Z0 = fr(sigma * F0 * iv.area(*Y.tolist()[-2:])) * U**9
    assert U == F(U0, den**4)
    Dz = F(D0, ts[0] * U0**7 * den**12)
    Pz = F(P0, ts[0] * U0**6 * den**13)
    z = prod(Z) * (c - d) ** 6 * (-(c - d) * V) * (-A - d * B) * (A + c * B - U)
    ddir = Dz * Z0
    pdir = Pz * Z0
    predD = D * (c - d) ** 3 * z
    predP = P * (c - d) ** 3 * z

    factor = 1 if i == 42 else -1
    assert ddir == factor * predD and pdir == factor * predP and ddir != 0 and pdir != 0
    assert Z0 == factor * z
    return edges, probes


def prepare(i):
    _e, f, _A, _B, _C, order = sp.edges(i)
    T = sp.ctx.gens()[:9]
    U, _E, D, P, Z, A, B, V = geo(i, T, sp.ctx.gens()[9])
    fvar = T[f]

    def drop(h, count=0):
        h = div(h, fvar**count) if count else h
        assert h.degrees()[f] <= 0
        return [
            z.compose(
                *(
                    sp.CTX.gens()[order.index(h)] if h in order else sp.CTX.constant(1)
                    for h in range(10)
                )
            )
            for z in sp.split(h, 9)
        ]

    first = drop(D, 3)
    second = drop(P, 3)
    U0 = U - B
    masks = [drop(z, 1) for z in Z]
    root = drop(-V, 1)
    p0 = drop(A * (U0 - A))
    p1 = drop(B * U0, 1)
    p2 = drop(B**2, 2)
    return first, second, masks, root[0], [p0, p1, p2]


def mul(polys):
    out = [sp.CTX.constant(1)]
    for v in polys:
        y = [sp.CTX.constant(0) for _ in range(len(v) + len(out) - 1)]
        for j, f in enumerate(out):
            for k, m in enumerate(v):
                if f and m:
                    y[j + k].iadd(f * m)
        out = y
    return out


def ref(i, T):
    """Direct three-tail expansion with symbolic root length and all others fixed."""
    e, _f, *_ = sp.edges(i)
    ring = flint.fmpz_mpoly_ctx.get(["b", "c", "d", "R"])
    b, c, d, R = ring.gens()
    vals = [ring.constant(v) if j != e else R for j, v in enumerate(T)]
    U, _E, D, P, Z, A, B, V = geo(i, vals, b)
    term = prod(Z) * (-((c - d) ** 10) * V) * (-A - d * B) * (A + c * B - U)
    answer = F(0)
    for h, g in enumerate((R**3 * D, R**2 * P)):
        for powers, k in (term * g).terms():
            p, q, r, t = map(int, powers)
            assert 2 <= t <= 14
            val = F(int(k), (p + 1) * (r + 1) * (q + r + 2))
            answer += val * (F(27, t * (t - 1)) if h == 0 else -F(1, t))
    return answer


def indexed(scale, arr, k0, s):
    """Weight by (k-1) or 1, divided by the beta denominator."""
    table = {k: scale // (k * (k - 1)) * (k - 1 if k0 else 1) for k in range(2, 15)}
    ctx = sp.CTX
    frames = []
    from itertools import islice

    iterator = iter(arr.terms())
    while True:
        items = {}
        for idx, coef in islice(iterator, 150000):
            k = 51 - s - sum(map(int, idx))
            items[idx] = coef * table[k]
        if not items:
            break
        p = ctx.from_dict(items)
        while frames and len(frames[-1]) <= len(p):
            p += frames.pop()
        frames.append(p)
    return sum(frames)


def build(i):
    first, second, masks, root, marked = prepare(i)
    z = mul(masks)
    den = lcm(*range(1, 12))
    scale = lcm(*(k * (k - 1) for k in range(2, 15)))
    for j, M in enumerate(marked):

        @cache
        def averaged(k):
            return sum(t * (den // (k + h + 1)) for h, t in enumerate(z))

        term = sp.CTX.constant(0)
        for mode, head in enumerate([first, second]):
            a = sp.CTX.constant(0)
            for k, h in enumerate(head):
                part = sum(averaged(k + index) * b for index, b in enumerate(M))
                a.iadd(part * h)
            a = a * root
            print("raw", i, j, mode, len(a), flush=True)
            term.iadd(indexed(scale, a, mode, 10 + j) * (-1 if mode else 27))
            del a
        divisor = den * scale * [132, 1716, 24024][j]
        yield 10 + j, term, divisor


def integrate(i):
    total = [flint.fmpq(), flint.fmpq()]
    e, f, _, _, _, order = sp.edges(i)
    T = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    T[e] = 1
    test = F()
    for s, z, den in build(i):
        test += F(int(z(*(T[j] for j in order))) * T[f] ** s, den)
        print("terms", i, s, len(z), flush=True)
        out = sd.angular(s, z, position=1) if i == 42 else sp.gaussian(i, s, z)
        total = [
            x + y * 29 * {32: -2, 35: -1, 42: 1}[i] / (64 * den)
            for x, y in zip(total, out)
        ]
        print("acc", i, s, *total, flush=True)
        del z
    assert test == ref(i, T)
    return tuple(map(fr, total))


def run():
    seen = set()
    full = list(iv.graphset(4, 2))
    for i in [32, 35, 42]:
        E, P = check(
            i,
            list(map(F, [3, 5, 7, 11, 13, 17, 19, 23, 29])),
            F(2, 7),
            F(5, 7),
            F(1, 3),
        )
        check(
            i,
            list(map(F, [12, 5, 7, 11, 37, 19, 13, 31, 29])),
            F(1, 3),
            F(2, 3),
            F(1, 4),
        )
        shapes = [ik.marked(E, P, swap) for swap in (False, True)]
        matches = 0
        for j, (edges, probes, aut) in enumerate(full):
            if any(
                nx.is_isomorphic(
                    G, ik.marked(edges, probes), node_match=lambda a, b: a == b
                )
                for G in shapes
            ):
                assert j not in seen and aut == 1
                seen.add(j)
                matches += 1
        assert matches == (2 if i == 32 else 1)
        sp.scalar(i)
    print("four graph orbits, two points per representative")
    x = y = F()
    for i in [32, 35, 42]:
        a, b = integrate(i)
        print("graph", i, "rational", a, "pi2", b, flush=True)
        x += a
        y += b
    print("eta4", x, y)
    print("s6V2", x * 1536**2, y * 1536**2)
    return x, y


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
