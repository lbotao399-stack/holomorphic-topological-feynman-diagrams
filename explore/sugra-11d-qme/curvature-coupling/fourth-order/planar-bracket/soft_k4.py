"""Cubic soft coefficient from the four-loop tetrahedral graphs, including automorphisms.
The optional first argument specifies the repository root. The replay needs python-flint and SymPy.
"""

import operator
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache, reduce
from itertools import combinations, pairwise
from math import comb, factorial, lcm, prod
from pathlib import Path

import flint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_core
from soft_core import graphs, root

sys.path.insert(0, str(root / "explore/five-d-cs-costello/order-six/k4"))
import period
from htk import brute
from htk.graph import Graph

ED = [(0, 1), (0, 2), (0, 5), (1, 2), (1, 5), (2, 5)]
W = 1
SM = Graph(4, [(a, b if b != 5 else 3) for a, b in ED])
C = list(zip(*SM.fundamental_cycles([0, 1, 2])))
assert len(C) == 6


def sides(i):
    return {3: (0, 3), 5: (0, 4), 7: (0, 5), 9: (4, 4)}[i if i % 2 else i - 1]


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def scale(x, a):
    return tuple(x * i for i in a)


def area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def times(i, T, k):
    x, l, u, m, n, a, b = k
    t = T[W]
    parts = [[] for _ in range(9)]
    jj, kk = sides(i)
    for j, h in zip((0, 2, 3, 4, 5), (0, 2, 3, 4, 6)):
        parts[h] = (
            [T[j] * (1 - a), T[j] * (a - b), T[j] * b]
            if j == jj == kk
            else [T[j] * (1 - a), T[j] * a]
            if j == jj
            else [T[j] * (1 - b), T[j] * b]
            if j == kk
            else [T[j]]
        )
    parts[1] = [t * (1 - x - l)]
    parts[5] = [t * l]
    A = t * x / u
    B = t * x / (1 - u)
    if i % 2:
        parts[7] = [A]
        parts[8] = [B * n, B * (m - n), B * (1 - m)]
        ratio = B * B
    else:
        parts[7] = [A * m, A * (1 - m)]
        parts[8] = [B * n, B * (1 - n)]
        ratio = A * B
    jac = t**3 * x / (u * (1 - u)) ** 2 * T[jj] * T[kk] * ratio
    return [y for p in parts for y in p], jac


@cache
def shuffle(a, b):
    return (-1) ** sum((a >> (i + 1)).bit_count() for i in range(9) if b >> i & 1)


def wedge(a, b):
    h = defaultdict(int)
    for i, x in a.items():
        for j, y in b.items():
            if i & j:
                continue
            h[i | j] += shuffle(i, j) * x * y
    return {k: v for k, v in h.items() if v}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def core(i, T, O, pairs):
    # Source pair order inner p,q, outer r,s.
    H, K, _a, _b = O

    U0 = T[0] * 0
    z = (U0, U0)
    axes = [z] * 6
    offsets = [z] * 6
    dirs = [[] for _ in range(6)]
    for j, (e, p, v) in enumerate(zip([W, W, *sides(i)], pairs, O)):
        axes[e] = add(axes[e], p)
        offsets[e] = add(offsets[e], scale(v, p))
        dirs[e].append((j, p))
    start = [z] * 6
    for j in range(3):
        start[j] = scale(
            -1,
            tuple(
                sum(v[m] for (d, k), v in zip(ED, axes) if k == ED[j][1])
                for m in range(2)
            ),
        )
    base = [add(a, b) for a, b in zip(start, offsets)]
    M = [
        [sum(t * r[j] * r[k] for r, t in zip(C, T)) for k in range(3)] for j in range(3)
    ]
    adj = [
        [
            M[(k + 1) % 3][(j + 1) % 3] * M[(k + 2) % 3][(j + 2) % 3]
            - M[(k + 1) % 3][(j + 2) % 3] * M[(k + 2) % 3][(j + 1) % 3]
            for k in range(3)
        ]
        for j in range(3)
    ]
    U = dot(M[0], adj[0])
    pair = [
        [sum(C[e][j] * dot(adj[j], C[f]) for j in range(3)) for f in range(6)]
        for e in range(6)
    ]

    def entry(e, m):
        return U * base[e][m] - sum(pair[e][f] * T[f] * base[f][m] for f in range(6))

    Y = [tuple(entry(e, m) for m in range(2)) for e in range(6)]
    cols = []
    for m in range(2):
        for j in range(3):
            row = {1 << e: C[e][j] * Y[e][m] for e in range(5) if C[e][j]}
            for e in range(6):
                for l, p in dirs[e]:
                    row[1 << (5 + l)] = T[e] * C[e][j] * p[m]
            cols.append({k: v for k, v in row.items() if v})
    # Euler row and residual 2-forms. Clear two denominators U.
    form = defaultdict(int)
    for k, l, h in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        row = {
            1 << e: (H - K) * (C[W][k] * U * int(e == W) - T[W] * C[e][k] * pair[W][e])
            for e in range(5)
        }
        row[1 << 5] = T[W] * U * C[W][k]
        row[1 << 6] = -T[W] * U * C[W][k]
        other = {
            (1 << e) | (1 << f): pair[e][f] * (C[e][l] * C[f][h] - C[e][h] * C[f][l])
            for e, f in combinations(range(5), 2)
        }
        for key, v in wedge(row, other).items():
            form[key] += v
    form = {key: v * U ** ((key & 31).bit_count()) for key, v in form.items() if v}
    for col in cols:
        form = wedge(form, col)
    A = form.get(511, U0)
    if isinstance(A, flint.fmpz_mpoly):
        for den in [T[5], U, U, U, U]:
            A, r = divmod(A, den)
            assert not r, (len(r), r.degrees())
    else:
        A = A / T[5] / U**4
    return U, A, [(add(y, scale(-U, o))) for y, o in zip(Y, offsets)]


ctx = flint.fmpz_mpoly_ctx.get(
    ["r0", "r1", "r2", "r3", "r4", "r5", "H", "K", "a", "b", "d"]
)
T = ctx.gens()[:6]
H, K, a, b, d = ctx.gens()[6:]


def outer(i, U, starts, pairs):
    ends = list(starts)
    z = []
    for slot, (j, P) in enumerate(zip([W, W, *sides(i)], pairs)):
        if slot >= 2:
            z.append(-area(ends[j], P))
        ends[j] = add(ends[j], scale(U, P))
    for x, y in [
        (starts[0], starts[1]),
        (ends[0], scale(-1, starts[3])),
        (ends[3], ends[1]),
        (ends[2], ends[4]),
    ]:
        z.append(area(x, y) / U if isinstance(U, F) else area(x, y) // U)
    return z


def inputs(j, q):
    values = iter([(1, 0), (0, 1), (-1, -1)])
    return [
        scale(3 * d, q) if k == j else add(next(values), scale(-d, q)) for k in range(4)
    ]


def norm(i, j, q):
    pairs = inputs(j, q)
    U, A, Y = core(i, T, (H, K, a, b), pairs)
    z = outer(i, U, Y, pairs)
    return U, A, Y[W], z, pairs


def powers(poly):
    Z0 = poly.subs({"d": 0})
    Z1 = poly.derivative("d").subs({"d": 0})
    return Z0, Z1


def inner(i, X, V, W, u, m, n):
    if i % 2:
        return [
            -u * (m * X + n * V),
            u * ((1 - m) * X + (1 - n) * V + (m - n) * W),
            (1 - u) * V + (1 - u * m) * W,
            (1 - u) * X + u * n * W,
        ]
    return [
        (1 - u) * m * X - u * n * V,
        -(1 - u) * (1 - m) * X + u * (1 - n) * V + (1 - (1 - u) * m - u * n) * W,
        u * (X - n * W),
        (1 - u) * (V + m * W),
    ]


def sign(perm):
    return (-1) ** sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :])


def flags(i):
    E = [e for c in graphs[i]["chains"] for e in pairwise(c)]
    rows = [[] for j in range(10)]
    for h, (x, y) in enumerate(E):
        rows[x].append(2 * h)
        rows[y].append(2 * h + 1)
    for j in range(4):
        rows[6 + j].append(26 + j)
    return rows, sign(reduce(operator.iadd, rows, [])), E


def check(i, T, k, pairs):
    p, q, r, s = pairs
    x, l, u, m, n, a, b = k
    H = x * m + l
    K = x * n + l
    U, A, starts = core(i, T, (H, K, a, b), pairs)
    t, jac = times(i, T, k)
    rows, P, E = flags(i)
    G = Graph(10, E)
    lam = [(0, 0)] * 6 + [r, s] + ([q, p] if i % 2 else [p, q])
    D = brute.density(G, t, lam, T=1)
    assert D.radicand == U * T[1] * x / (u * (1 - u))
    fac = 4 * u * (1 - u) * D.coeff * jac * U**5
    pred = area(p, q) * (u * u if i % 2 else u * (1 - u)) * A
    assert fac == pred, (i, fac, pred)
    yy = brute.currents(G, t, lam)
    sy = [scale(d, y) for y in yy for d in [-1, 1]] + lam[6:]
    Z = [U * area(sy[j], sy[k]) for j, k, _ in rows]
    J = starts[W]
    X, V, B = area(J, p), area(J, q), U * area(p, q)
    vi = inner(i, X, V, B, u, m, n)
    vo = outer(i, U, starts, pairs)
    Zc = [*vo[2:5], vi[1], vi[0], vo[5], vo[0], vo[1], vi[2], vi[3]]
    assert P == -1
    assert Z == Zc, (i, Z, Zc)


@cache
def moment(i, a, b, h, k):
    # (l+m*x)^a (l+n*x)^b m^h n^k x^(-1/2)
    val = F(0)
    for j in range(a + 1):
        for s in range(b + 1):
            u, v = j + h, s + k
            xi = j + s
            li = a + b - xi
            den = prod(range(2 * xi + 1, 2 * (xi + li + 2), 2))
            val += F(
                comb(a, j) * comb(b, s) * 2 ** (li + 2) * factorial(li),
                den * (v + 1) * (u + v + 2 if i else u + 1),
            )
    return val


@cache
def weights(i):
    c = flint.fmpz_mpoly_ctx.get(["X", "V", "B", "u", "m", "n"])
    X, V, B, u, m, n = c.gens()
    pol = prod(inner(i, X, V, B, u, m, n)) * (u * u if i else u * (1 - u))
    out = defaultdict(F)
    for p, v in pol.terms():
        x, y, z, u, m, n = map(int, p)
        out[x, y, z, m, n] += int(v) * F(comb(2 * u, u), 4**u)
    return {k: v for k, v in out.items() if v}


@cache
def weight(i, x, y, z, a, b):
    return sum(
        c * moment(i, a, b, h, k)
        for (r, s, t, h, k), c in weights(i).items()
        if (r, s, t) == (x, y, z)
    )


def split(f, j):
    out = []
    name = ctx.names()[j]
    v = ctx.gens()[j]
    while f:
        a = f.subs({name: 0})
        out.append((len(out), a))
        f = (f - a) // v
    return out


def split2(f):
    return {(j, k): z for j, g in split(f, 6) for k, z in split(g, 7) if z}


def integrate_ab(i, z):
    ib, B = z.integral("b")
    if i >= 9:
        B = sum((v * a**k for k, v in split(B, 9)), ctx.constant(0))
    else:
        B = B.subs({"b": 1})
    ia, A = B.integral("a")
    return A.subs({"a": 1}), int(ia * ib)


def weighted(f, c):
    den = lcm(*(v.denominator for v in c.values()))
    return sum(
        (v * int(c[k] * den) for k, v in f.items() if c[k]), ctx.constant(0)
    ), den


def combine(groups):
    den = lcm(*(k for _, k in groups))
    return sum((v * (den // k) for v, k in groups), ctx.constant(0)), den


# Fractional tails keep the same denominator as the six integral test resistances.
TEST_T = tuple(map(F, [14, 21, 35, 49, 77, 91]))
TEST_P = tuple(
    F(x, y) for x, y in [(1, 4), (1, 6), (2, 5), (7, 9), (1, 4), (4, 7), (2, 7)]
)


def sample(f):
    _x, _l, _u, _m, _n, A, B = TEST_P
    s = f.subs({f"r{j}": int(t) for j, t in enumerate(TEST_T)})
    assert all(d <= 0 for j, d in enumerate(s.degrees()) if j not in (8, 9))
    v = sum((int(t) * A ** int(k[8]) * B ** int(k[9]) for k, t in s.terms()), F(0))
    assert v.denominator == 1
    return ctx.constant(v.numerator)


def sample_data(v):
    *polys, gens = v
    return (
        *[{k: sample(p) for k, p in E.items()} for E in polys],
        [sample(p) for p in gens],
    )


@cache
def sampled_weights(odd):
    _x, _l, u, m, n, _a, _b = TEST_P
    ring = flint.fmpq_mpoly_ctx.get(["X", "V", "B"])
    X, V, B = ring.gens()
    u, m, n = [flint.fmpq(z.numerator, z.denominator) for z in [u, m, n]]
    f = prod(inner(odd, X, V, B, u, m, n)) * (u * u if odd else u * (1 - u))
    return {
        tuple(map(int, p)): F(int(c.numerator), int(c.denominator))
        for p, c in f.terms()
    }


def point_weight(odd, x, y, z, h, k):
    R, L, _, M, N, _, _ = TEST_P
    return (
        sampled_weights(odd).get((x, y, z), F(0)) * (L + R * M) ** h * (L + R * N) ** k
    )


def sample_result(groups):
    f, den = combine(groups)
    assert f.is_constant()
    return F(int(f(*(0 for _ in ctx.names()))), den)


ORBIT = [(-2, -1), (1, -1), (1, 2)]


def coeff(P, idx):
    for j in range(idx):
        P = P.derivative("d")
    return P.subs({"d": 0}) // factorial(idx)


def part_outer(i, j):
    v = ctx.constant(0)
    for h in ORBIT:
        U, A, S, z, pairs = norm(i, j, h)
        p, q, _r, _s = pairs
        assert not coeff(A, 0) and not coeff(A, 1)
        v += coeff(A, 2) * coeff(z[j - 2], 1)
    z.pop(j - 2)
    f = prod(sorted([v, *[coeff(x, 0) for x in z]], key=len))
    P = coeff(area(p, q), 0)
    assert P == 1
    xx, vv = split2(coeff(area(S, p), 0)), split2(coeff(area(S, q), 0))
    x, V = xx[0, 0], vv[0, 0]
    D = xx[0, 1]
    assert vv[1, 0] == -D and len(xx) == len(vv) == 2
    return split2(f), [x, V, D, U]


def shapes(odd, exp, E, integral):
    x, y, g, z = exp
    res = {}
    for h, k in E:
        val = sum(
            (-1) ** j
            * comb(x + g - j, x)
            * comb(y + j, y)
            * integral(odd, x + g - j, y + j, z, h + j, k + g - j)
            for j in range(g + 1)
        )
        if val:
            res[h, k] = val
    return res


def indices(n, d):
    if d == 1:
        yield (n,)
        return
    for j in range(n + 1):
        for ix in indices(n - j, d - 1):
            yield (j, *ix)


def multiply_poly(terms, gens):
    if not terms:
        return ctx.constant(0)
    if not gens:
        return terms[()]
    # divide each nonconstant monomial by its first generator
    grouped = defaultdict(dict)
    for k, v in terms.items():
        j = next((p for p, w in enumerate(k) if w), len(k))
        rest = list(k[j:])
        if rest:
            rest[0] -= 1
        grouped[j][tuple(rest)] = v
    out = ctx.constant(0)
    for j, q in grouped.items():
        if j == len(gens):
            out += q[()]
        else:
            out += gens[j] * multiply_poly(q, gens[j:])
    return out


def eval_outer(i, j, v, integral=weight):
    E, gens = v
    odd = i % 2
    terms = {}
    for e in indices(4, 4):
        w = shapes(odd, e, E, integral)
        if w:
            terms[e] = weighted({k: E[k] for k in w}, w)
    den = lcm(*(k for _, k in terms.values()))
    Q = {e: v * (den // k) for e, (v, k) in terms.items()}
    y = multiply_poly(Q, gens)
    ans, d = integrate_ab(i, y) if integral is weight else (y, 1)
    return ans * (2 * (-1) ** j * (1 if odd else -1)), 4 * 27 * graphs[i][
        "aut"
    ] * den * d


def part_inner(i, Q):
    U, A, S, z, pairs = norm(i, 0, Q)
    p, q, _r, _s = pairs
    E, E1 = ctx.constant(1), ctx.constant(0)
    for f in sorted([A, *z], key=len):
        f0, f1 = powers(f)
        E1, E = E1 * f0 + E * f1, E * f0
    e0, e1 = split2(E), split2(E1)
    assert not coeff(area(S, p), 0)
    X = split2(coeff(area(S, p), 1))
    V = split2(coeff(area(S, q), 1))
    V0 = coeff(area(S, q), 0)
    assert V0.degrees()[6:8] == (0, 0)
    W1 = coeff(U * area(p, q), 1)
    assert len(X) == 2 and len(V) == 2 and X[0, 1] == -V[1, 0]
    return e0, e1, [X[0, 0], V[0, 0], X[0, 1], W1, V0]


def weight_pair(odd, x, y, z, h, k, integral):
    return integral(odd, x, y, z, h, k) + (-1) ** z * integral(odd, y, x, z, k, h)


def projected(odd, e0, e1, gens, integral):
    matrices = defaultdict(list)

    def put(E, x, z, dh, dk, m, indices):
        key = tuple(indices.count(i) for i in range(5))
        v, den = weighted(
            E,
            {
                (h, k): weight_pair(odd, x, 4 - x - z, z, h + dh, k + dk, integral)
                for h, k in E
            },
        )
        if v:
            matrices[key].append((v * m, den))

    # F_1 V_0 + 3 F_0 V_1, then the two powers of X and W.
    for x, z, dk, y in [(1, 0, 0, 0), (1, 0, 1, 2), (0, 1, 0, 3)]:
        put(e1, x, z, 0, dk, 1, [4, y])
        put(e0, x, z, 0, dk, 3, [1, y])
        put(e0, x, z, 1, dk, -3, [2, y])
    for x in range(3):
        z = 2 - x
        for k in range(x + 1):
            put(e0, x, z, 0, k, comb(x, k), [0] * (x - k) + [2] * k + [3] * z)
    terms = {k: combine(g) for k, g in matrices.items()}
    den = lcm(*(k for _, k in terms.values()))
    Q = {e: v * (den // k) for e, (v, k) in terms.items()}
    y = multiply_poly(Q, gens)
    for n in range(2):
        y = y * gens[-1]
    return y, den


def eval_inner(i, v, integral=weight):
    e0, e1, gens = v
    y, den = projected(i % 2, e0, e1, gens, integral)
    ans, d = integrate_ab(i, y) if integral is weight else (y, 1)
    return ans * (2 * (1 if i % 2 else -1)), 4 * 3 * graphs[i]["aut"] * den * d


def full(i, T, k):
    ti, jac = times(i, T, k)
    den = lcm(*(s.denominator for s in ti))
    sc = soft_core.Soft(i, [int(s * den) for s in ti])
    N = F(sc.soft(), den**49)
    x, _l, u, _m, _n, _a, _b = k
    val = N * jac * u * (1 - u) * (u * (1 - u) / (T[1] * x)) ** 15
    return val


def canonical(alpha):
    a, b, c, h, e = (int(alpha[i]) for i in period.ORDER[1])
    a, b, c, h = min(
        ((a, b, c, h), (b, a, h, c), (c, h, a, b), (h, c, b, a)),
        key=lambda p: (p[2] + p[3], p),
    )
    return (int(alpha[1]), a, b, c, h, e)


def to_alpha(p):
    return tuple(
        int(t) + 1 if j != 1 else int(t) + F(1, 2) for j, t in enumerate(p[:6])
    )


def bare(i):
    p, q, r, s = pairs = [(2, 1), (1, 4), (-2, 3), (-1, -8)]
    _U, A, _Y = core(i, T, (H, K, a, b), pairs)
    odd = i % 2
    rows = split2(A)
    f, den = weighted(rows, {(h, k): moment(odd, h, k, 0, 0) for h, k in rows})
    f, den2 = integrate_ab(i, f)
    c = F(area(p, q) * (3 if odd else 1), 8 * 4 * den * den2)
    vals = [F(0), F(0)]
    for e, t in f.terms():
        w = period.period(to_alpha(e), F(11, 2))
        for j in [0, 1]:
            vals[j] += w[j] * int(t) * c
    ex = soft_core.four_point.kernel(i, [r, s] + ([q, p] if odd else [p, q]))
    assert tuple(vals) == ex, (i, vals, ex)
    print("kernel", i, vals[0], vals[1], flush=True)


def collect(f):
    z = defaultdict(int)
    for p, c in f.terms():
        assert not any(p[6:])
        key = to_alpha(p)
        assert sum(key) == F(93, 2) and max(key) < F(31, 2) and min(key) > 0, key
        assert all(sum(key[j] for j in tri) > F(31, 2) for tri in period.TRIANGLES), key
        z[canonical(key)] += int(c)
    return {k: v for k, v in z.items() if v}


def compute(i):
    terms = {i: [], i + 1: []}
    point = {i: [], i + 1: []}
    for j in (2, 3):
        v = part_outer(i, j)
        test = sample_data(v)
        for k in [i, i + 1]:
            terms[k].append(eval_outer(k, j, v))
            point[k].append(eval_outer(k, j, test, point_weight))
        del v
    for h, Q in [(1, (1, -1)), (-3, (0, 1))]:
        v = part_inner(i, Q)
        test = sample_data(v)
        for k in [i, i + 1]:
            w, den = eval_inner(k, v)
            terms[k].append((h * w, den))
            w, den = eval_inner(k, test, point_weight)
            point[k].append((h * w, den))
        del v
    out = {}
    for j, rows in terms.items():
        f, den = combine(rows)
        Z = collect(f)
        at = sample_result(point[j])
        assert at == full(j, TEST_T, TEST_P) / (4 * graphs[j]["aut"])
        print(
            "graph",
            j,
            "direct soft check passed, monomials",
            len(f),
            "periods",
            len(Z),
            flush=True,
        )
        out[j] = Z, den
    return out


def integrate(out):
    keys = set().union(*(v.keys() for v, d in out.values()))
    print("distinct tetrahedra", len(keys), flush=True)
    per = {}
    for n in sorted({k[0] for k in keys}):
        for k in keys:
            if k[0] == n:
                per[k] = period._period(31, *k[1:])
        period._calculator(31).cache_clear()
        period._period.cache_clear()
    A = B = F(0)
    for i, (v, d) in sorted(out.items()):
        a, b = [sum(per[k][j] * w for k, w in v.items()) / d for j in (0, 1)]
        A += a
        B += b
        print("graph", i, "pi2", a, "pi4", b, flush=True)
    print("sum pi2", A, "pi4", B, flush=True)
    print("cum pi2", A + F(145076447, 110183272602444916875000), "pi4", B, flush=True)

    assert A == F(-8124787185105274104943, 467964612978957874642262400000000)
    assert B == F(5478441360177767, 3284284445253169053696000000)
    assert A + F(145076447, 110183272602444916875000) + 10 * B < 0


if __name__ == "__main__":
    out = {}
    for i in range(3, 11):
        check(i, TEST_T, TEST_P, [(2, 1), (1, 4), (-2, 3), (-1, -8)])
        bare(i)
    for i in (3, 5, 7, 9):
        out.update(compute(i))
    integrate(out)
