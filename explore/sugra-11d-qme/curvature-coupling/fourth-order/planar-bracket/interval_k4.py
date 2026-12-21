"""Fourth-order Wilson interval on all seven tetrahedral pairs."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import combinations
from math import comb, lcm, prod
from pathlib import Path

import flint
import networkx as nx

PLANAR = Path(__file__).resolve().parent
sys.path.insert(0, str(PLANAR))
sk = import_module("soft_k4")
iv = import_module("interval_four")

C = sk.C
ED = sk.ED
W = 1
dot, add, scale, area = sk.dot, sk.add, sk.scale, sk.area
wedge = sk.wedge
pairs = [(-1, -1), (1, 0), (0, 1)]


def core(i, T, tails, outer=False):
    """Tetrahedral current determinant with the two possible real two-forms."""
    sections = [W, W, 4] if outer else [W, *sk.sides(i)]
    inputs = pairs[1:] + pairs[:1] if outer else pairs
    e0 = 4 if outer else W
    z = T[0] * 0
    zero = (z, z)
    axes = [zero] * 6
    offsets = [zero] * 6
    dirs = [[] for _ in range(6)]
    for j, (e, p, v) in enumerate(zip(sections, inputs, tails)):
        axes[e] = add(axes[e], p)
        offsets[e] = add(offsets[e], scale(v, p))
        dirs[e].append((j, p))
    start = [zero] * 6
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
                for index, p in dirs[e]:
                    row[1 << (5 + index)] = T[e] * C[e][j] * p[m]
            cols.append({k: v for k, v in row.items() if v})
    D, P = {}, {}
    for e, f in combinations(range(5), 2):
        val = flint.fmpz_mat([C[e0], C[e], C[f]]).det()
        if not val:
            continue
        key = (1 << e) | (1 << f)
        P[key] = int(val) * pair[e][f]
        D[key] = int(val) * pair[e0][e] * pair[e0][f]

    def extract(form, depth):
        for col in cols:
            form = wedge(form, col)
        A = form.get(255, z)
        if isinstance(A, flint.fmpz_mpoly):
            for den in [T[5]] + [U] * depth:
                A, r = divmod(A, den)
                assert not r
            return A
        return A / T[5] / U**depth

    return (
        U,
        pair[W][e0],
        extract(D, 2),
        (pair[e0][e0] if outer else extract(P, 1)),
        [add(y, scale(-U, o)) for y, o in zip(Y, offsets)],
    )


def marks(i, U, starts):
    ends = list(starts)
    z = []
    for j, P in zip([W, *sk.sides(i)], pairs):
        z.append(-area(ends[j], P))
        ends[j] = add(ends[j], scale(U, P))
    z[0] = z[0] ** 4
    for x, y in [
        (starts[0], starts[1]),
        (ends[0], scale(-1, starts[3])),
        (ends[3], ends[1]),
        (ends[2], ends[4]),
    ]:
        z.append(area(x, y) / U if isinstance(U, F) else area(x, y) // U)
    return z


def geometry(i, T, k):
    x, index, u, m, a, b = k
    s, t = sk.sides(i)
    edges = []
    tt = []

    def edge(j, h, time):
        edges.append((j, h))
        tt.append(time)

    for j, (h, w) in enumerate(ED):
        v = T[j]
        if j == W:
            edge(h, 4, v * (1 - x - index))
            edge(3, w, v * index)
            edge(4, 3, v * x / u)
        elif j == s == t:
            edge(h, 6, v * (1 - a))
            edge(6, 7, v * (a - b))
            edge(7, w, v * b)
        elif j == s:
            edge(h, 6, v * (1 - a))
            edge(6, w, v * a)
        elif j == t:
            edge(h, 7, v * (1 - b))
            edge(7, w, v * b)
        else:
            edge(h, w, v)
    edges = tuple(tuple((v + 2) % 8 for v in e) for e in edges)
    probes = (6, 5)
    tt += [T[W] * x * (1 - m) / (1 - u), T[W] * x * m / (1 - u)]
    jac = T[W] ** 4 * x**2 / (u**2 * (1 - u) ** 3) * T[s] * T[t]
    return edges, probes, tt, jac


def fr(n):
    return F(int(n.numerator), int(n.denominator))


def validate(i, T, k):
    x, index, u, m, a, b = k
    V, Q, D, P, Y = core(i, T, (index + x * m, a, b))
    Z = prod(marks(i, V, Y))
    edges, probes, tt, jac = geometry(i, T, k)
    den = lcm(*(n.denominator for n in tt))
    ts = [int(t * den) for t in tt]
    D0, P0, U, S = iv.pair(edges, probes, ts)
    sig, F0, _C0, _K, _vec, _g, _cov, _Sp, _Up, y = iv.geom(edges, probes, ts)
    F0 = fr(sig * F0 * iv.area(*y.tolist()[-2:]))
    h = T[W] * x / (u * (1 - u))
    B = T[W] * Q / V
    inner = u + (1 - u) * x * B
    assert F(U, den**4) == V * h and F(S, den**3) == V * inner / u
    factor = F0 * jac * den**10 / (ts[0] * U**11)
    ddir = factor * D0 / S**2
    pdir = -factor * P0 / (2 * S)
    # remove 1/(4pi)^2, multiply both sides by sqrt(U).
    common = Z * m * (m - 1) * u**3 * (1 - u) / (x * V**15)
    G = F(U, S * den)
    dchart = common * (1 - u) ** 3 * G**2 * D
    pchart = -common * (1 - u) * G * P / 2

    assert ddir == dchart != 0 and pdir == pchart
    assert (not pchart) == (i == 9)
    assert (
        abs(F0 * area(Y[W], pairs[0]) / Z * V**9 / (u**2 * (1 - u) * m * (m - 1))) == 1
    )
    return edges, probes


@cache
def beta(z, j):
    out = F(1, z)
    for k in range(1, j + 1):
        out *= F(k, z + k)
    return out


@cache
def trig(j, index):
    out = [F(), F()]
    for s, p in enumerate(([3, 18, 42, 42, 7], [3, 21, 49, 7])[j]):
        exp = 2 * index + s
        for i in range(exp + 1):
            coef = F(p * comb(exp, i) * (-1) ** (exp - i), 128)
            n = i - 5 - j
            if n == 0:
                out[1] += coef
            else:
                out[0] += coef * (F(2) ** n - 1) / n
    return tuple(out)


@cache
def convert(j, index, k):
    assert k >= index
    out = [F(), F()]
    for i in range(14 - k):
        d = k - index + 1 + i
        scale = F((-1) ** i * comb(13 - k, i), d) / beta(F(2 * k + 3, 2), 13 - k)
        for h in range(2):
            out[h] += scale * (trig(j, index)[h] - trig(j, index + d)[h])
    return tuple(out)


@cache
def moment(j, k, d):
    out = [F(), F()]
    for m in range(d + 1):
        s = -F(comb(d, m), d - m + 1) * beta(m + 2, 1)
        for index in range(d - m + 2):
            c = s * (-1) ** index * comb(d - m + 1, index)
            for q in range(2):
                out[q] += c * convert(j, j + m + index, k)[q] * (1 if j else F(-1, 2))
    return tuple(out)


@cache
def reciprocal(j, index):
    """Re-evaluate the angular integral by expanding in 1/(1+sqrt(kappa))."""
    out = [F(), F()]
    for s, p in enumerate(([3, 18, 42, 42, 7], [3, 21, 49, 7])[j]):
        power = 2 * index + s
        for w in range(power + 1):
            c = F(p * comb(power, w) * (-1) ** w, 128)
            n = 5 + j - power + w
            if n:
                out[0] += c * (1 - F(2) ** (-n)) / n
            else:
                out[1] += c
    assert tuple(out) == trig(j, index)
    return tuple(out)


@cache
def reverse_convert(j, index, k):
    """Use the other incomplete-beta expansion."""
    out = [F(), F()]
    for h in range(k - index + 1):
        exp = 14 - k + h
        beta_scale = F((-1) ** h * comb(k - index, h), exp) / beta(
            F(2 * k + 3, 2), 13 - k
        )
        for w in range(exp + 1):
            coef = beta_scale * (-1) ** w * comb(exp, w)
            for r, z in enumerate(reciprocal(j, index + w)):
                out[r] += coef * z
    assert tuple(out) == convert(j, index, k)
    return tuple(out)


def check_weights():
    count = 0
    for j in (0, 1):
        for k in range(1 + j, 10 - j):
            for d in range(k - j):
                value = F()
                for h in range(d + 2):
                    coeff = -F(
                        (-1) ** h * comb(d + 1, h) - int(h == d + 1),
                        (d + 1) * (h + 2) * (h + 3),
                    )
                    value += coeff * reverse_convert(j, j + h, k)[0]
                assert moment(j, k, d) == ((1 if j else F(-1, 2)) * value, 0)
                count += 1
    print("two moment expansions, zero logarithm", count)


def generate(i):
    U, _score, D, P, Y = core(i, sk.T, (sk.H, sk.a, sk.b))
    factors = marks(i, U, Y)
    print(
        "core",
        i,
        "D",
        len(D),
        "P",
        len(P),
        "marks",
        [len(z) for z in factors],
        flush=True,
    )
    for j, A in enumerate((P, D * sk.T[W])):
        if not A:
            continue
        m = prod(sorted(factors + [A], key=len))
        print("raw", i, j, len(m), m.degrees(), flush=True)
        f, den = sk.integrate_ab(i, m)
        del m
        pows = {(int(p[1]), int(p[6])) for p, c in f.terms()}
        print(
            "reduced",
            i,
            j,
            len(f),
            den,
            "min",
            min(k - h for k, h in pows),
            "max",
            max(pows),
            flush=True,
        )
        yield j, f, den


def core_sum(i):
    acc = Counter()
    for j, poly, den in generate(i):
        weights = {
            (k, d): moment(j, k, d) for k in range(1 + j, 10 - j) for d in range(k - j)
        }
        assert all(not x[1] for x in weights.values())
        base = lcm(*(x[0].denominator for x in weights.values()))
        factors = {key: int(x[0] * base) for key, x in weights.items()}
        out = Counter()
        for idx, c in poly.terms():
            n = int(idx[W])
            d = int(idx[6])
            out[tuple(map(int, idx[:6]))] += int(c) * factors[n, d]
        amp = {3: F(1), 5: F(2), 7: F(1), 9: F(1, 2)}[i] / (16 * den * base)
        for idx, c in out.items():
            if not c:
                continue
            key = tuple(t + 1 if j != 1 else t + F(3, 2) for j, t in enumerate(idx))
            assert sum(key) == F(93, 2) and max(key) < F(31, 2) and min(key) > 0
            assert all(
                sum(key[j] for j in tri) > F(31, 2) for tri in sk.period.TRIANGLES
            ), key
            acc[sk.canonical(key)] += c * amp
    print("periods", i, len(acc), flush=True)
    return {k: c for k, c in acc.items() if c}


def evaluate(vals):
    total = Counter()
    keys = set().union(*(v.keys() for v in vals.values()))
    print("all periods", len(keys), flush=True)
    A = B = F(0)
    for degree in sorted({key[0] for key in keys}):
        for k in keys:
            if k[0] != degree:
                continue
            pair = sk.period._period(31, *k[1:])
            for i, v in vals.items():
                if k in v:
                    total[i, 0] += v[k] * pair[0]
                    total[i, 1] += v[k] * pair[1]
        sk.period._calculator(31).cache_clear()
        sk.period._period.cache_clear()
    for i in vals:
        a = total[i, 0]
        b = total[i, 1]
        print("graph", i, "rational", a, "pi2", b, flush=True)
        A += a
        B += b
    print("eta4", A, B)
    print("s6V2", A * 1536**2, B * 1536**2)
    return A, B


def outer_marks(U, starts):
    ends = list(starts)
    z = []
    for j, P in zip([1, 1, 4], pairs[1:] + pairs[:1]):
        if j == 4:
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


def graph(i, T, k):
    x, index, u, m, n, a = k
    A = T[W] * x / u
    B = T[W] * x / (1 - u)
    edges = []
    tt = []

    def edge(j, h, time):
        edges.append((j, h))
        tt.append(time)

    for j, (h, w) in enumerate(ED):
        v = T[j]
        if j == W:
            edge(h, 4, v * (1 - x - index))
            edge(3, w, v * index)
            if i == 0:
                edge(4, 3, A)
                edge(4, 6, B * (1 - m))
                edge(6, 7, B * (m - n))
                edge(7, 3, B * n)
            else:
                edge(4, 6, A * (1 - m))
                edge(6, 3, A * m)
                edge(4, 7, B * (1 - n))
                edge(7, 3, B * n)
        elif j != 4:
            edge(h, w, v)
    edges = tuple(tuple((v + 2) % 8 for v in e) for e in edges)
    probes = (3, 7)
    tt.extend([T[4] * (1 - a), T[4] * a])
    jac = T[W] ** 3 * x / (u * (1 - u)) ** 2 * T[4] * B * (A if i else B)
    return edges, probes, tt, jac


def check(i, T, k):
    x, index, u, m, n, a = k
    V, Q, D, L, Y = core(i, T, (index + x * m, index + x * n, a), outer=True)
    Z = prod(outer_marks(V, Y) + sk.inner(9 + i, -Y[W][1], Y[W][0], V, u, m, n))
    edges, probes, tt, jac = graph(i, T, k)
    den = lcm(*(n.denominator for n in tt))
    ts = [int(t * den) for t in tt]
    D0, P0, U, S = iv.pair(edges, probes, ts)
    sig, F0, _C0, _K, _vec, _g, _cov, _Sp, _Up, y = iv.geom(edges, probes, ts)
    F0 = fr(sig * F0 * iv.area(*y.tolist()[-2:]))
    h = T[W] * x / (u * (1 - u))
    assert F(U, den**4) == V * h and F(S, den**3) == L * h
    factor = F0 * jac * den**10 / (ts[0] * U**11)
    ddir = factor * D0 / S**2
    pdir = -factor * P0 / (2 * S)
    dchart = Z * (m - n) * u * (u - i) * h * Q * D / (L**2 * V**13)

    assert ddir == -dchart != 0 and pdir == 0
    assert abs(F0 / Z * V**9) == 1
    return edges, probes


@cache
def mun(i):
    ring = flint.fmpz_mpoly_ctx.get(["u", "m", "n", "X", "V", "B"])
    u, m, n, X, Y, B = ring.gens()
    f = prod(sk.inner(i + 9, X, Y, B, u, m, n)) * u * (u - i) * (m - n)
    mat = Counter()
    for (j, p, q, r, s, t), c in f.terms():
        mat[tuple(map(int, (p, q, r, s, t)))] += F(
            int(c) * comb(2 * int(j), int(j)), 4 ** int(j)
        )
    return mat


@cache
def qt(i, m, n, h, k):
    """Expand H and K before the inner resistance and two tail moments."""
    out = F(0)
    for p in range(h + 1):
        for q in range(k + 1):
            a, b = m + p, n + q
            tails = F(1, (b + 1) * (a + 1 if i else a + b + 2))
            d = h + k - p - q
            out += (
                comb(h, p) * comb(k, q) * tails * beta(F(3, 2) + p + q, d + 1) / (d + 1)
            )
    return out


@cache
def scalar(i, r, s, t, h, k):
    return sum(
        w * qt(i, m, n, h, k)
        for (m, n, A, B, C), w in mun(i).items()
        if (A, B, C) == (r, s, t)
    )


def out_poly(i, weight=scalar):
    V, Q, D, _L, Y = core(i, sk.T, (sk.H, sk.K, sk.a), outer=True)
    z = outer_marks(V, Y)
    mult = prod([Q, D, sk.T[4] ** 2, *z])
    print("outer parts", i, len(mult), flush=True)
    X = sk.split2(-Y[1][1])
    B = sk.split2(Y[1][0])
    assert len(X) == len(B) == 2 and X[0, 1] == -B[1, 0]
    gens = [X[0, 0], B[0, 0], V, X[0, 1]]
    pieces = sk.split2(mult)
    rows = {}
    for r, s, t, g in sk.indices(4, 4):
        weights = sk.shapes(
            (9 + i) % 2,
            (r, s, g, t),
            pieces,
            lambda odd, A, B, C, h, k: weight(i, A, B, C, h, k),
        )
        if weights:
            rows[r, s, t, g] = sk.weighted({k: pieces[k] for k in weights}, weights)
    den = lcm(*(v[1] for v in rows.values()))
    raw = sk.multiply_poly({p: v * (den // d) for p, (v, d) in rows.items()}, gens)
    if weight is not scalar:
        return raw, den
    d, y = raw.integral("a")
    f = y.subs({"a": 1})
    print("outer monomials", i, len(raw), len(f), f.degrees(), flush=True)
    return f, den * int(d)


def outer_sum(i):
    f, den = out_poly(i)
    fac = -F(29 * 27, 4 * 16 * (2 + 2 * i) * den)
    out = Counter()
    for p, c in f.terms():
        k = int(p[4])
        assert k >= 2
        key = tuple(
            int(t) + 1 if j != 1 else int(t) + F(3, 2) for j, t in enumerate(p[:6])
        )
        assert sum(key) == F(93, 2) and max(key) < F(31, 2) and min(key) > 0
        assert all(
            sum(key[j] for j in tri) > F(31, 2) for tri in sk.period.TRIANGLES
        ), key
        out[sk.canonical(key)] += int(c) * fac / ((k - 1) * k)
    print("outer periods", i, len(out), flush=True)
    return {k: v for k, v in out.items() if v}


def check_outer_weight(i):
    """Replace all collapsed moments by evaluation at one rational shape."""
    x, left, u, m, n, a, _ = sk.TEST_P
    H = left + x * m
    K = left + x * n
    V, Q, D, _L, Y = core(i, sk.TEST_T, (H, K, a), outer=True)
    Z = prod(outer_marks(V, Y) + sk.inner(9 + i, -Y[1][1], Y[1][0], V, u, m, n))
    target = Z * (m - n) * u * (u - i) * Q * D * sk.TEST_T[4] ** 2
    ring = flint.fmpq_mpoly_ctx.get(["X", "V", "B"])
    X, A, B = ring.gens()
    args = [flint.fmpq(y.numerator, y.denominator) for y in (u, m, n)]
    direct = (
        prod(sk.inner(9 + i, X, A, B, *args))
        * args[0]
        * (args[0] - i)
        * (args[1] - args[2])
    )
    coeffs = {tuple(map(int, p)): fr(c) for p, c in direct.terms()}

    def weight(i, r, s, t, h, k):
        return coeffs.get((r, s, t), F()) * H**h * K**k

    raw, den = out_poly(i, weight)
    assert sk.sample_result([(sk.sample(raw), den)]) == target


def marked(nodes, probes, exchange=False):
    R = nx.Graph(nodes)
    for v in R:
        R.nodes[v]["mark"] = (
            (1 - v if exchange else v) if v < 2 else 2 + int(v in probes)
        )
    return R


def verify_orbits(rows):
    seen = set()
    full = list(iv.graphset(4, 2))
    for name, (edges, probes) in rows.items():
        expected = {
            "inner 3": 1,
            "inner 5": 2,
            "inner 7": 1,
            "inner 9": F(1, 2),
            "outer 9": F(1, 2),
            "outer 10": F(1, 4),
        }[name]
        shapes = [marked(edges, probes, swap) for swap in [False, True]]
        total = F()
        for i, (E, P, aut) in enumerate(full):
            if any(
                nx.is_isomorphic(G, marked(E, P), node_match=lambda a, b: a == b)
                for G in shapes
            ):
                assert i not in seen
                seen.add(i)
                total += F(1, aut)
        assert total == expected
    assert len(seen) == 7
    print("seven weighted graph orbits, two direct density checks per representative")


def run():
    rows = {}
    x, left, u, m, n, a, b = sk.TEST_P
    alt = tuple(map(F, [2, 3, 5, 7, 11, 13]))
    for i in [3, 5, 7, 9]:
        rows[f"inner {i}"] = validate(i, sk.TEST_T, (x, left, u, m, a, b))
        validate(i, alt, (u, left, x, b, a, m) if i < 9 else (u, left, x, b, m, a))
    for i in (0, 1):
        rows[f"outer {9 + i}"] = check(i, sk.TEST_T, (x, left, u, m, n, a))
        check(i, alt, (u, left, x, a, b, m))
        check_outer_weight(i)
    verify_orbits(rows)
    check_weights()
    vals = {f"inner {i}": core_sum(i) for i in [3, 5, 7, 9]}
    vals.update({f"outer {9 + j}": outer_sum(j) for j in range(2)})
    A, B = evaluate(vals)
    assert A == F(
        20246468697650387513360623583, 897780738727977011082365978310082560000000
    )
    assert B == F(-531887250684360697153, 235113576913736869024554496819200000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
