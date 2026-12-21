"""Order-four Wilson pairs with three distinct marked core edges.

Run from this directory with Python, python-flint, NetworkX, SymPy, a C++20
compiler supporting 128-bit integers, and GMP. Each graph runs independently.
"""

import os
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import combinations, permutations
from math import lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import flint
import networkx as nx

PLANAR = Path(__file__).resolve().parent
sys.path.insert(0, str(PLANAR))
iv = import_module("interval_four")
ik = import_module("interval_k4")
sp = import_module("soft_pairs")
sd = import_module("soft_double")
sc = import_module("soft_common")
ag = import_module("angular")
ivsign = iv.sign
fmpz_mat = flint.fmpz_mat
div = sp.div


def edges(i):
    marked = [
        (j, len(p) - 2) for j, p in enumerate(sp.graphs[i]["chains"]) if len(p) > 2
    ]
    assert sorted(h for _, h in marked) == [1, 1, 2]
    e, f, g = (j for j, h in sorted(marked, key=lambda x: -x[1]))
    return e, f, g


cases = (11, 12, 13, 14, 15, 16, 17, 27, 28, 29, 30, 31, 33, 34, 39, 40, 41, 43, 44)


def geo(i, T, b, c, d):
    """The two cleared Wick terms and nine areas, all before orientation."""
    e, f, g = edges(i)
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

    def current(h, tail):
        path = sd.route(E, h, g)
        return [
            v * U
            - sum(W(i, j) * T[j] * k for j, k in enumerate(path))
            - tail * T[h] * W(i, h)
            + d * T[g] * W(i, g)
            for i, v in enumerate(path)
        ]

    A = current(e, b)
    B = current(f, c)

    @cache
    def Y(i, j, vertex=None):
        def a(k):
            return A[k] + U * int(E[k][1] == vertex) * (int(k == e) - int(k == g))

        def h(k):
            return B[k] + U * int(E[k][1] == vertex) * (int(k == f) - int(k == g))

        sg = (1 if E[i][1] == vertex else -1) * (1 if E[j][1] == vertex else -1)
        return sg * div(a(i) * h(j) - h(i) * a(j), U)

    Z = [Y(*[k for k, p in enumerate(E) if v in p][:2], v) for v in range(6)] + [
        B[e],
        -A[f],
        A[g] - B[g],
    ]
    D = P = 0

    @cache
    def bracket(u, v):
        if v < 0:
            return 1 if u + 1 == v else -1
        if u < 0:
            return B[v] if u == -3 else -A[v] if u == -2 else A[v] - B[v]
        return Y(u, v)

    for picked in combinations([x for x in range(9) if x != e], 3):
        J = tuple(x for x in range(9) if x != e and x not in picked)
        sgn = ivsign((e,) + picked + J) * minor((e,) + picked)
        if not sgn:
            continue
        x, y, z = picked
        slots = (-3, -2, -1) + J
        terms = []
        for coef, match in zip(sc.coeff(C, (e, f, g) + J), sc.pairs):
            if coef:
                hh = sum(1 for u, v in match if u >= 3)
                val = prod(bracket(slots[u], slots[v]) for u, v in match)
                assert hh in (1, 2)
                terms.append(coef * val * (U if hh == 2 else 1))
        val = sum(terms) * sgn
        D += val * W(x, e) * W(y, e) * W(z, e)
        P += val * (W(x, e) * W(y, z) + W(y, e) * W(x, z) + W(z, e) * W(x, y))
    return U, E, div(D, U**3 * T[e]), div(P, U**2 * T[e]), Z


def raw(i, T, b, c, d):
    e, f, g = edges(i)
    E = [(x[0], x[-1]) for x in sp.graphs[i]["chains"]]
    es = []
    tt = []
    for j, (r, s) in enumerate(E):
        if j in (f, g):
            v = 6 if j == f else 7
            t = c if j == f else d
            es.extend([(r, v), (v, s)])
            tt.extend([T[j] * (1 - t), T[j] * t])
        elif j != e:
            es.append((r, s))
            tt.append(T[j])
    es = tuple(tuple((v + 2) % 8 for v in edge) for edge in es)
    probes = tuple((v + 2) % 8 for v in E[e])
    tt.extend([T[e] * (1 - b), T[e] * b])
    return es, probes, tt


def fr(z):
    return F(int(z.numerator), int(z.denominator))


def check(i, T, b, c, d):
    U, _E, D, P, Z = geo(i, T, b, c, d)
    es, probes, tt = raw(i, T, b, c, d)
    den = lcm(*(h.denominator for h in tt))
    ts = [int(t * den) for t in tt]
    D0, P0, U0, _S = iv.pair(es, probes, ts)
    sigma, F0, _C0, _K, _W, _g, _cov, _S0, _U1, Y = iv.geom(es, probes, ts)
    Z0 = fr(sigma * F0 * iv.area(*Y.tolist()[-2:])) * U**9
    assert U == F(U0, den**4)
    Dz = F(D0, ts[0] * U0**7 * den**12)
    Pz = F(P0, ts[0] * U0**6 * den**13)
    z = prod(Z)
    ddir = Dz * Z0
    pdir = Pz * Z0
    predD = D * z
    predP = P * z

    orientation = 1 if i < 39 else -1
    assert (
        predD and predP and ddir == orientation * predD and pdir == orientation * predP
    )
    assert abs(Z0) == abs(z)


def verify_orbits():
    full = list(iv.graphset(4, 2))
    seen = set()
    result = {}
    for i in cases:
        check(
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
        es, probes, _ = raw(i, [1] * 9, 1, 1, 1)
        patterns = [ik.marked(es, probes, swap) for swap in (False, True)]
        weight = F()
        for j, (e, p, aut) in enumerate(full):
            if any(
                nx.is_isomorphic(h, ik.marked(e, p), node_match=lambda x, y: x == y)
                for h in patterns
            ):
                assert j not in seen
                seen.add(j)
                weight += F(1, aut)
        assert weight
        result[i] = weight if i < 39 else -weight
    assert len(seen) == 31
    return result


def ref(i, mode, order):
    """Direct tail expansion at nonroot powers of two and symbolic root length."""
    ring = flint.fmpz_mpoly_ctx.get(["b", "c", "d", "R"])
    b, c, d, R = ring.gens()
    T = [
        R if j not in order else ring.constant(1 << (1 + order.index(j)))
        for j in range(9)
    ]
    _U, _E, D, P, Z = geo(i, T, b, c, d)
    ans = F()
    for idx, v in (prod(Z) * (R**2 * P if mode else R**3 * D)).terms():
        m, n, r, k = map(int, idx)
        ans += F(int(v), (m + 1) * (n + 1) * (r + 1)) * (
            -F(1, k) if mode else F(27, k * (k - 1))
        )
    return ans


def termrow(w, order):
    ps = [(tuple(k[i] for i in order), tuple(k[9:]), int(v)) for k, v in w.terms()]
    rows = defaultdict(list)
    for idx, k, v in ps:
        rows[sum(int(m) << (4 * j) for j, m in enumerate(idx))].append(
            tuple(map(int, k)) + (v,)
        )
    return [(idx, sorted(row)) for idx, row in sorted(rows.items())]


def inputs(i):
    ctx = flint.fmpz_mpoly_ctx.get(tuple("ijklmnopqxyz"))
    T = ctx.gens()[:9]
    _U, _E, D, P, Z = geo(i, T, *ctx.gens()[-3:])
    e, _f, _g = edges(i)
    order = [h for h in range(9) if h != e]
    if i == 39:  # Avoid a zero area at the power-of-two control lengths.
        order = order[-1:] + order[:-1]
    for w, degree in zip([D, P] + Z, [12, 13] + [4] * 9):
        assert all(sum(k[:9]) == degree for k in w.monoms())
    factors = [termrow(z, order) for z in Z]
    factors.sort(key=lambda a: (len(a), sum(len(t[1]) for t in a)))
    return order, [termrow(w, order) for w in (D, P)], factors


def encode(head, areas):
    rows = []
    for h in [head] + areas:
        rows.append(str(len(h)))
        for p, r in h:
            rows.append(
                " ".join(str(z) for z in (p, len(r), *(z for row in r for z in row)))
            )
    return ("\n".join(rows) + "\n").encode()


def build(directory):
    paths = []
    for name, flags in [("short", []), ("wide", ["-DBIG"])]:
        path = Path(directory) / name
        run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                *flags,
                str(PLANAR / "interval_tails.cpp"),
                "-o",
                str(path),
            ],
            check=True,
        )
        paths.append(path)
    return paths


def expand(binaries, data, path, expected):
    for binary in binaries:
        result = run(
            [binary, path, str(expected)], input=data, capture_output=True, check=False
        )
        if result.returncode != 42:
            break
    if result.returncode:
        raise RuntimeError(
            f"tail moments failed ({result.returncode}) {result.stderr.decode()}"
        )
    n, scale, *test = map(int, result.stdout.split())
    assert len(test) == 512 and path.stat().st_size == 24 * n
    return n, scale, F(sum(v << j for j, v in enumerate(test)), scale)


def scalar(i):
    e, f, g = edges(i)
    order = [h for h in range(9) if h != e]
    offset = [1 + int(j in (f, g)) for j in range(9)]
    alpha = (6, 7, 8, 7, 6, 7, 7, 7, 7)
    assert sum(alpha) == 62
    ring = flint.fmpz_mpoly_ctx.get(tuple("abcdefgh"))
    word = ring.from_dict(
        {tuple(alpha[j] - offset[j] for j in order): -9876543210123456789012}
    )
    with ag.Collector(i >= 39) as obj:
        obj.add(word, order, offset, e)
        assert tuple(map(fr, obj.integral())) == tuple(
            -9876543210123456789012 * x for x in sp.period(i, alpha)
        )


def compute(i, weight, binaries):
    e, f, g = edges(i)
    order, heads, factors = inputs(i)
    offset = [1 + int(j in (f, g)) for j in range(9)]
    norm = 0
    total = 0
    with TemporaryDirectory() as td, ag.Collector(i >= 39, batch_limit=5200000) as obj:
        p = Path(td) / "period"
        for m, head in enumerate(heads):
            n, scale, test = expand(binaries, encode(head, factors), p, m)
            assert norm == 0 or norm == scale
            norm = scale
            assert test == ref(i, m, order) and test
            assert n == obj.add_file(p, order, offset, e)
            total += n
            p.unlink()
            print("moment", i, "P" if m else "D", n, flush=True)
        x, y = [fr(v) * F(29, 64 * norm) * weight for v in obj.integral()]
    print("graph", i, "weight", weight, "rational", x, "pi2", y, flush=True)
    return x, y, total


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    weights = verify_orbits()
    scalar(11)
    scalar(39)
    print("31 graph orbits, 38 direct density checks, both scalar maps")
    x = y = F()
    count = 0
    with TemporaryDirectory() as td:
        binaries = build(td)
        for i in cases:
            a, b, n = compute(i, weights[i], binaries)
            x += a
            y += b
            count += n
    print("terms", count)
    print("eta4", x, y)
    print("s6V2", x * 1536**2, y * 1536**2)


if __name__ == "__main__":
    main()
