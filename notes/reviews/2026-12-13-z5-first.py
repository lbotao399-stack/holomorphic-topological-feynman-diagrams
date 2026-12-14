"""Independent inverse chart and direct Mellin evaluation for the double-star currents."""

from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations, product, permutations
from math import comb, prod, factorial
from pathlib import Path
import json, sys
import networkx as nx
import sympy as sp
from math import isqrt
from flint import fmpq_poly as Poly, fmpq_mpoly_ctx
from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_series as Series

path = import_module("2026-12-13-path-bare")
base = path.prior
check, digest = base.check, base.digest
slots = {129: (39, 40, 41, 42, 43, 44, 46), 150: (31, 32, 36, 37, 38, 45, 46)}
routes = {
    r["index"]: r["route"]
    for r in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
    if r["route"]["core"] == "Z5"
}


@cache
def quadrature(n):
    if n == 0:
        return path.rule(0)
    if n == 1:
        seeds = [(1, 1), (1, 2), (1, 3)]
        moments = [(i, 0) for i in (0, 2, 4)]
    else:
        seeds = [(1, 1, i) for i in range(1, 6)]
        moments = [(0, 0), (2, 0), (3, 0), (4, 0), (5, 0)]
    orbits = [sorted(set(permutations(Q(k, sum(s)) for k in s))) for s in seeds]

    def power(t, i, j):
        return t[0] ** i * t[1] ** j

    def integral(i, j):
        return Q(factorial(i) * factorial(j), factorial(i + j + n))

    V = Matrix(
        [[sum(power(t, i, j) for t in orbit) for orbit in orbits] for i, j in moments]
    )
    sol = V.solve(Matrix([[integral(i, j)] for i, j in moments]))
    rule = [(t, sol[k, 0]) for k, orb in enumerate(orbits) for t in orb]
    for i in range(6):
        for j in range(6 - i):
            check(
                sum(w * power(t, i, j) for t, w in rule) == integral(i, j), "Cubature"
            )
    return rule


def inverse(index, times, selected=None):
    solve = base.original(index)
    paths, direct, sides, mult = path.chart(index, routes[index])
    original = list(map(tuple, base.DATA[index]["edges"]))
    pairs = sorted(e for e in mult if mult[e] == 2)
    totals = dict(zip(sorted(mult), map(Q, times), strict=True))
    chains = [k for k, p in paths.items() if len(p) > 2]
    # Use a higher rule when measuring inside a parallel pair.
    rule = base.rules()[1] if selected else quadrature(0)
    for s in (() if selected else slots[index]):
        e = original[s // 3]
        assert not set(e).intersection(sides)
        assert all(
            e != tuple(sorted((u, v)))
            for p in pairs
            if p in paths
            for u, v in zip(paths[p], paths[p][1:])
        )
    series = []
    for nodes in product(*(quadrature(len(paths[e]) - 2) for e in chains)):
        frac = {j: Q(1) for j in original}
        for e, (fractions, w) in zip(chains, nodes):
            for a, b, x in zip(paths[e], paths[e][1:], fractions):
                frac[tuple(sorted((a, b)))] = x
        series.append(
            (
                [frac[e] for e in original],
                prod(w for _, w in nodes) / prod(frac.values()),
            )
        )
    value = {s: Q(0) for s in (selected or slots[index])}
    calls = 0
    for assigned in product(rule, repeat=len(pairs)):
        supply = {e: [r] for e, r in totals.items()}
        weight = Q(1)
        for e, (u, a) in zip(pairs, assigned):
            r = totals[e]
            supply[e] = [r / u, r / (1 - u)]
            weight *= a / (u * (1 - u))
        parent = {e: supply[e].pop() for e in direct}
        for v, es in sides.items():
            r = base.inverse_star(*(supply[e].pop() for e in es))
            for w, x in zip(sorted(set(sum(es, ()))), r, strict=True):
                parent[tuple(sorted((v, w)))] = x
        check(not any(supply.values()), "Unused side")
        res = {}
        for e, p in paths.items():
            for a, b in zip(p, p[1:]):
                res[tuple(sorted((a, b)))] = parent[e]
        lengths = [res[e] for e in original]
        for f, w in series:
            t = [a * b for a, b in zip(lengths, f)]
            D, Y = solve(t)
            for s in value:
                value[s] += weight * w * D * Y[s // 3, s % 3]
            calls += 1
    return value, calls


def verify_scalar(folder, index, selected=None):
    route = routes[index]
    T = path.CORES["Z5"]
    charts = [inverse(index, times[:10], selected) for times in path.POINTS]

    def compare(times, rec):
        R = [None] * 10
        for j, k in enumerate(route["target_slot"]):
            R[k] = times[j]
        inc = Matrix(base.incidence(T, list(range(6))))
        scaled = Matrix([[v / Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
        U = (inc.transpose() * scaled).det() * prod(R)
        top = sum(c * prod(t**i for t, i in zip(R, a)) for a, c in rec["terms"])
        return Q(top, rec["denominator"]) / U**9

    tests = []
    for n in range(3, 6):
        for S in combinations(range(6), n):
            edges = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(edges) >= n and nx.is_connected(nx.Graph(T).subgraph(S)):
                tests.append((edges, 9 * (len(edges) - n + 1)))
    out = []
    for s in selected or slots[index]:
        rec = json.loads((folder / f"{s}.scalar.json").read_bytes())
        meta = json.loads((folder / f"{s}.meta.json").read_bytes())
        check(rec["q"] == 9 and list(map(tuple, rec["core_edges"])) == T, "Skeleton")
        assert (
            len(rec["terms"]) == meta["scalar_terms"]
            and digest(rec) == meta["scalar_sha256"]
        )
        assert all(sum(a) == 45 and 0 < min(a) <= max(a) < 9 for a, _ in rec["terms"])
        margin = min(
            sum(a[i] for i in edges) - bound
            for edges, bound in tests
            for a, _ in rec["terms"]
        )
        assert margin > 0
        vals = [compare(t, rec) for t in path.POINTS]
        assert vals == [v[s] for v, n in charts], (s, vals, [v[s] for v, n in charts])
        out.append(
            dict(
                slot=s,
                charts=list(map(str, vals)),
                minimum=margin,
                terms=len(rec["terms"]),
                digest=digest(rec),
            )
        )
    return dict(
        index=index, solves=sum(c for v, c in charts), cuts=len(tests), slots=out
    )


def angular(rec, rows, setting):
    q = 9
    x, y, X, Y, F, G, K = map(Q, setting[:7])
    step = Series([0, 1], prec=q - 1)
    W = (x - y) * (((x + y + step) ** 2 - 4 * x * y) / (x - y) ** 2).sqrt()
    z, b = (x + y + step + W) / 2, (x + y + step - W) / 2
    val = [None, -Y, (F - X * Y) / 2]
    val.append((G + X * val[2]) / 2)
    val.append((K + 3 * X * val[3] - X**2 * val[2] / 2) / 6)
    val.append(Q(31))

    def expand(t, initial):
        derivatives = [t / (1 - t)]
        for a in range(1, 6):
            derivatives.append(
                (derivatives[-1] * t.derivative() / t).integral() + initial * val[a]
            )
        return derivatives

    Z, Bjet = expand(z, 1), expand(b, 0)

    @cache
    def shifted(h, n):
        def one(t, poly):
            return (t**h if h >= 0 else 1 / t ** (-h)) * (poly[n - 1] + h * poly[n])

        return ((one(z, Z) - one(b, Bjet)) / W)[q - 2] * factorial(q - 2)

    @cache
    def mellin(segments):
        rad = 0
        poles = []
        for e, a in segments:
            poles.extend(range(rad + e - q + 1, rad + 1))
            rad += e + a - q
        assert max(poles) - min(poles) < q - 1
        fractions = []
        for t, n in Counter(poles).items():
            coeff = Series([1], prec=n)
            for r in poles:
                if r != t:
                    coeff /= Series([t - r, 1], prec=n)
            fractions.extend((t, n - k, coeff[k]) for k in range(n) if coeff[k])
        total = Q(0)
        for (p, i, c), (r, j, d) in product(fractions, repeat=2):
            for h in range(i):
                n = i + j - h - 1
                total += (
                    c
                    * d
                    * (-1) ** (len(poles) + j)
                    * (x * y) ** (-p)
                    * (-X) ** h
                    * comb(n - 1, j - 1)
                    * shifted(p - r, n)
                    / factorial(h)
                )
        return total

    total = Q(0)
    E = (1 - x) * (1 - y)
    for a, c in rec["terms"]:
        p = [q - a[j] for j in path.LAYOUT["Z5"][0]]
        A, B, C, U, V, d, e, f, w, k = p
        gamma = prod(
            factorial(q - 1 - h if j in (0, 1, 2, 6, 7) else h - 1)
            for j, h in enumerate(p)
        )
        total += (
            c
            * gamma
            * mellin(((C, V), (B, U), (A, 0)))
            * mellin(((f, d), (e, 0)))
            / E**w
        )
    norm = Q((x - y) ** 16, factorial(16) * rec["denominator"])
    actual = sum(
        Q(c)
        * x**i
        * (x - 1) ** j
        * y**a
        * (y - 1) ** d
        / (x - y) ** r
        * F**n
        * X**s
        * Y**t
        * prod(dict(G=G, K=K)[l] for l in f)
        for i, j, a, d, r, n, s, t, f, c in rows
    )
    assert actual == total * norm, (str(actual), str(total * norm))
    return str(actual)


def verify_one(f, slot, bank):
    d = json.loads((f / f"{slot}.done.json").read_bytes())
    rec = json.loads((f / f"{slot}.scalar.json").read_bytes())
    plane = json.loads((f / f"{slot}.plane.json").read_bytes())
    assert (
        digest(sorted(plane)) == d["plane_sha256"]
        and digest(rec) == d["scalar_sha256"]
        and len(plane) == d["plane_rows"]
    )
    values = [angular(rec, plane, p) for p in path.SETTINGS]
    answer = path.euler(bank, plane, dict(index=slot, channels=d["channels"]))
    return dict(
        slot=slot,
        rows=len(plane),
        digest=d["plane_sha256"],
        angular=values,
        euler=answer,
    )


C = fmpq_mpoly_ctx.get(("s", "x", "y"))
s, x, y = C.gens()


def symmetries(edges):
    g = nx.Graph(edges)
    for p in nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter():
        assert prod(1 if p[u] < p[v] else -1 for u, v in edges) == (-1) ** sum(
            p[u] > p[v] for u, v in combinations(range(8), 2)
        )
        yield p


def system(d):
    index = d["index"]
    edges = list(map(tuple, base.DATA[index]["edges"]))
    K = [Q(d["bare"].get(k, "0")) for k in ("1", "z3", "z5", "z7")]
    return [
        [
            sum(
                p * (K[0] * Q(v.get(k, "0")) - K[j] * Q(v.get("1", "0")))
                for p, v in zip((s + x, -s + y, -s - y), row)
            )
            for j, k in enumerate(("1", "z3", "z5", "z7"))
            if j
        ]
        for row in d["currents"]
    ]


def cofactor(Y):
    return sum(
        (-1) ** sum(a > b for a, b in combinations(p, 2))
        * prod(Y[i][j] for i, j in enumerate(p))
        for p in permutations(range(len(Y)))
    )


def member(X):
    if not X:
        return ()
    m, n = Matrix(X).rref()
    return tuple(tuple(row) for row in m.tolist()[:n])


def flats(Y):
    V = Matrix(
        [
            [
                v.to_dict().get(m, Q(0))
                for v in row
                for m in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
            ]
            for row in Y
        ]
    )
    tr, r = V.transpose().rref()
    assert r == 5
    M = Matrix(tr.tolist()[:r])
    counts = {(): Counter({0: 1})}
    bases = {(): ()}
    for j in range(16):
        col = tuple(M[i, j] for i in range(5))
        for k, v in [(u, w.copy()) for u, w in counts.items()]:
            key = member([*k, col])
            counts.setdefault(key, Counter()).update({i + 1: m for i, m in v.items()})
            if key not in bases:
                bases[key] = tuple(i for i in bases[k]) + (j,)
    assert sum(sum(c.values()) for c in counts.values()) == 2**16
    for k, v in counts.items():
        assert min(v) == len(k) == len(bases[k])
    return counts, bases, M.transpose().tolist()


def matrix_data(d):
    index = d["index"]
    E = tuple(map(tuple, base.DATA[index]["edges"]))
    aut = list(symmetries(E))
    assert len(aut) == d["automorphisms"] == 2
    equations = []
    for i, j in product(range(12), range(3)):
        row = [int(l == j) * ((u == i) - (v == i)) for u, v in E for l in range(3)]
        equations.append(row + [int(i == 11) - int(i == 8 + j)])
    for p in aut:
        for j, (u, v) in enumerate(E):
            k = E.index(tuple(sorted([p[u], p[v]])))
            a = 1 if p[u] < p[v] else -1
            for l in range(3):
                r = [0] * 49
                r[3 * j + l] = 1
                if p[8 + l] != 11:
                    r[3 * k + p[8 + l] - 8] -= a
                if p[11] != 11:
                    r[3 * k + p[11] - 8] += a
                equations.append(r)
    check(Matrix(equations).rank() == d["rank"] == 40, "Conservation")
    dip = [0] * 49
    if index == 129:
        dip[46], dip[47], dip[48] = 8, -8, -3
    else:
        dip[47], dip[48] = 8, -3
    equations.append(dip)
    T = Matrix(equations)
    n = slots[index]
    basis = [48, *n]
    mask = Matrix([[int(j == k) for j in range(49)] for k in basis])
    assert Matrix(equations + mask.tolist()).rank() == 49

    def vector(a):
        assert set(a) <= {"1", "z3", "z5", "z7"}
        return [Q(a.get(k, "0")) for k in ["1", "z3", "z5", "z7"]]

    currents = Matrix(
        [vector(v) for e in d["currents"] for v in e] + [vector(d["bare"])]
    )
    known = {v["slot"]: v["channels"] for v in d["integrals"]}
    assert mask * currents == Matrix(
        [vector(d["bare"])] + [vector(known[i]) for i in n]
    )
    assert T * currents == Matrix(T.nrows(), 4)
    assert currents.rank() == 4
    assert (
        next(
            row
            for row in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
            if row["index"] == index
        )["channels"]
        == d["bare"]
    )

    def sign(a):
        if not any(a):
            return 0
        terms = [
            [c * t for t in path.bounds()[k]]
            for c, k in zip(a, ["1", "z3", "z5", "z7"])
        ]
        lo, hi = [sum(map(op, terms)) for op in (min, max)]
        assert lo * hi > 0
        return 1 if lo > 0 else -1

    signs = [sign(row) for row in currents.tolist()]
    assert signs[:-1] == d["checks"]["signs"]
    incidence = Matrix([[int(u == j) - int(v == j) for j in range(8)] for u, v in E])
    return dict(
        count=len(equations),
        signs=[signs.count(v) for v in (1, -1, 0)],
        padded=str((incidence.transpose() * incidence).det()),
    )


def full_forms(Y):
    results = []
    for n in (3, 2):
        columns = [
            (i, j, n - i - j)
            for i in reversed(range(n + 1))
            for j in reversed(range(n - i + 1))
        ]
        coeff = []
        for subset in combinations(range(16), n):
            for cols in combinations(range(3), n):
                det = cofactor([[Y[i][j] for j in cols] for i in subset])
                if det:
                    coeff.append([det.to_dict().get(tuple(k), 0) for k in columns])
        m, r = Matrix(coeff).rref()
        forms = [C.from_dict(dict(zip(columns, row))) for row in m.tolist()[:r]]
        results.append(forms)
    return results


def index_polynomial(p, u, v):
    return sum(
        (sp.Rational(str(a)) * u ** int(i) * v ** int(j) for (k, i, j), a in p.terms()),
        sp.S(0),
    )


def classify(d):
    Y = system(d)
    f, g = full_forms(Y)
    assert f[:5] == [s**2 * x, s**2 * y, s * x**2, s * x * y, s * y**2] and len(f) == 6
    assert g == [s * s, s * x, s * y, x * x, x * y, y * y]
    u, v, t = sp.symbols("u v t")
    P = index_polynomial(f[-1], u, 1)
    assert len(sp.Poly(P, u).factor_list()[1]) == (2 if d["index"] == 129 else 1)
    assert sp.degree(P, u) == 3 and sp.discriminant(P, u) < 0
    counts, bases, vectors = flats(Y)
    failed = []
    families = {}
    wins = Counter()
    records = []
    for k, nums in counts.items():
        if len(k) < 4:
            continue
        if len(k) == 5:
            wins.update(nums)
            continue
        y0 = [Y[i] for i in bases[k]]
        minors = [cofactor(h) for h in combinations(y0, 3)]
        if not any(f(0, 1, 0) for f in minors):
            failed.append(k)
            continue
        if Matrix([[v(1, 0, 0) for v in row] for row in y0]).rank() != 2:
            failed.append(k)
            continue
        # Rank two at every exceptional anti point.
        polys = [
            cofactor([[Y[i][j] for j in cols] for i in subset])
            for subset in combinations(bases[k], 2)
            for cols in combinations(range(3), 2)
        ]
        ats = [
            sum(
                (
                    sp.Rational(str(a)) * u ** int(i)
                    for (e, i, j), a in r.terms()
                    if not e
                ),
                sp.S(0),
            )
            for r in polys
        ]
        if sp.degree(sp.gcd_list(ats + [P]), u) > 0:
            assert P.subs(u, 0) == 0 and all(f.subs(u, 0) == 0 for f in ats)
            failed.append(k)
            continue
        affine = [index_polynomial(f, u, v) for f in minors]
        h = sp.gcd_list([p.subs(u, 0) for p in affine])
        if len(sp.Poly(h, v).terms()) != 1:
            assert any(v0 != 0 for v0 in sp.Poly(h, v).ground_roots())
            failed.append(k)
            continue
        G = list(sp.groebner(affine + [u * t - 1], t, v, u, order="lex", domain=sp.QQ))
        assert [sp.total_degree(p) for p in G] == [1, 1, 2]
        assert G[0].coeff(t) == G[1].coeff(v) == G[2].coeff(u, 2) == 1 and not G[0].has(
            v
        )
        Delta = sp.discriminant(G[-1], u)
        assert Delta != 0
        raw = int(Delta.p) * int(Delta.q)
        if raw > 0 and isqrt(raw) ** 2 == raw:
            failed.append(k)
            continue
        # The entire span fails to separate the four sources.
        complement = nx.Graph()
        complement.add_nodes_from(range(12))
        for r, edge in zip(vectors, base.DATA[d["index"]]["edges"]):
            if member([*k, r]) != k:
                complement.add_edge(*edge)
        assert any(
            nx.has_path(complement, i, j) for i, j in combinations(range(8, 12), 2)
        )
        families.setdefault(Delta, Counter()).update(nums)
        records.append(
            dict(basis=bases[k], affine=[str(p) for p in G], delta=str(Delta))
        )
    for k in counts:
        if len(k) < 4:
            if not any(member([*w, *k]) == w for w in failed):
                assert len(k) == 3
                determinant = cofactor([Y[i] for i in bases[k]])
                if not determinant(0, 1, 0):
                    continue
                e = determinant.to_dict()
                a, b = e.get((2, 1, 0), 0), e.get((2, 0, 1), 0)
                assert a or b
                # The tangent at the symmetric point is (s,b,-a).
                c = determinant(0, b, -a)
                h = determinant(1, b, -a) - c
                assert h and c and not determinant(-c / h, b, -a)

    def table(c):
        return [c[j] for j in range(4, 17)]

    def totals(t):
        A = wins.copy()
        for D, N in families.items():
            if t or D < 0:
                A.update(N)
        return table(A)

    return dict(
        columns=len(counts),
        cubic=str(P),
        intrinsic=str(sp.discriminant(P, u)),
        algebraic=table(wins),
        real=totals(False),
        rational=totals(True),
        exceptions={str(k): table(m) for k, m in families.items()},
        records=records,
    )


def joint(A, B):
    def vec(row):
        return [Q(row.get(k, "0")) for k in ("1", "z3", "z5", "z7")]

    D = Matrix([vec(d["bare"]) for d in (A, B)])
    _, r = D.rref()
    assert r == 2
    T = Matrix([v[:2] for v in D.tolist()])
    U = Matrix([v[2:] for v in D.tolist()])
    R = T.inv() * U

    def el(r):
        a = vec(r)
        c, d = (Matrix([a[2:]]) - Matrix([a[:2]]) * R).tolist()[0]
        return Poly([c, d])

    L = [[el(r) for r in row] for d in (A, B) for row in d["currents"]]
    assert len(L) == 32
    table = {t: cofactor([L[i] for i in t]) for t in combinations(range(32), 3)}

    @cache
    def label(k):
        p = Poly(list(k))
        if p.degree() != 3:
            return False
        return not p.roots()

    triples = [t for t, f in table.items() if label(tuple(f.coeffs()))]

    def passes(W, real=False):
        polynomials = [table[t] for t in combinations(sorted(W), 3)]
        g = Poly([])
        for p in polynomials:
            g = g.gcd(p)
        if max(p.degree() for p in polynomials) != 3:
            return False
        return g.degree() == 0 or (
            real and g.degree() == 2 and g[1] ** 2 < 4 * g[0] * g[2]
        )

    sets = [t for t in combinations(range(32), 4) if passes(t)]
    real = [t for t in combinations(range(32), 4) if passes(t, True)]
    (extra,) = set(real) - set(sets)
    common = Poly([])
    for t in combinations(extra, 3):
        common = common.gcd(table[t])
    assert common.degree() == 2 and common[1] ** 2 < 4 * common[0] * common[2]
    pairs = [
        p for p in combinations(range(16), 2) if passes(p + tuple(16 + j for j in p))
    ]
    return dict(
        triples=len(triples),
        triple=triples[:2],
        real=len(real),
        real_digest=digest(real),
        extra=extra,
        extra_quadratic=list(map(str, common.coeffs())),
        four=len(sets),
        sets=sets[:2],
        pairs=len(pairs),
        pair=pairs[:2],
        triples_digest=digest(triples),
        four_digest=digest(sets),
        pairs_digest=digest(pairs),
    )


def independent(data, extra):
    # A full-rank matrix of quadratic character signs proves independence.
    D = []
    for entry in data:
        for v in [entry["intrinsic"], *entry["exceptions"]]:
            q = sp.Rational(v)
            D.append(int(q.p) * int(q.q))
    a, b, c = map(sp.Rational, extra)
    disc = b * b - 4 * a * c
    D.append(int(disc.p) * int(disc.q))
    assert len(D) == 17
    primes = (
        19,
        41,
        47,
        71,
        79,
        83,
        97,
        101,
        103,
        109,
        113,
        127,
        131,
        137,
        149,
        151,
        173,
    )
    rows = {}
    for p in primes:
        assert sp.isprime(p) and all(v % p for v in D)
        signs = sum(1 << i for i, v in enumerate(D) if pow(v, (p - 1) // 2, p) == p - 1)
        while signs and signs.bit_length() in rows:
            signs ^= rows[signs.bit_length()]
        assert signs
        rows[signs.bit_length()] = signs
    assert len(rows) == len(D)
    return primes


def assemble(i, rec, integ):
    d = json.loads((base.BULK / f"current_{i}.json").read_bytes())
    assert d["index"] == rec["index"] == i
    assert [r["slot"] for r in integ] == list(slots[i])
    for v, w, u in zip(d["integrals"], integ, rec["slots"], strict=True):
        assert v["slot"] == w["slot"] == u["slot"]
        assert v["channels"] == w["euler"]["channels"]
        assert v["plane_sha256"] == w["digest"] and v["scalar_sha256"] == u["digest"]
    rec.update(planes=integ, linear=matrix_data(d), rank=classify(d))
    return rec, d


def compose(answers):
    checks, docs = zip(*answers)
    j = joint(*docs)
    return dict(
        graphs=checks,
        quadratic_primes=independent([r["rank"] for r in checks], j["extra_quadratic"]),
        joint=j,
    )


if __name__ == "__main__":
    bank = base.calibrate()
    records = []
    for folder, i in zip(map(Path, sys.argv[1:]), slots, strict=True):
        chart = verify_scalar(folder, i)
        integ = [verify_one(folder, j, bank) for j in slots[i]]
        records.append(assemble(i, chart, integ))
    print(json.dumps(compose(records), indent=1))
