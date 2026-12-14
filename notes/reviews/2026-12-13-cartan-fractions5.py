"""Exact checks for five-loop marking fractions and singular boundary moments."""

from collections import Counter
from math import comb, prod
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json, sys, runpy
import networkx as nx
from flint import fmpq_mat, fmpz_mat
from sympy import Rational as Q, symbols, expand

HERE = Path(__file__).resolve().parent
CARTAN = HERE.parents[1] / "explore/five-d-cs-costello/order-six/cartan"
PI, ANGLE = symbols("pi angle")
sys.path.insert(0, str(CARTAN))
import fractions5 as f

f.ctx.prec = 384


def compare(expr, given, angles):
    answer = f.arb(0)
    for symbol, value in [(PI, f.arb.pi())] + angles:
        coefficient = expr.coeff(symbol)
        expr -= coefficient * symbol
        answer += value * f.Q(str(coefficient))
    answer += f.Q(str(expr))
    assert min(answer.rel_accuracy_bits(), given.rel_accuracy_bits()) >= 240
    assert answer.overlaps(given)


def conditional():
    count = 0
    for n in (0, 1, 2):
        for affected in combinations(range(3), n):
            for degrees in product(range(6), repeat=n):
                b = dict(zip(affected, [k + 1 for k in degrees]))
                for l in range(3):
                    residual = Counter()
                    for mask in range(1 << n):
                        S = [j for k, j in enumerate(affected) if mask >> k & 1]
                        r = sum(b[j] for j in S)
                        common = Q((-1) ** len(S), 1 + 2 * r)
                        for i in range(3):
                            # Formal coefficient of the right power after T_i differentiation.
                            diff = common * (
                                (1 + 2 * r) * int(i == l)
                                - 2 * b.get(i, 0) * int(i in S)
                            )
                            # Integrate over the winning marked value. When the
                            # winner is unmarked only a single boundary atom survives.
                            if i in b:
                                atom = (
                                    Q(2 * b[i] * (-1) ** (len(S) + 1), 1 + 2 * r)
                                    if i in S
                                    else 0
                                )
                            else:
                                atom = (-1) ** len(S) if i == l else 0
                            # If l is marked, monomials differing by inclusion of l
                            # agree on its sector. Sum them as a coefficient below.
                            residual[i, tuple(j for j in S if j != l)] += diff - atom
                            count += 1
                    assert all(t == 0 for t in residual.values())
    return count


def sectors(symmetric=False):
    # Keep the two boundary angles and pi formal. Reverse the order of the
    # two inverse-power reductions, and separately check radial divergence.
    a, b = Q(3, 5), Q(5, 7)
    if symmetric:
        a = b = Q(1)
    X, Y = symbols("X Y")

    @cache
    def J(n, p, t):
        c = 1 + (b if t == a else a) ** 2
        if n:
            return expand(
                (t ** (1 - 2 * n) * (c + t * t) ** (-p) - 2 * p * J(n - 1, p + 1, t))
                / (2 * n - 1)
            )
        if p == 1:
            return X if t == a else Y
        return expand(
            ((2 * p - 3) * J(0, p - 1, t) - t * (c + t * t) ** (1 - p))
            / (2 * (p - 1) * c)
        )

    def boundary(m, n, p):
        return a ** (1 - 2 * m) * J(n, p, b) + b ** (1 - 2 * n) * J(m, p, a)

    @cache
    def I(m, n, p, first):
        if m and (not n or first):
            z = (a ** (1 - 2 * m) * J(n, p, b) - 2 * p * I(m - 1, n, p + 1, first)) / (
                2 * m - 1
            )
        elif n:
            z = (b ** (1 - 2 * n) * J(m, p, a) - 2 * p * I(m, n - 1, p + 1, first)) / (
                2 * n - 1
            )
        elif p > 2:
            z = ((2 * p - 4) * I(0, 0, p - 1, first) - boundary(0, 0, p - 1)) / (
                2 * p - 2
            )
        else:
            z = PI / 4 - boundary(0, 0, 1) / 2
        return expand(z)

    def angle(t, c):
        z = f.arb(f.Q(str(c))).sqrt()
        return (z / f.Q(str(t))).atan() / z

    angles = [(X, angle(a, 1 + b * b)), (Y, angle(b, 1 + a * a))]
    if symmetric:
        return I, angles
    given = f.quadrant(f.Q(str(a * a)), f.Q(str(b * b)))
    ntests = 0
    for m, n, p in product(range(7), range(7), range(2, 6)):
        v = I(m, n, p, True)
        assert v == I(m, n, p, False)
        compare(v, given(m, n, p), angles)
        if p > 2:
            assert (
                expand(
                    (2 * p - 2) * v
                    - (2 * p + 2 * m + 2 * n - 4) * I(m, n, p - 1, True)
                    + boundary(m, n, p - 1)
                )
                == 0
            )
        ntests += 1
    return ntests


def angular_checks():
    I, angles = sectors(True)

    @cache
    def direct(powers):
        # Symmetric total lengths. Integrate the winning mark density directly.
        b = dict(zip((2, 0), [n + 1 for n in powers]))
        result = [0] * 3
        for l, mask in product(range(3), range(1 << len(b))):
            S = [j for k, j in enumerate(b) if mask >> k & 1]
            e = [b[i] if i in S else 0 for i in range(3)]
            w = (
                4
                * I(e[(l + 1) % 3], e[(l + 2) % 3], 2, False)
                * (-1) ** len(S)
                / prod(b.values())
            )
            if l not in b:
                result[l] += w
            for j in S:
                result[j] -= w * Q(2 * b[j], 1 + 2 * sum(e))
        return tuple(expand(v + sum(result)) for v in result)

    count = 0
    for n in (0, 1, 2):
        for flips in product((False, True), repeat=n):
            pos = [(a, j, t) for j, (a, t) in enumerate(zip((2, 0), flips))]
            got = f.unmarked([f.Q(1)] * 3, pos)
            for p in product(range(6), repeat=n):
                key = p + (2,) * (3 - n)
                values = got(key)
                expected = [0] * 3
                options = [range(k + 1) if t else (k,) for t, k in zip(flips, p)]
                for d in product(*options):
                    fac = prod(
                        (-1) ** j * comb(k, j) for t, k, j in zip(flips, p, d) if t
                    )
                    for i, v in enumerate(direct(d)):
                        expected[i] += fac * v / 3 ** (3 - n)
                for k, x in enumerate(expected):
                    compare(expand(x), values[k], angles)
                    count += 1
    marked = f.marked(f.Q(9), 2)
    for n in range(6):
        mean = sum((-1) ** k * comb(n, k) * Q(2, 2 * k + 3) for k in range(n + 1))
        exact = (mean + Q(2, 2 * n + 3) - Q(1, n + 1)) * 3 * PI / 6
        compare(exact, marked((1, 2, n)), [])
        count += 1
    return count


def rectangle():
    # Projection of the spherical octant with disjoint caps removed.
    a, b = Q(3, 5), Q(4, 5)

    @cache
    def C(n):
        if n < 2:
            return PI / 2 if n == 0 else Q(1)
        return Q(n - 1, n) * C(n - 2)

    @cache
    def cap(m, n, h):
        r = {0: Q(1), a: b, b: a}[h]
        if m:
            return (
                h ** (m - 1) * r ** (n + 2)
                + ((m - 1) * cap(m - 2, n, h) if m > 1 else 0)
            ) / (m + n + 1)
        if n == -1:
            return {0: PI / 2, a: PI / 2 - ANGLE, b: ANGLE}[h]
        if n == 0:
            return 1 - h
        return (n * cap(0, n - 2, h) - h * r**n) / (n + 1)

    def exact(m, n):
        return expand(C(n) * (cap(m, n, Q(0)) - cap(m, n, a)) - C(m) * cap(n, m, b))

    def boundary(m, n, u):
        return (
            expand(
                u ** (n + 2) * C(n) / (n + 2)
                - (cap(n, 1, Q(0)) - cap(n, 1, u) if not m else 0)
            )
            * (a if u == b else b) ** m
        )

    @cache
    def J(m, n):
        return expand(
            (boundary(m + 1, n, b) + boundary(n + 1, m, a) + I(m, n)) / (3 + m + n)
        )

    @cache
    def I(m, n):
        if m == n == 0:
            return PI / 5
        x = (
            expand((m - 1) * J(m - 2, n) if m > 1 else 0) - boundary(m - 1, n, b)
            if m
            else None
        )
        y = (
            expand((n - 1) * J(m, n - 2) if n > 1 else 0) - boundary(n - 1, m, a)
            if n
            else None
        )
        if m * n:
            assert expand(x - y) == 0
        return expand(x if m else y)

    x, y, z = f.X
    given = f.root_quadratic(f.ONE - f.Q(1, 25) * (9 * x * x + 16 * y * y), (0, 1))
    terms = []
    for m, n in product(range(9), repeat=2):
        if m + n > 8:
            continue
        ref = exact(m, n)
        compare(
            ref / (a ** (m + 1) * b ** (n + 1)),
            given((m, n, 0)),
            [(ANGLE, f.arb(f.Q(3, 4)).atan())],
        )
        assert I(m, n) == ref
        assert expand(J(m, n) - ref + exact(m + 2, n) + exact(m, n + 2)) == 0
        terms.append([m, n, str(I(m, n))])
    return dict(
        moments=len(terms),
        checks=[[m, n, v] for m, n, v in terms if m + n in (0, 1, 2, 8)],
    )


def pairs(records):
    key = runpy.run_path(str(HERE / "2026-12-13-cartan-star.py"))["graph_key"]
    classes = Counter()
    cases = Counter()
    corner = Counter()
    for graph in records:
        C = graph["cycles"]
        E = graph["edges"]
        S = graph["slots"]
        assert not any(set(e) <= set(S) for e in E)
        H = nx.Graph(E)
        merged = H.copy()
        marks = {}
        for z in S:
            i, j = [k for k, e in enumerate(E) if z in e]
            marks[z] = i, j
            x, y = sorted(H[z])
            assert not merged.has_edge(x, y)
            merged.remove_node(z)
            merged.add_edge(x, y)
            assert fmpz_mat([[r[i], r[j]] for r in C]).rank() == 1
        assert len(merged) == 8 and merged.number_of_edges() == 12
        k = key(list(merged.edges()))
        classes[k] += 1
        t = [13 + 5 * i for i in range(15)]
        for i, j in marks.values():
            t[i] = t[j] = i + j + 5
        gram = (
            fmpq_mat([[x * s for x, s in zip(row, t)] for row in C])
            * fmpq_mat(C).transpose()
        )
        inv = gram.inv()
        for term in graph["terms"]:
            if "flags" in term:
                flags = term["flags"]
                hits = sum(any(z in E[abs(h) - 1] for z in S) for h in flags if h)
                cases["marked" if not flags[-1] else f"crossings_{hits}"] += 1
                continue
            cases["dual"] += 1
            a, b = term["pair"]
            i, j = marks[a]
            l, m = marks[b]
            assert fmpz_mat([[r[i], r[l]] for r in C]).rank() == 2
            path = nx.shortest_path(H, a, b)
            direct = set(zip(path, path[1:]))
            flow = [int((x, y) in direct) - int((y, x) in direct) for x, y in E]

            def response(x, y):
                s = list(t)
                s[i] = 2 * t[i] * x
                s[j] = 2 * t[i] * (1 - x)
                s[l] = 2 * t[l] * y
                s[m] = 2 * t[l] * (1 - y)
                b = (
                    fmpq_mat([[str(h * r) for h, r in zip(s, flow)]])
                    * fmpq_mat(C).transpose()
                )
                energy = sum(h * r * r for h, r in zip(s, flow))
                return b, energy - Q(str((b * inv * b.transpose())[0, 0]))

            b0, r = response(0, 0)
            d, u = response(1, 0)
            e, v = response(0, 1)
            offset = fmpq_mat([(d - b0).tolist()[0], (e - b0).tolist()[0]])
            A = offset * inv * offset.transpose()
            assert A.det() > 0 and A[0, 0] > 0
            h, g, q = [Q(str(A[s, j])) for s, j in ((0, 0), (1, 1), (0, 1))]
            for x, y in product([Q(0), Q(1, 3), Q(1)], repeat=2):
                _, actual = response(x, y)
                assert (
                    actual
                    == r
                    + (u - r) * x
                    + (v - r) * y
                    + h * x * (1 - x)
                    + g * y * (1 - y)
                    - 2 * q * x * y
                )
                assert actual >= 0
                if not actual:
                    corner[term["j"]] += 1
    assert sorted(classes.values()) == [8, 13, 19, 22]
    assert len(corner) == 44 and set(corner.values()) == {1}
    return dict(cores=sorted(classes.values()), cases=cases, zero_corners=len(corner))


old = runpy.run_path(str(HERE / "2026-12-13-cartan-star.py"))
MOD = old["MOD"]
groups = []


def compare_density(r):
    k, m = f.identify(groups, r)
    T = [f.Q(30 * (i + 1) * (i + 4)) for i in range(12)]
    C, labels, phi, scale, lengths, flows, index = f.geometry(r, groups[k], m, T)
    point = [f.Q(1, 2), f.Q(1, 3), f.Q(1, 5)]
    t = [int(lengths[i](*point)) for i in range(15)]
    _, path = old["frame"](r["edges"])
    u, v, w = r["slots"]
    O, G, K = old["response"](r["cycles"], t, [path(w, u), path(w, v)])

    def mod(v):
        return int(v.p) * pow(int(v.q), -1, MOD) % MOD

    assert all(
        mod(flows[i][j](*point)) == int(K[j, i]) for i in range(15) for j in (0, 1)
    )
    L = old["wedge"](O, G, K, t)
    lhs = [
        int(T[-1]) * v * prod(int(T[i]) for i in labels) * int(G.det()) ** 2 % MOD
        for v in L
    ]
    sg = 1 if scale > 0 else -1
    rhs = [sg * mod(p(*point)) % MOD for p in phi]
    assert lhs == rhs and any(lhs), (r["id"], sg, lhs, rhs)
    return lhs


def ranks():
    # The determinant is affine in each entry separately. Check every endpoint.
    out = []
    for row in json.loads((CARTAN / "fractions5.json").read_text())["cores"]:
        d = row["rank"]
        M = row["floors_10_35"]
        values = [
            int(
                fmpz_mat(
                    [[M[i][j] + eps[d * i + j] for j in range(d)] for i in range(d)]
                ).det()
            )
            for eps in product((0, 1), repeat=d * d)
        ]
        a, b = min(values), max(values)
        assert a * b > 0
        out.append([d, a, b])
    return out


def run():
    stream = Path(sys.argv[1]).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((CARTAN / "star.json").read_text())["outputs_sha256"]
    )
    records = [json.loads(v) for v in stream.splitlines() if v.startswith(b"{")]
    return dict(
        graphs=pairs(records),
        determinants=ranks(),
        products=sha256(
            json.dumps([compare_density(r) for r in records]).encode()
        ).hexdigest(),
        conditional=conditional(),
        sectors=sectors(),
        angular=angular_checks(),
        round_corner=rectangle(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
