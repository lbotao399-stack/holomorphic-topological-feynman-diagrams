"""Check the Cartan star reduction against the unsheared trivalent form."""

import collections
import hashlib
import json
import sys
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import networkx as nx

HERE = Path(__file__).resolve().parent
CARTAN = HERE.parents[1] / "explore/five-d-cs-costello/order-six/cartan"
sys.path.insert(0, str(CARTAN))
import soft, shift, star
from fractions import Fraction as F
from math import comb, lcm
import runpy

MOD = 1000000007
HALF = (MOD + 1) // 2


def mat(rows):
    return nmod_mat(rows, MOD)


def frame(edges):
    tree = nx.Graph()
    tree.add_nodes_from(sum((list(pair) for pair in edges), []))
    chords = []
    for a, b in reversed(edges):
        if nx.has_path(tree, a, b):
            chords.append((a, b))
        else:
            tree.add_edge(a, b)

    def route(a, b, closed=False):
        path = nx.shortest_path(tree, a, b)
        arcs = set(zip(path, path[1:]))
        if closed:
            arcs.add((b, a))
        return [int((u, v) in arcs) - int((v, u) in arcs) for u, v in edges]

    return [route(b, a, True) for a, b in chords], route


def sign(edges, cycles):
    B = [[int(i == a) - int(i == b) for a, b in edges] for i in range(12)]
    d = fmpz_mat(B + cycles).det()
    assert d
    return 1 if d > 0 else -1


def scale(C, t):
    return mat([[x * r for x, r in zip(row, t)] for row in C.tolist()])


def response(cycles, t, flows):
    C = mat(cycles)
    T = scale(C, t)
    G = T * C.transpose()
    K = mat(flows)
    return C, G, K - ((K * T.transpose()) * G.inv()) * C


def wedge(C, G, K, t, vel=None):
    # Coefficients of Pfaffian (or one-index deletions) times both
    # holomorphic blocks in the chart omitting the last resistance.
    g = C.nrows()
    inv = G.inv()
    H = []
    for a in range(2):
        B = scale(C, K.tolist()[a])
        if vel is not None:
            v = scale(C, t) * mat([[z[a]] for z in vel])
            B = mat([x + y for x, y in zip(v.tolist(), B.tolist())])
        H.extend(r[:-1] for r in (-inv * B).tolist())
    H = mat(H)
    red, rank = H.rref()
    assert rank == 2 * g
    pivots = {next(i for i, x in enumerate(r) if x) for r in red.tolist()[:rank]}
    free = sorted(set(range(H.ncols())) - pivots)
    R = mat(H.tolist() + [[int(i == j) for j in range(H.ncols())] for i in free])
    Z = R.inv().transpose().tolist()[rank:]
    diffs = [scale(C, list(z[-(len(t) - 1) :]) + [0]) * C.transpose() for z in Z]
    omega = {}
    for a, b in combinations(range(len(free)), 2):
        D = diffs[a] * inv * diffs[b]
        omega[a, b] = ((-HALF) * (D - D.transpose())).tolist()

    @lru_cache(None)
    def pf(rows, cols):
        if not rows:
            return 1
        i, *others = rows
        total = 0
        for x, j in enumerate(others):
            rest = tuple(others[:x] + others[x + 1 :])
            for (u, a), (v, b) in combinations(enumerate(cols), 2):
                minor = pf(rest, cols[:u] + cols[u + 1 : v] + cols[v + 1 :])
                total += (-1) ** (x + u + v - 1) * int(omega[a, b][i][j]) * minor
        return total % MOD

    # The positive radial orientation drops the last edge with sign (-1)^(m-1).
    norm = (-1) ** (len(t) - 1) * int(R.det()) * pow(int(t[-1]), -1, MOD)
    return tuple(
        (-1) ** i
        * norm
        * pf(
            tuple(r for r in range(g) if g % 2 == 0 or r != i), tuple(range(len(free)))
        )
        % MOD
        for i in range(g if g % 2 else 1)
    )


def check_form(j, edges, vertices, n, record, term, vel):
    local = []
    if n == 1:
        a, b, c = vertices
        local = [(b, c), (c, a), (a, b)]
        fold = lambda i: c if i in vertices else i
    else:
        x, y = sorted(set(range(13)) - set(vertices))
        u, v = [
            next(i for a, b in edges for i, k in [(a, b), (b, a)] if k == c and i < 10)
            for c in [y, x]
        ]
        local = [(y, u), (v, x), (x, y)]
        fold = lambda i: i
    idx = [
        next(k for k, edge in enumerate(edges) if set(e) == set(edge)) for e in local
    ]
    outer = {i: (fold(a), fold(b)) for i, (a, b) in enumerate(edges) if i not in idx}
    target = record["edges"]
    source = nx.Graph(list(outer.values()))
    maps = nx.isomorphism.GraphMatcher(source, nx.Graph(target)).isomorphisms_iter()
    order = min(maps, key=lambda d: [d[i] for i in sorted(d)])
    perm = [
        next(i for i, (a, b) in outer.items() if {order[a], order[b]} == set(e))
        for e in target
    ]
    assert sorted(idx + perm) == list(range(18))
    t = [1 + (461 * x + 173 * x * x + 31 * j * x) % 9803 for x in range(1, 19)]
    full, path = frame(edges)
    particular = [path(12, i) for i in (10, 11)]
    C, M, K = response(full, t, particular)
    (lhs,) = wedge(C, M, K, t, vel)
    lhs = lhs * sign(edges, full) % MOD
    _, path = frame(target)
    x, y, z = record["slots"]
    R = [path(z, x), path(z, y)]
    tt = [t[i] for i in perm]
    if n == 1:
        T = sum(t[i] for i in idx)
        for i, k in enumerate(term["flags"]):
            if not k:
                continue
            h = abs(k) - 1
            tt[h] = (
                tt[h] + t[idx[(i + 1) % 3]] * t[idx[(i + 2) % 3]] * pow(T, -1, MOD)
            ) % MOD
    O, G, P = response(record["cycles"], tt, R)
    L = wedge(O, G, P, tt)
    if n == 1:
        assert int(M.det()) == T * int(G.det()) % MOD

        def flag(k, r):
            return (1 if k > 0 else -1) * int(r[abs(k) - 1]) if k else 0

        def pair(r):
            a, b, _ = term["flags"]
            return -flag(b, r), flag(a, r)

        W = [
            sum(t[k] * v for k, v in zip(idx, d)) * pow(T, -1, MOD) % MOD
            for d in zip(*term["vectors"][-1])
        ]
        AB = [pair(r) for r in O.tolist()]
        U, V = zip(*(pair(r) for r in P.tolist()))

        def bracket(r):
            return W[0] * r[1] - W[1] * r[0]

        value = sum(
            r * (a * bracket(V) - b * bracket(U)) for r, (a, b) in zip(L, AB)
        ) * pow(2 * T * T, -1, MOD)
    else:
        u, v = term["pair"]
        # Voltage drop for unit through current in the isolated quotient.
        E = response(record["cycles"], tt, [path(v, u)])[2].tolist()[0]
        T = (sum(t[i] for i in idx) + sum(int(s) ** 2 * r for s, r in zip(E, tt))) % MOD
        assert int(M.det()) == T * int(G.det()) % MOD
        h = [r * z for r, z in zip(tt, term["weights"][-1])]
        value = sum(
            b * sum(v * r for v, r in zip(row, h))
            for b, row in zip(L, record["cycles"])
        )
        value *= pow(t[idx[2]], 4, MOD) * pow(2 * T**7, -1, MOD)
    right = value * (1 if term["signed_denominator"] > 0 else -1) % MOD
    assert lhs == right and lhs, (j, lhs, right)
    return lhs


def shifted(v):
    k, _, a, d, b, f, c = v
    return [
        108 * a - 94 * k + 12 * d + 960 * f,
        108 * b - 7 * k - 6 * d + 60 * f,
        108 * c,
    ]


def optimize(groups):
    old = runpy.run_path(str(HERE / "2026-12-13-cartan-shift.py"))
    rr, search = old["rr"], old["search"]
    constraints = collections.Counter()
    forced = sextic = 0
    for rows in groups:
        basis = rr([[v[i] for i in (6, 2, 4, 0, 3, 5)] for v in rows], False)
        sextic += int(bool(basis[0][0]))
        forced += int(len(basis) == 5 and not basis[0][0])
        B = [r[1:] for r in basis if r[0] == 0]
        eqs = [(*z, 0, 0, 0, 0, 0, 0, x) for x, y, *z in B] + [
            (0, 0, 0, *z, 0, 0, 0, y) for x, y, *z in B
        ]
        constraints[rr(eqs)] += 1
        eqs = []
        for r, s in combinations(B, 2):

            def det(i, j):
                return r[i] * s[j] - r[j] * s[i]

            eqs.append(
                [det(i, 1) for i in (2, 3, 4)]
                + [det(0, i) for i in (2, 3, 4)]
                + [det(2, 3), det(2, 4), det(3, 4), det(0, 1)]
            )
        constraints[rr(eqs)] += 1
    assert forced > sextic
    best = search(constraints, 47)
    assert max(best.values()) == 47 and len(best) == 3
    sol = []
    for plane in best:
        assert all(
            plane[j][j] and sum(bool(x) for x in plane[j][:-1]) == 1
            for j in (0, 1, 3, 4, 6)
        )

        def val(j):
            return F(-plane[j][-1], plane[j][j])

        assert val(6) == val(0) * val(4) - val(1) * val(3)
        eqs = []
        for i in (0, 1):
            r = [F(0)] * 10
            r[2] = val(3 + i)
            r[5] = -val(i)
            r[7 + i] = F(1)
            den = lcm(*(x.denominator for x in r))
            eqs.append(tuple(int(x * den) for x in r))
        plane = rr(plane + tuple(eqs))
        if plane is not None:
            assert len(plane) == 9
            sol.append([str(val(i)) for i in range(6)])
    assert len(sol) == 2
    return dict(
        forced=forced,
        sextic=sextic,
        systems=len(constraints),
        relaxed_faces=len(best),
        max_saved=max(best.values()),
        solutions=sorted(sol),
    )


def graph_key(edges):
    # Individualize a vertex in the first tied cell and refine all cells by
    # neighbour counts. Minimize over the remaining choices exactly.
    graph = nx.Graph(edges)

    def refine(cells):
        while True:
            result = []
            for cell in cells:
                parts = collections.defaultdict(list)
                for i in cell:
                    key = tuple(sum(j in graph[i] for j in z) for z in cells)
                    parts[key].append(i)
                result.extend(parts[k] for k in sorted(parts))
            if len(result) == len(cells):
                break
            cells = result
        k = next((h for h, z in enumerate(cells) if len(z) > 1), None)
        if k is None:
            return tuple(int(a[0] in graph[b[0]]) for a, b in combinations(cells, 2))

        def split(i):
            return [[i], [x for x in cells[k] if i != x]]

        return min(refine(cells[:k] + split(i) + cells[k + 1 :]) for i in cells[k])

    return refine([list(graph)])


def run():
    support, raw, points, _ = shift.residual(shift.polynomial_tables())
    cores = {
        g["core"]: tuple((p[0], p[-1]) for p in g["chains"])
        for g in soft.load("graphs_10")
    }
    seen = collections.defaultdict(list)
    groups = collections.defaultdict(list)
    signs = collections.Counter()
    digest = hashlib.sha256()
    plain = []
    six = {}
    for (j, g, m, old, _), line in zip(raw, points, strict=True):
        _, edges = soft.census.expanded_graph(cores[g], [k + 1 for k in m], 10)
        data = list(map(int, line.split()))[145:]
        r = [data[i : i + 36] for i in range(0, len(data), 36)]
        velocities = list(zip(*(shifted(v) for v in zip(*r))))
        D = old * 108 // 180
        # A triangle in the completion either includes the root or avoids it.
        graph = nx.Graph(edges + [(i, 13) for i in range(10, 13)])
        triangles = [s for s in nx.enumerate_all_cliques(graph) if len(s) == 3]
        if not triangles:
            six[j] = support[j]
            if any(any(shifted(v)) for v in six[j]):
                plain.append([j, g, m, D, velocities])
            continue
        (triangle,) = triangles
        n = 5 if 13 in triangle else 1
        vertices = (
            sorted(set(range(14)) - set(triangle)) if n == 5 else sorted(triangle)
        )
        generic = [
            [(170 * i + 71 * j) % 263, (7 * i * i + 43 * j) % 211] for i in range(18)
        ]
        if n == 1 and vertices[2] >= 10:
            a, b, c = vertices
            p = soft.mom[c - 10]

            def arc(x, y):
                return (
                    (edges.index((x, y)), 1)
                    if (x, y) in edges
                    else (edges.index((y, x)), -1)
                )

            h, s = arc(b, c)
            k, t = arc(c, a)
            generic[k] = [t * (s * u + v) for u, v in zip(generic[h], p)]
            # Use original velocity coordinates for the marked combination.
            l, z = arc(a, b)

            def trans(row):
                def d(i):
                    return p[0] * row[2 * i + 1] - p[1] * row[2 * i]

                assert s * d(h) == t * d(k)
                return 3 * s * d(h) + z * d(l)

            c0, a0, b0 = support[j]
            assert a0 == b0
            v = [trans(row) for row in r]
            assert v == [x - 3 * y for x, y in zip(c0, a0)]
            support[j] = [v]
        # Keep the three physical rows. Append a generic velocity to expose
        # a sign even when a particular detector row is identically zero.
        k = star.insert(seen, j, edges, n, vertices, D, velocities + [sum(generic, [])])
        record = next(rec for group in seen.values() for rec in group if rec["id"] == k)
        term = record["terms"][-1]
        value = check_form(j, edges, vertices, n, record, term, generic)
        signs[f'{n},{1 if term["signed_denominator"]>0 else -1}'] += 1
        digest.update(f"{j} {k} {value}\n".encode())
        term["vectors" if n == 1 else "weights"].pop()
        groups[k].extend(support[j])
    records = sorted(
        [r for group in seen.values() for r in group], key=lambda r: r["id"]
    )
    assert len(set(graph_key(r["edges"]) for r in records)) == len(records) == 62
    stream = "".join(
        json.dumps(r, separators=(",", ":")) + "\n" for r in plain + records
    )
    check = hashlib.sha256(stream.encode()).hexdigest()
    assert check == json.loads((CARTAN / "star.json").read_text())["outputs_sha256"]

    def ranks(matrices):
        return dict(
            sorted(
                collections.Counter(
                    fmpz_mat([shifted(v) for v in M]).rank() for M in matrices.values()
                ).items()
            )
        )

    h5, h6 = ranks(groups), ranks(six)
    assert h5 == {1: 2, 2: 57, 3: 3} and h6 == {0: 1, 1: 42, 2: 543, 3: 13}
    beta = sum(F((-1) ** k * comb(6, k), 30 * (2 * k + 1)) for k in range(7))
    assert beta == F(512, 45045)
    return dict(
        prime=MOD,
        signs=dict(sorted(signs.items())),
        checks=sum(signs.values()),
        form_sha256=digest.hexdigest(),
        rows_sha256=check,
        dual_factor=str(beta),
        five=h5,
        six=h6,
        grouped=optimize(list(groups.values()) + list(six.values())),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
