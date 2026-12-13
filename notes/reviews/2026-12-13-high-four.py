"""Four-loop Burnside count using fixed length vectors and cographic flats. Standard library."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod, isqrt
from pathlib import Path
import json
from hashlib import sha256
import sys

PRIME = 2147483647


def pair(i, j):
    return (i, j) if i < j else (j, i)


def components(vertices, edges):
    # Include isolated vertices.
    parts = {i: i for i in vertices}
    for i, j in edges:
        if i not in parts or j not in parts:
            continue
        a, b = parts[i], parts[j]
        if a != b:
            for k in parts:
                if parts[k] == a:
                    parts[k] = b
    return len(set(parts.values()))


def add_last_chord(edges):
    # Pick endpoints at old vertices or in the interiors of old edges.
    n = 1 + max(max(e) for e in edges)
    for a, b in combinations_with_replacement(range(n + len(edges)), 2):
        if a == b < n:
            continue
        segments = [[i, j] for i, j in edges]
        ends = []
        new = n
        for v in (a, b):
            if v < n:
                ends.append(v)
            else:
                segments[v - n].insert(-1, new)
                ends.append(new)
                new += 1
        yield tuple(
            [pair(i, j) for chain in segments for i, j in zip(chain, chain[1:])] + [pair(*ends)]
        )


def canonical(edges):
    # Relabel by increasing degrees, then take the least sorted list of edges.
    counts = Counter(v for e in edges for v in e)
    degrees = tuple(sorted(counts.values()))
    order = sorted(counts, key=counts.get)
    alpha = {old: new for new, old in enumerate(order)}
    normal = tuple(pair(alpha[i], alpha[j]) for i, j in edges)
    rep = min(
        tuple(sorted(pair(p[i], p[j]) for i, j in normal)) for p in vertex_candidates(degrees)
    )
    return degrees, rep


@cache
def vertex_candidates(degrees):
    return tuple(
        p for p in permutations(range(len(degrees))) if tuple(degrees[j] for j in p) == degrees
    )


@cache
def catalog(loop):
    if loop == 2:
        return (((3, 3), ((0, 1),) * 3),)
    old = catalog(loop - 1)
    return tuple(sorted({canonical(new) for _, edges in old for new in add_last_chord(edges)}))


def shapes():
    for degrees, edges in catalog(4):
        n = len(degrees)
        assert 2 <= n <= 6 and len(edges) == n + 3 and degrees[0] >= 3 and degrees[-1] <= 5
        assert all(components(set(range(n)) - {i}, edges) == 1 for i in range(n))
        vertex_aut = tuple(
            p
            for p in vertex_candidates(degrees)
            if tuple(sorted(pair(p[i], p[j]) for i, j in edges)) == edges
        )
        yield degrees, edges, vertex_aut


def terminal(n, edges):
    E = set(edges)
    nodes = set(range(n))
    while len(nodes) > 2:
        adj = {i: set() for i in nodes}
        for i, j in E:
            adj[i].add(j)
            adj[j].add(i)
        assert min(map(len, adj.values())) >= 2
        candidates = [v for v in nodes if len(adj[v]) == 2]
        if not candidates:
            break
        v = min(candidates)
        a, b = adj[v]
        nodes.remove(v)
        E.remove(pair(a, v))
        E.remove(pair(v, b))
        E.add(pair(a, b))
    if len(nodes) == 2:
        return "SP"
    if len(nodes) == 4:
        assert len(E) == 6
        return "K4"
    if len(nodes) == 5:
        assert sorted(map(len, adj.values())) == [3, 3, 3, 3, 4]
        return "W4"
    assert len(nodes) == 6 and len(E) == 9
    triangles = sum(
        all(pair(i, j) in E for i, j in combinations(t, 2)) for t in combinations(nodes, 3)
    )
    assert triangles in (0, 2)
    return "prism" if triangles else "K33"


def flats(n, edges):
    # Retain only maximal subsets of the same cographic rank 1,2 or 3.
    m = len(edges)
    ranks = []
    for t in range(1 << m):
        retained = [e for i, e in enumerate(edges) if not (t >> i) & 1]
        ranks.append(t.bit_count() + 1 - components(range(n), retained))
    assert ranks[0] == 0 and ranks[-1] == 4 and min(ranks[1:]) >= 1
    return [
        (mask, r)
        for mask, r in enumerate(ranks)
        if 0 < r < 4
        and mask.bit_count() > r
        and all(ranks[mask | (1 << i)] > r for i in range(m) if not (mask >> i) & 1)
    ]


def group(edges, vertex_aut):
    m = len(edges)
    bundles = defaultdict(list)
    for t, e in enumerate(edges):
        bundles[e].append(t)
    for p in vertex_aut:
        slots = [bundles[pair(p[i], p[j])] for i, j in bundles]
        for lists in product(*(permutations(ids) for ids in slots)):
            g = sum(lists, ())
            assert sorted(g) == list(range(m))
            cycles = []
            for t in range(m):
                if any((mask >> t) & 1 for mask in cycles):
                    continue
                mask = 0
                j = t
                while not (mask >> j) & 1:
                    mask |= 1 << j
                    j = g[j]
                cycles.append(mask)
            reverse = {i for i, (a, b) in enumerate(edges) if i == g[i] and p[a] == b}
            yield p, tuple(cycles), reverse


def fixed(D, m, flats, cycles):
    # A fixed word is constant on each cycle of the edge action.
    t = len(cycles)
    ws = [part.bit_count() for part in cycles]
    suffix = [sum(ws[i:]) for i in range(t + 1)]
    limits = [[] for _ in cycles]
    for mask, rank in flats:
        seats = [(j, (mask & part).bit_count()) for j, part in enumerate(cycles) if mask & part]
        limits[seats[-1][0]].append((seats, D * rank))
    chosen = [0] * t
    count = 0
    interior = [0] * m
    midpoints = [0] * m
    single = [(j, u.bit_length() - 1) for j, u in enumerate(cycles) if u.bit_count() == 1]

    def visit(i, remaining):
        nonlocal count
        if i == t:
            assert remaining == 0
            count += 1
            for j, b in single:
                interior[b] += chosen[j] - 1
                midpoints[b] += 1 - chosen[j] % 2
            return
        lower = max(1, -((D * suffix[i + 1] - remaining) // ws[i]))
        upper = min(D, (remaining - suffix[i + 1]) // ws[i])
        for a in range(lower, upper + 1):
            chosen[i] = a
            if all(sum(chosen[k] * w for k, w in cols) <= limit for cols, limit in limits[i]):
                visit(i + 1, remaining - ws[i] * a)

    visit(0, 4 * D + 1)
    return count, interior, midpoints


def one(D, degrees, edges, vertex_aut):
    n = len(degrees)
    m = len(edges)
    cuts = flats(n, edges)
    group_order = len(vertex_aut) * prod(factorial(x) for x in Counter(edges).values())
    cubic = max(degrees) == 3
    if cubic:
        roots = (2, 3)
    elif degrees[-2] == 3:
        roots = (degrees[-1],)
    else:
        roots = ()

    def contribution(p, cycles, reverse):
        count, inside, midpoints = table[cycles]
        total = {"all": count}
        if cubic:
            total["cubic"] = count
        for d in roots:
            if d == 2:
                r = sum(b if i in reverse else a for i, (a, b) in enumerate(zip(inside, midpoints)))
            else:
                r = count * sum(i == x and degrees[i] == d for i, x in enumerate(p))
            total[str(d)] = r
        return total

    table = {}
    sums = Counter()
    num = 0
    for p, cycles, reverse in group(edges, vertex_aut):
        if cycles not in table:
            table[cycles] = fixed(D, m, cuts, cycles)
        terms = contribution(p, cycles, reverse)
        if num == 0:
            assert p == tuple(range(n)) and len(cycles) == m and not reverse
            direct = terms
        sums.update(terms)
        num += 1
    assert num == group_order and all(a % group_order == 0 for a in sums.values())
    return dict(
        degrees=degrees,
        edges=edges,
        type=terminal(n, edges),
        automorphisms=group_order,
        flats=len(cuts),
        fixed_sum=dict(sums),
        identity=direct,
    )


def run(D):
    rows = []
    for a, b, c in shapes():
        rows.append(one(D, a, b, c))
    total = {}
    for terminal_type in ("SP", "K4", "W4", "K33", "prism", "all"):
        cells = {}
        for kind in ("all", "cubic", "2", "3", "4", "5"):
            count = 0
            mass = F(0)
            for row in rows:
                if terminal_type != "all" and row["type"] != terminal_type:
                    continue
                count += row["fixed_sum"].get(kind, 0) // row["automorphisms"]
                mass += F(row["identity"].get(kind, 0), row["automorphisms"])
            cells[kind] = [count, str(mass)]
        cells["rooted"] = [
            sum(cells[str(j)][0] for j in range(2, 6)),
            str(sum(F(cells[str(j)][1]) for j in range(2, 6))),
        ]
        total[terminal_type] = cells
    return dict(results=total, skeletons=rows)


def independent_census(D):
    sys.path.insert(
        0, str(Path(__file__).resolve().parents[2] / "explore/circuit-general/high-four/census")
    )
    from enumerate_four import census

    return census(D)


def nodal(D, edges):
    from flint import nmod_mat

    n = 4 * D - 2
    m = 4 * D + 1
    p = PRIME
    T = [(i + 2) ** 3 + 19 * (i + 1) for i in range(m)]
    S = [pow(x, -1, p) for x in T]
    B = nmod_mat([[int(i == v) - int(j == v) for i, j in edges] for v in range(n - 1)], p)
    K = nmod_mat([[v * int(i == j) for i in range(m)] for j, v in enumerate(S)], p)
    L = K * B.transpose()
    R = B * L
    if not R.det():
        return None
    P = L * R.inv()
    M = P * B * K - K
    # Detect four independent rows of the current response to a voltage defect.
    A, r = M.transpose().rref()
    assert r == 4
    pivots = [next(j for j in range(m) if A[i, j]) for i in range(r)]
    rows = [[int(M[i, j]) for j in range(m - 1)] for i in pivots]
    return P, rows


@cache
def balanced(D, support):
    from flint import nmod_mat

    p = PRIME
    n = 4 * D - 2
    data = [[0] * D for i in range(n)]
    for i, v in enumerate(support[:-1]):
        base = i + 2
        data[v] = [pow(base, j + 1, p) for j in range(D)]
    data[support[-1]] = [-sum(col) for col in zip(*data)]
    A = nmod_mat(data[:-1], p)
    assert A.rank() == D
    return A


def jacobian(D, support, system):
    from flint import nmod_mat

    if system is None:
        return 0
    P, rows = system
    ys = (P * balanced(D, support)).tolist()
    flows = [[int(x) for x in col] for col in zip(*ys)]
    if any(0 in col for col in flows):
        return 0
    derivative = nmod_mat(
        [[a * b % PRIME for a, b in zip(row, col)] for row in rows for col in flows], PRIME
    )
    return int(derivative.det())


@cache
def structure(edges, n):
    core = canonical(edges)
    p0, G = core
    assert tuple(sorted(edges)) == G
    return core, flats(n, edges)


@cache
def actions(edges, degrees):
    # Vertex relabellings act on the unordered multiset of decorated endpoint pairs.
    return tuple(
        p
        for p in vertex_candidates(degrees)
        if tuple(sorted(pair(p[i], p[j]) for i, j in edges)) == edges
    )


def compare_graph(D, g, seen, records):
    n = 4 * D - 2
    edges = tuple(g["edges"])
    deg = Counter(x for a in edges for x in a)
    assert len(set(edges)) == len(edges) == 4 * D + 1
    assert set(deg) == set(range(n))
    assert all(a < b for a, b in edges) and min(deg.values()) >= 2
    base = tuple(i for i in range(n) if deg[i] > 2)
    s = len(base)
    assert base == tuple(range(s))
    degrees = tuple(deg[i] for i in base)
    paths = tuple(g["chains"])
    skeleton = tuple((t[0], t[-1]) for t in paths)
    lengths = tuple(len(t) - 1 for t in paths)
    assert lengths == tuple(g["lengths"])
    assert tuple(sorted(pair(i, j) for t in paths for i, j in zip(t, t[1:]))) == edges
    assert sorted(i for t in paths for i in t[1:-1]) == list(range(s, n))
    assert tuple(range(s, n)) == tuple(g["bivalent"])
    assert tuple(sorted(skeleton)) == skeleton
    key, cuts = structure(skeleton, s)
    assert degrees == key[0] and g["core"] == terminal(s, skeleton)
    assert all(1 <= length <= D for length in lengths)
    assert all(
        sum(v for j, v in enumerate(lengths) if mask >> j & 1) <= D * rank for mask, rank in cuts
    )
    bundles = defaultdict(list)
    for t in paths:
        bundles[t[0], t[-1], len(t)].append(t)
    fixed = []
    decorated = []
    raw = tuple(sorted(k for k, chains in bundles.items() for _ in chains))
    for p in actions(skeleton, degrees):
        image = tuple(sorted((*pair(p[i], p[j]), w) for i, j, w in raw))
        decorated.append(image)
        if image == raw:
            fixed.append(p)
    cid = key, min(decorated)
    assert cid not in seen
    seen.add(cid)
    expected = {i: set() for i in range(n)}
    # Every image of a path of a given length is possible in the target bundle.
    for p in fixed:
        for path in paths:
            i, j = p[path[0]], p[path[-1]]
            for t in bundles[(*pair(i, j), len(path))]:
                for u, v in zip(path, t if i < j else t[::-1], strict=True):
                    expected[u].add(v)
    order = len(fixed) * prod(factorial(len(ts)) for ts in bundles.values())
    assert order == g["aut"]
    all_orbits = set(tuple(sorted(orbit)) for orbit in expected.values())
    assert all_orbits == set(map(tuple, g["orbits"]))
    eligible = {i for i in range(n) if all(q == i or d <= 3 for q, d in deg.items())}
    assert eligible == {j for r in g["roots"] for j in r["orbit"]}
    assert len(g["roots"]) == len({tuple(sorted(expected[v])) for v in eligible})
    assert g["cubic"] == (max(degrees) == 3)
    tally = records[key]
    tally["all", 0] += 1
    tally["all", 1] += F(1, order)
    if g["cubic"]:
        tally["cubic", 0] += 1
        tally["cubic", 1] += F(1, order)
    for r in g["roots"]:
        v = r["vertex"]
        d = deg[v]
        assert d == r["degree"] and r["cycles"] == 5 - d and r["outputs"] == 4 * D - 11 + d
        assert set(r["support"]) == set(range(s, n)) | {v}
        assert len(r["support"]) == r["outputs"] + 1
        assert expected[v] == set(r["orbit"]) and order == r["stabilizer"] * len(expected[v])
        tally[str(d), 0] += 1
        tally[str(d), 1] += F(1, r["stabilizer"])


def perm_sign(p):
    seen = set()
    n = 0
    for v in range(len(p)):
        if v in seen:
            continue
        n += 1
        while v not in seen:
            seen.add(v)
            v = p[v]
    return (-1) ** (len(p) - n)


def internal(paths, root):
    # Dropping a bivalent root cuts out its entire unrooted chain after
    # pruning. Dropping an endpoint removes all the incident chains.
    E = [(t[0], t[-1]) for t in paths if root not in t]
    while True:
        degrees = Counter(i for e in E for i in e)
        v = next((i for i, k in degrees.items() if k < 3), None)
        if v is None:
            break
        mates = [j + i - v for i, j in E if v in (i, j)]
        E = [e for e in E if v not in e]
        if len(mates) == 2:
            E.append(pair(*mates))
        elif mates == [v]:
            assert not E
            return "cycle"
    assert all(d == 3 for d in degrees.values())
    hubs = len(degrees)
    loops = sum(i == j for i, j in E)
    if not hubs:
        return "tree"
    if hubs == 2:
        return "dumbbell" if loops else "theta"
    assert hubs == 4
    if loops:
        return "cubic-4-loops-" + str(loops)
    return "K4" if len(set(E)) == 6 else "doubled-opposites"


def root_sign(D, g, v):
    from enumerate_four import rooted

    moved = rooted(D, g, v)
    n = 4 * D - 2
    edges = g["edges"]
    nv = moved["vertex_labels"]
    assert nv[v] == n - 1 and sorted(nv) == list(range(n))
    assert perm_sign(nv) == (-1) ** (n - 1 - v)
    assert set(moved["support"]) == {n - 1} | {nv[i] for i in g["bivalent"]}
    reorder = moved["old_edges"]
    for new, old, s in zip(moved["edges"], reorder, moved["directions"]):
        a, b = edges[old]
        assert (nv[a], nv[b]) == new[::s]
    expected = (
        perm_sign(reorder) if D % 2 == 0 else (-1) ** (n - 1 - v + sum(a == v for a, b in edges))
    )
    assert moved["orientation"] == expected
    return expected


def compare(D, rows, nodal_test):
    records = defaultdict(Counter)
    profiles = Counter()
    seen = set()
    digest = sha256()
    systems = 0
    for index, g in enumerate(independent_census(D)):
        assert index == g["index"]
        compare_graph(D, g, seen, records)
        for r in g["roots"]:
            v = r["vertex"]
            kind = internal(g["chains"], v)
            assert kind == r["internal"]
            profiles[kind, root_sign(D, g, v)] += 1
        if nodal_test:
            chart = nodal(D, g["edges"])
            slots = [g["bivalent"]] + [r["support"] for r in g["roots"] if r["degree"] > 2]
            for support in slots:
                v = jacobian(D, support, chart)
                assert v, (D, index, support)
                digest.update(str((g["index"], tuple(support), v)).encode() + b"\n")
                systems += 1
    assert len(records) == (16 if D == 4 else 17)
    for row in rows:
        k = row["degrees"], row["edges"]
        for kind in ("all", "cubic", "2", "3", "4", "5"):
            assert row["fixed_sum"].get(kind, 0) == records[k][kind, 0] * row["automorphisms"]
            assert row["identity"].get(kind, 0) == records[k][kind, 1] * row["automorphisms"]
    proof = dict(
        records=len(seen),
        after_deletion={
            key: [profiles[key, s] for s in (-1, 1)] for key in sorted({t for t, s in profiles})
        },
    )
    if nodal_test:
        assert systems == (6066 if D == 4 else 42483)
        proof.update(prime=PRIME, supported_systems=systems, sha256=digest.hexdigest())
    return proof


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--burnside-only", action="store_true")
    mode.add_argument("--no-density", action="store_true")
    args = parser.parse_args()
    assert not any(PRIME % i == 0 for i in range(2, isqrt(PRIME) + 1))
    data = dict(skeleton_counts=[len(catalog(i)) for i in (2, 3, 4)])
    for D in (4, 5):
        section = run(D)
        if not args.burnside_only:
            section["comparison"] = compare(D, section["skeletons"], not args.no_density)
        data[str(D)] = section
        print(D, section["results"]["all"], section.get("comparison", ""), flush=True)
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(data, indent=2) + "\n"
    if args.write:
        path.write_text(text)
    else:
        expected = json.loads(path.read_text())
        for d in ("4", "5"):
            if args.burnside_only:
                del expected[d]["comparison"]
            if args.no_density:
                saved = expected[d]["comparison"]
                expected[d]["comparison"] = dict(
                    records=saved["records"], after_deletion=saved["after_deletion"]
                )
        assert json.loads(text) == expected
