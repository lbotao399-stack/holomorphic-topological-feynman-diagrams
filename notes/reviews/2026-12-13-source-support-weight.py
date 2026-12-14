"""Two-hub forests on all simple three-connected six-loop cores and common physical sources."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import factorial, prod, comb
from pathlib import Path
import hashlib, json, sys
import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "explore/circuit-general/source-support"))
import verify

check = verify.check


def sequences(v, s=None, bound=None):
    """Sorted target degrees with excess 10−v above degree three."""
    if s is None:
        s = 10 - v
        bound = v - 4
    if not v:
        if not s:
            yield ()
        return
    for j in range(min(s, bound), -1, -1):
        for x in sequences(v - 1, s - j, j):
            yield (3 + j,) + x


def allocations(count, bounds):
    if not bounds:
        if not count:
            yield ()
        return
    for x in range(min(bounds[0], count) + 1):
        for y in allocations(count - x, bounds[1:]):
            yield (x,) + y


def graphs(degree):
    """Choose neighbors up to exchange of vertices with identical histories."""
    n = len(degree)
    rest = list(degree)
    masks = [0] * n

    def recur(j):
        if j == n:
            yield tuple((a, b) for b in range(n) for a in range(b) if masks[b] >> a & 1)
            return
        clusters = defaultdict(list)
        for k in range(j + 1, n):
            if rest[k] > n - j - 1:
                return
            if rest[k]:
                clusters[degree[k], masks[k]].append(k)
        parts = list(clusters.values())
        for picks in allocations(rest[j], tuple(map(len, parts))):
            nbr = [k for c, l in zip(parts, picks) for k in c[:l]]
            for k in nbr:
                rest[k] -= 1
                masks[k] |= 1 << j
            yield from recur(j + 1)
            for k in nbr:
                rest[k] += 1
                masks[k] ^= 1 << j

    yield from recur(0)


@cache
def labelled(seq):
    """Independent labelled count for one fixed degree list."""
    if not seq or not seq[0]:
        return 1
    if seq[0] >= len(seq):
        return 0
    total = 0
    classes = Counter(seq[1:])
    classes.pop(0, None)
    for choices in allocations(seq[0], tuple(classes.values())):
        out = []
        for (d, k), s in zip(classes.items(), choices):
            out.extend([d] * (k - s) + [d - 1] * s)
        total += prod(comb(k, s) for k, s in zip(classes.values(), choices)) * labelled(
            tuple(sorted(out, reverse=True))
        )
    return total


def is_core(G):
    """Testing every two deletions implies connectivity after zero or one as well."""
    return all(nx.is_connected(G.subgraph(set(G) - set(t))) for t in combinations(G, 2))


def list_cores(v):
    cores = []
    totals = []
    for degree in sequences(v):
        classes = defaultdict(list)
        expected = labelled(degree)
        perms = prod(factorial(i) for i in Counter(degree).values())
        actual = trials = 0
        for edges in graphs(degree):
            trials += 1
            graph = nx.Graph()
            graph.add_nodes_from(range(v))
            graph.add_edges_from(edges)
            check(tuple(graph.degree(i) for i in range(v)) == degree, "Degree")
            sig = tuple(sorted(nx.triangles(graph).values()))
            if any(nx.is_isomorphic(H, graph) for H in classes[sig]):
                continue
            classes[sig].append(graph)
            size = sum(
                1
                for _ in nx.algorithms.isomorphism.GraphMatcher(
                    graph, graph
                ).isomorphisms_iter()
            )
            check(perms % size == 0, "Orbit")
            actual += perms // size
            if is_core(graph):
                cores.append(graph)
        check(actual == expected, "Complete labelled count")
        totals.append(
            dict(
                degrees=degree,
                labelled=actual,
                trials=trials,
                classes=sum(map(len, classes.values())),
            )
        )
    return cores, totals


def sorted_edges(G):
    return sorted(tuple(sorted(e)) for e in G.edges())


def spanning(n, edges):
    # Tree test using only component labels.
    c = list(range(n))
    for a, b in edges:
        x, y = c[a], c[b]
        if x == y:
            return False
        c = [x if z == y else z for z in c]
    return len(set(c)) == 1


def dual(G):
    planar, emb = nx.check_planarity(G)
    if not planar:
        return None, None
    sides = {}
    used = set()
    H = nx.Graph()
    for a, b in sorted(emb.edges()):
        if (a, b) in used:
            continue
        j = len(H)
        face = emb.traverse_face(a, b, used)
        H.add_node(j)
        for i, v in enumerate(face):
            sides[face[i - 1], v] = j
    primal = sorted_edges(G)
    other = [tuple(sorted((sides[a, b], sides[b, a]))) for a, b in primal]
    H.add_edges_from(other)
    check(len(H) == 7 and H.number_of_edges() == len(primal) and is_core(H), "Dual")
    tested = trees = 0
    for selected in combinations(range(len(primal)), 6):
        dual_tree = spanning(7, [other[j] for j in selected])
        original_tree = spanning(
            len(G), [e for j, e in enumerate(primal) if j not in selected]
        )
        check(dual_tree == original_tree, "Tree complement")
        tested += 1
        trees += int(dual_tree)
    return H, dict(edges=other, tested=tested, trees=trees)


def width(G):
    """Minimum possible largest number of live vertices in an edge ordering."""
    edges = sorted_edges(G)
    inc = [0] * len(G)
    for i, (u, v) in enumerate(edges):
        inc[u] |= 1 << i
        inc[v] |= 1 << i
    end = (1 << len(edges)) - 1
    values = [0] * (end + 1)
    for s in range(1, end + 1):
        h = sum(0 < (s & v) < v for v in inc)
        t = s
        k = len(G)
        while t:
            bit = t & -t
            k = min(k, values[s - bit])
            if k <= h:
                break
            t -= bit
        values[s] = max(k, h)
    return values[-1]


def forest(G):
    candidates = []
    for x, y in combinations(sorted(G), 2):
        K = G.copy()
        K.remove_nodes_from((x, y))
        if nx.is_forest(K):
            check(nx.is_tree(K), "Three-connectivity")
            candidates.append((max(dict(K.degree()).values()), x, y))
    if not candidates:
        return None
    a, x, y = min(candidates)
    return dict(pair=[x, y], degree=a, choices=len(candidates), weight=2 * len(G) - 5)


def witness(G, H):
    """Choose short subdivisions, then check the actual signed volume."""
    original = sorted_edges(G)
    surplus = 6 * H + 1 - len(original)
    if surplus < 0:
        return None
    constraints = []
    for m in range(3, len(G)):
        for J in combinations(range(len(G)), m):
            subset = [j for j, (u, v) in enumerate(original) if u in J and v in J]
            need = 1 + H * (len(subset) - m + 1) - len(subset)
            if need > 0:
                constraints.append((subset, need))
    splits = next(
        marked
        for marked in combinations(range(len(original)), surplus)
        if all(len(set(marked).intersection(J)) >= r for J, r in constraints)
    )
    edges = []
    v = len(G)
    for j, (a, b) in enumerate(original):
        if j in splits:
            edges.extend([(a, v), (v, b)])
            v += 1
        else:
            edges.append((a, b))
    check(v == 6 * H - 4 and len(edges) == 6 * H + 1, "Physical size")
    B = verify.incidence(edges)
    S = Matrix([[(i + 1) ** (2 * j) for j in range(H)] for i in range(v - 1)])
    F = B * (B.transpose() * B).inv() * S
    check(B.transpose() * F == S, "Common frame")
    times = list(map(Q, range(1, len(edges) + 1)))
    D, U, _ = verify.solve(edges, times, F.tolist())
    check(D and U > 0, "Density")
    return dict(split=splits, U=str(U), density=str(D))


def main():
    values = []
    census = []
    for n in range(5, 11):
        cores, counts = list_cores(n)
        census.extend(counts)
        for G in cores:
            H, extra = dual(G)
            w = width(G)
            if H is not None:
                check(width(H) == w, "Planar widths")
            left, right = forest(G), forest(H) if H is not None else None
            steps = [block["weight"] for block in (left, right) if block]
            weight = min(steps) if steps else None
            values.append(
                dict(
                    vertices=n,
                    edges=sorted_edges(G),
                    width=w,
                    primal=left,
                    dual=extra,
                    dual_forest=right,
                    weight=weight,
                    H2=witness(G, 2),
                    H3=witness(G, 3),
                )
            )
    table = []
    for n in range(5, 11):
        group = [v for v in values if v["vertices"] == n]
        passed = [v for v in group if v["weight"]]
        table.append(
            dict(
                vertices=n,
                total=len(group),
                planar=sum(bool(v["dual"]) for v in group),
                width_three=sum(v["width"] == 3 for v in group),
                primal=sum(bool(v["primal"]) for v in group),
                both=sum(bool(v["dual_forest"] and v["primal"]) for v in group),
                dual=sum(bool(v["dual_forest"]) for v in group),
                passed=len(passed),
                wider=sum(v["width"] > 3 for v in passed),
                improved=sum(
                    v["width"] == 3 and v["weight"] < len(v["edges"]) - 2
                    for v in passed
                ),
                weights=dict(Counter(v["weight"] for v in passed)),
            )
        )
    return dict(summary=table, census=census, cores=values)


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=1))
