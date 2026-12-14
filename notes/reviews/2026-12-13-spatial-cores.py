"""Second core census by contraction and simultaneous flow and voltage tests."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
import networkx as nx
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix
import json


def add(graph, groups):
    key = tuple(sorted(graph.degree(u) for u in graph)), tuple(
        sorted(nx.triangles(graph).values())
    )
    bucket = groups[key]
    if all(not nx.is_isomorphic(graph, h) for h in bucket):
        bucket.append(graph)


@cache
def classes(seq):
    if not seq:
        return [nx.Graph()]
    groups = defaultdict(list)
    keys = set()
    for A in combinations(range(1, len(seq)), seq[0]):
        rem = tuple(seq[i] - int(i in A) for i in range(1, len(seq)))
        if min(rem, default=0) < 0:
            continue
        key = tuple(sorted(rem, reverse=True))
        if key in keys:
            continue
        keys.add(key)
        # Add last vertex in all admissible ways, with no prescribed labels.
        for H in classes(key):
            for B in combinations(list(H), seq[0]):
                if sorted([H.degree(v) + int(v in B) for v in H], reverse=True) != list(
                    seq[1:]
                ):
                    continue
                G = H.copy()
                G.add_node(len(H))
                G.add_edges_from((v, len(H)) for v in B)
                add(G, groups)
    return [g for b in groups.values() for g in b]


def contract(graphs):
    groups = defaultdict(list)
    for G in graphs:
        for u, v in G.edges():
            if set(G[u]).isdisjoint(G[v]):
                H = nx.contracted_nodes(G, u, v, self_loops=False)
                add(H, groups)
    return [g for b in groups.values() for g in b]


def dual(G):
    # Search for a cellular spherical rotation. No embedding routine.
    rots = []
    for u in G:
        N = list(G[u])
        rots.append([(N[0], *p) for p in permutations(N[1:])])
    target = 2 + G.number_of_edges() - len(G)
    for sigma in product(*rots):
        f = {}
        for u, cyclic in zip(G, sigma):
            for i, v in enumerate(cyclic):
                f[v, u] = (u, cyclic[i - 1])
        tag = {}
        faces = 0
        while f:
            e = next(iter(f))
            while e in f:
                tag[e] = faces
                e = f.pop(e)
            faces += 1
        if faces == target:
            return nx.Graph([(tag[i, j], tag[j, i]) for i, j in G.edges()])
    return None


def test_deletion(G):
    # Two vertices must delete exactly eight edges in any triconnected
    # six-loop graph for the connected remainder to be acyclic.
    assert nx.node_connectivity(G) >= 3
    pairs = []
    for x, y in combinations(G, 2):
        if (
            G.degree(x) + G.degree(y) - G.has_edge(x, y)
            == G.number_of_edges() - len(G) + 3
        ):
            deg = max(
                G.degree(v) - G.has_edge(x, v) - G.has_edge(y, v)
                for v in G
                if v not in [x, y]
            )
            pairs.append((deg, x, y))
    return (len(pairs), min(pairs)[0]) if pairs else (0, None)


def width_leq(G, w):
    # Reach only states of width at most w.
    E = list(G.edges())
    neighbours = [sum(1 << i for i, e in enumerate(E) if v in e) for v in G]
    both = (1 << len(E)) - 1

    @cache
    def works(x):
        if x == both:
            return True
        if sum(bool(m & x and m & ~x) for m in neighbours) > w:
            return False
        return any(works(x | (1 << i)) for i in range(len(E)) if x >> i & 1 == 0)

    return works(0)


def matrix(E, t, S, omit):
    # Lexicographic spanning tree with the required singleton first.
    B = Matrix([[int(i == a) - int(i == b) for i in range(len(S) - 1)] for a, b in E])
    rows = B.tolist()
    tree = [omit]
    for j in range(len(E)):
        if j != omit and Matrix([rows[i] for i in tree + [j]]).rank() > len(tree):
            tree.append(j)
    chords = [i for i in range(len(E)) if i not in tree]
    assert len(chords) == 6
    extras = -Matrix([rows[i] for i in chords]) * Matrix([rows[i] for i in tree]).inv()
    C = [
        [extras[j, tree.index(i)] if i in tree else int(i == k) for i in range(len(E))]
        for j, k in enumerate(chords)
    ]
    assert Matrix(C) * B == Matrix(6, len(S) - 1)
    M = Matrix(B.transpose().tolist() + [[x * y for x, y in zip(r, t)] for r in C])
    if M.det() < 0:
        C[0] = [-x for x in C[0]]
        M = Matrix(B.transpose().tolist() + [[x * y for x, y in zip(r, t)] for r in C])
    U = M.det()
    h = len(S[0])
    Y = M.solve(Matrix(S[:-1] + [[0] * h] * 6))
    assert U > 0 and [sum(v) for v in zip(*S)] == [0] * h
    det = Matrix(
        [
            [r[i] * Y[i, k] for i in range(len(E)) if i != omit]
            for k in range(h)
            for r in C
        ]
    ).det()
    assert det
    P = Matrix(
        [[1] * len(E)]
        + [[r[i] * Y[i, k] for i in range(len(E))] for k in range(h) for r in C]
    ).det()
    assert P * t[omit] == (-1) ** omit * det * sum(t)
    return U, (-1) ** omit * det / (t[omit] * U**h), chords


def check_density(row, h):
    claim = row["H" + str(h)]
    if not claim:
        assert len(row["edges"]) > 6 * h + 1
        return
    edges = []
    n = row["vertices"]
    omit = None
    for i, (u, v) in enumerate(row["edges"]):
        if i in claim["split"]:
            edges.extend([(u, n), (n, v)])
            n += 1
        else:
            omit = len(edges)
            edges.append((u, v))
    assert omit is not None
    S = [[(j + 1) ** (2 * k) for k in range(h)] for j in range(n - 1)]
    S.append([-sum(v) for v in zip(*S)])
    t = list(map(Q, range(1, len(edges) + 1)))
    U, D, chs = matrix(edges, t, S, omit)
    assert U == Q(claim["U"]) and D == Q(claim["density"])
    # Raise with the original balancing vertex, splitting nonuniformly.
    T = [r + [0] for r in S]
    T[-1][-1] = -6
    for j, i in enumerate(chs):
        a, b = edges[i]
        edges[i] = (a, n + j)
        edges.append((n + j, b))
        x = Q(j + 1, 7)
        t.append(t[i] * (1 - x))
        t[i] *= x
        T.append([0] * h + [1])
    U2, D2, _ = matrix(edges, t, T, omit)
    assert U2 == U and abs(U2 * D2) == abs(D)
    return min(len(row["edges"]) - 1, 6 * h - h * (h - 1) // 2)


def main():
    data = json.loads(
        Path(__file__).with_name("2026-12-13-source-support-weight.json").read_text()
    )
    graphs = classes((3,) * 10)
    results = []
    for n in range(10, 4, -1):
        allclasses = sum(c["classes"] for c in data["census"] if len(c["degrees"]) == n)
        assert len(graphs) == allclasses
        cores = [G for G in graphs if nx.node_connectivity(G) >= 3]
        represented = [r for r in data["cores"] if r["vertices"] == n]
        assert len(represented) == len(cores)
        counts = Counter()
        degree = {2: Counter(), 3: Counter()}
        widths = Counter()
        for row in represented:
            G = nx.Graph([tuple(e) for e in row["edges"]])
            matches = [g for g in cores if nx.is_isomorphic(G, g)]
            assert len(matches) == 1
            cores.remove(matches[0])
            H = dual(G)
            assert bool(H) == bool(row["dual"])
            if H is not None:
                counts["planar"] += 1
                assert nx.is_isomorphic(
                    H, nx.Graph([tuple(e) for e in row["dual"]["edges"]])
                )
            for graph, key in [(G, "primal"), (H, "dual_forest")]:
                pair = test_deletion(graph) if graph is not None else (0, None)
                assert pair == (
                    (row[key]["choices"], row[key]["degree"]) if row[key] else (0, None)
                )
            w = row["width"]
            assert width_leq(G, w) and not width_leq(G, w - 1)
            widths[w] += 1
            assert bool(row["weight"]) == bool(row["primal"] or row["dual_forest"])
            if row["weight"]:
                counts["covered"] += 1
                if w > 3:
                    counts["new_vs_width"] += 1
                    assert H is None and row["primal"]["degree"] >= 3
                assert row["weight"] == min(
                    [2 * n - 5] * bool(row["primal"]) + [9] * bool(row["dual_forest"])
                )
            for h in [2, 3]:
                cap = check_density(row, h)
                if cap:
                    degree[h][cap] += 1
        results.append(
            dict(
                vertices=n,
                classes=allclasses,
                cores=len(represented),
                topology=counts,
                widths=widths,
                caps=degree,
            )
        )
        if n > 5:
            graphs = contract(graphs)
    return results


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
