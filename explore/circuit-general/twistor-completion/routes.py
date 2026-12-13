"""Prove the terminal-wheel inventory independently of the period table."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
import json
import sys

import networkx as nx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "atlas"))
from polyreduce import Graph, Elimination
import reduce_search


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def route(row):
    network = reduce_search.Network(nx.Graph(row["edges"]), row["S0"])
    # Do not use safe closure or assume a priority among free moves.
    reduce_search.CLOSURE = False
    result = reduce_search.search(network, ("S", "Y0", "Y1"))
    k = result["min_Y1"]
    require(k in (0, 1, 2, 3), "Unexpected minimum number of sourced stars")
    require((row["cls"] in ("SP", "B") if not k else row["cls"] == f"R{k}"),
            "Historical class mismatch")
    target = nx.wheel_graph(k + 3) if k else nx.path_graph(2)

    @lru_cache(maxsize=None)
    def visit(mask):
        nb, sources = network.state(mask)
        if len(nb) == len(target):
            if nx.is_isomorphic(reduce_search.core_graph(network, mask), target):
                return ()
            return None
        for v, kind in reduce_search.moves(network, mask, nb, sources):
            if kind != "Y1":
                tail = visit(mask | (1 << v))
                if tail is not None:
                    return ((kind[0], v),) + tail
        return None

    path = visit(0)
    require(path is not None, "No polynomial route to the indicated wheel")
    return k, path


def tree_data(edges, vertices):
    # For each tree edge retain the tail-side cut, without grounding a vertex.
    ids = sorted(edges)
    for retained in combinations(ids, len(vertices) - 1):
        graph = nx.Graph()
        graph.add_nodes_from(vertices)
        graph.add_edges_from(edges[e] for e in retained)
        if not nx.is_connected(graph):
            continue
        cuts = {}
        for e in retained:
            a, b = edges[e]
            graph.remove_edge(a, b)
            cuts[e] = nx.node_connected_component(graph, a)
            graph.add_edge(a, b)
        yield set(ids).difference(retained), cuts


def check(i, row, k, path):
    # Replay the proposed path on ordinary simple graphs, tracking every
    # permitted source even if it cancels at a particular specialization.
    network = nx.Graph(row["edges"])
    active = set(row["S0"])
    for kind, vertex in path:
        neighbors = set(network[vertex])
        require((kind == "S" and len(neighbors) == 2) or
                (kind == "Y" and len(neighbors) == 3 and vertex not in active),
                "Illegal polynomial step")
        if vertex in active:
            active.update(neighbors)
        active.discard(vertex)
        network.remove_node(vertex)
        network.add_edges_from(combinations(neighbors, 2))
    expected = nx.wheel_graph(k+3) if k else nx.path_graph(2)
    require(nx.is_isomorphic(network, expected), "Wrong terminal graph")

    graph = Graph(row["nv"], row["edges"])
    elimination = Elimination(graph, path)
    elimination._record_created()
    edges = elimination.final
    require(len(edges) + elimination.k == 16 and
            {frozenset(e) for e in edges.values()} == {frozenset(e) for e in network.edges},
            "Share dimension or terminal edge mismatch")
    # All simplex points are interior. Compute the entire supported response
    # operator at this point by one independent dipole per non-hub injection.
    shares = {}
    for j, block in enumerate(elimination.blocks):
        weights = [1 + (i + j*3 + 2*l) % 7 for l in range(len(block))]
        shares.update({b: Q(w, sum(weights)) for b,w in zip(block, weights)})
    core = {e: Q(1 + (e*3+i) % 11) for e in edges}
    times, all_times = elimination.times(shares, core)
    require(min(times) > 0, "Resistance left the positive chart")
    ports = sorted(set(row["S0"]) - {row["O"]})
    lam = {v: [Q(int(v == port) - int(v == row["O"])) for port in ports]
           for v in range(graph.nv)}
    terminal = elimination.sources(lam, shares, all_times, Q(0), polynomial=True)
    total = Q(0)
    weighted = {e: [Q(0)]*len(ports) for e in edges}
    trees = 0
    for omitted, cuts in tree_data(edges, terminal):
        trees += 1
        weight = prod(core[e] for e in omitted)
        total += weight
        for e, side in cuts.items():
            for j in range(len(ports)):
                weighted[e][j] += weight * sum(terminal[v][j] for v in side)
    require(trees == (1, 16, 45, 121)[k], "Terminal tree count")
    means = {e: [value/total for value in vector] for e, vector in weighted.items()}
    currents = elimination.currents(means, shares, all_times, polynomial=True)
    adjacency = [[] for _ in lam]
    for e, (a,b) in enumerate(graph.edges):
        adjacency[a].append((b,e,1))
        adjacency[b].append((a,e,-1))
    for j in range(len(ports)):
        potential = {0: Q(0)}
        queue = [0]
        while queue:
            a = queue.pop()
            require(sum(sign*currents[e][j] for b,e,sign in adjacency[a]) == lam[a][j],
                    "Original injected current mismatch")
            for b,e,sign in adjacency[a]:
                value = potential[a] - sign*times[e]*currents[e][j]
                if b not in potential:
                    queue.append(b)
                    potential[b] = value
                require(value == potential[b], "Original voltage mismatch")
        require(len(potential) == graph.nv, "Disconnected input")
    return dict(index=i, core=row["core"], minimum=k, path=list(map(list,path)),
                shares=elimination.k, trees=trees, dipoles=len(ports))


def run():
    data = json.loads((HERE.parent/"fiveloop/enum_d3.json").read_text())["twistor"]
    rows = data["tree"] + data["unicyclic"]
    checks = []
    for i,row in enumerate(rows):
        checks.append(check(i, row, *route(row)))
        if (i+1) % 50 == 0:
            print(i+1, "original graphs verified", file=sys.stderr, flush=True)
    counts = Counter(c["minimum"] for c in checks)
    require(counts == {0:114, 1:207, 2:172, 3:62}, "Original graph coverage")
    return dict(counts={str(k): counts[k] for k in range(4)},
                original_current_entries=16*sum(c["dipoles"] for c in checks),
                trees=sum(c["trees"] for c in checks), routes=checks)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = run()
    path = HERE/"routes.json"
    if args.write:
        path.write_text(json.dumps(output, separators=(",", ":"))+"\n")
    elif output != json.loads(path.read_text()):
        raise ArithmeticError("The polynomial routes changed")
    print({key: value for key,value in output.items() if key != "routes"})
