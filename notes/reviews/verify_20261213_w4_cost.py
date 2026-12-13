"""Independent minimum sourced-star counts and terminal graphs on the W4 census."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json

import networkx as nx

BASE = Path(__file__).resolve().parents[2] / 'explore/circuit-general'


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def optimum(row):
    adjacency = [0]*row['nv']
    for a, b in row['edges']:
        adjacency[a] |= 1 << b
        adjacency[b] |= 1 << a
    markers = sum(1 << v for v in row['S0'])

    @lru_cache(maxsize=None)
    def solve(graph, active):
        # Cost to reach two vertices. Prefer reaching a free K4 at equal cost.
        remaining = sum(bool(mask) for mask in graph)
        if remaining == 2:
            return 0, False, ()
        terminal = remaining == 4 and all(not x or x.bit_count() == 3 for x in graph)
        best = (100, False, ())
        for i, neighbors in enumerate(graph):
            degree = neighbors.bit_count()
            if degree not in (2, 3):
                continue
            marked = bool(active & (1 << i))
            charge = int(marked and degree == 3)
            after = list(graph)
            after[i] = 0
            for j, links in enumerate(graph):
                if neighbors & (1 << j):
                    after[j] = (links | neighbors) & ~(1 << i) & ~(1 << j)
            inherited = (active & ~(1 << i)) | (neighbors if marked else 0)
            cost, free, path = solve(tuple(after), inherited)
            reaches = terminal or (not charge and free)
            if (cost + charge, not reaches) < (best[0], not best[1]):
                best = cost + charge, reaches, (i,)+path
        return best

    cost, free, path = solve(tuple(adjacency), markers)
    states = solve.cache_info().currsize
    solve.cache_clear()
    return cost, free, path, states


def replay(row, path):
    graph = nx.Graph(row['edges'])
    active = set(row['S0'])
    paid, terminal = 0, False
    for vertex in path:
        if not paid and nx.is_isomorphic(graph, nx.complete_graph(4)):
            terminal = True
        neighbors = set(graph[vertex])
        require(len(neighbors) in (2, 3), 'Illegal elimination')
        if vertex in active:
            paid += int(len(neighbors) == 3)
            active.update(neighbors)
        active.discard(vertex)
        graph.remove_node(vertex)
        graph.add_edges_from(combinations(neighbors, 2))
    require(graph.number_of_nodes() == 2 and graph.number_of_edges() == 1, 'Incomplete route')
    return paid, terminal


def run():
    data = json.loads((BASE/'fiveloop/enum_d3.json').read_text())['twistor']
    zero = {r['index'] for r in map(json.loads, (
        BASE/'fiveloop/source_rank/density_certificates.jsonl').read_text().splitlines())
            if r['family'] == 'twistor' and r['density_status'] == 'zero'}
    counts = Counter()
    states = 0
    paths = {}
    for i, row in enumerate(data['tree']+data['unicyclic']):
        if row['core'] != 'W4':
            continue
        k, free, path, visited = optimum(row)
        states += visited
        require(replay(row, path) == (k, free), 'Path replay')
        require(k in (1, 2) and row['cls'] == f'R{k}' and free == (k == 1), 'Class mismatch')
        if free:
            paths[i] = list(path[:-2])
        if i in zero:
            counts[f'R{k}_zero'] += 1
            continue
        directory = 'twistor-wheel-periods' if i == 245 else 'twistor-completion/cases'
        channels = json.loads((BASE/directory/f'case_{i:03}.json').read_text())['channels']
        require(set(map(int, channels)) == ({0, 3} if k == 1 else {0, 3, 5})
                and all(Fraction(v) for v in channels.values()), 'Channel mismatch')
        counts[f'R{k}_nonzero'] += 1
    require(sum(counts.values()) == 191 and len(paths) == 74, 'Coverage mismatch')
    return dict(counts, states=states, free_paths_to_K4=paths)


if __name__ == '__main__':
    print(json.dumps(run()))
