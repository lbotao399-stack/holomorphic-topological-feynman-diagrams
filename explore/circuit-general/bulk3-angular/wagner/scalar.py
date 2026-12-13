"""Generate two-star scalar inputs from the original oriented five-loop graphs."""
import argparse
from collections import Counter
from fcntl import LOCK_EX, flock
from itertools import combinations
import json
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from path_bare import ROWS, SKEL, build, digest, prepare, reductions, save
from routes import gaps


def charts(edges):
    graph = nx.Graph(edges)
    if len(graph) != 6:
        return
    for hubs in combinations(graph, 3):
        subgraph = graph.subgraph(set(graph)-set(hubs))
        if subgraph.number_of_edges() != 1:
            continue
        (x, y), = subgraph.edges
        if min(graph.degree(x), graph.degree(y)) < 4:
            continue
        isolated, = set(subgraph)-{x, y}
        yield hubs, (x, y, isolated)


def catalog():
    found = {}
    for i in sorted(gaps()[0]-set(build()['routes'])):
        for centers, edges in reductions(ROWS[i]):
            if len(centers) == 2 and next(charts(edges), None):
                assert ROWS[i]['core'] in ('V8_2', 'V8_4') and len(edges) in (11, 12)
                found[i] = dict(core='Wagner%d' % len(edges), centers=centers,
                                edges=edges, target_slot=list(range(len(edges))))
                break
    count = Counter(ROWS[i]['core'] for i in found)
    assert count == {'V8_2': 8, 'V8_4': 56}, count
    return found


def generate(folder, i, route):
    with (folder/f'{i}.lock').open('a') as f:
        flock(f, LOCK_EX)
        path = folder/f'{i}.scalar.json'
        if path.exists():
            row, record = json.loads(path.read_text())
            assert row['index'] == i and digest(row['route']) == digest(route)
            assert row['scalar_sha256'] == digest(record)
        else:
            SKEL[route['core']] = route['edges']
            row, record = prepare(i, route)
            save(path, [row, record])
        print(i, row['series_terms'], row['scalar_terms'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder', type=Path)
    p.add_argument('indices', type=int, nargs='*')
    args = p.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    cases = catalog()
    for index in args.indices or sorted(cases):
        generate(args.folder, index, cases[index])
