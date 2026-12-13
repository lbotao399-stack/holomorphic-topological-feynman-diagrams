"""All repeated marks on a simple four-and-six two-link cut."""

from argparse import ArgumentParser
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
import json

import networkx as nx

import local as side3
import sides
import cuts
from cuts import HERE, reduce


@cache
def geom(i):
    g = reduce.graphs[i]
    graph = nx.Graph([(c[0], c[-1]) for c in g["chains"]])
    labels = {(c[0], c[-1]): tuple(j - 10 for j in c[1:-1]) for c in g["chains"]}
    labels.update({(j, i): t[::-1] for (i, j), t in list(labels.items())})

    def flags(edges):
        pairs = tuple((j, k) for j, e in enumerate(edges) for k in labels[e])
        return tuple(zip(*pairs))

    options = []
    for cut in combinations(graph.edges, 2):
        H = graph.copy()
        H.remove_edges_from(cut)
        parts = sorted(nx.connected_components(H), key=len)
        if list(map(len, parts)) != [4, 6]:
            continue
        rest, s = parts
        for shape, template in side3.EDGES.items():
            for M in nx.isomorphism.GraphMatcher(nx.Graph(template), H.subgraph(s)).isomorphisms_iter():
                sockets = (M[0], M[1])
                d, c = [next(j for j in graph[n] if j in rest) for n in sockets]
                links = tuple(zip((d, c), sockets))
                right = tuple((M[x], M[y]) for x, y in template)
                mark, ids = flags(right)
                for a, b in permutations(rest - {c, d}):
                    left = ((a, b), (a, c), (a, d), (b, c), (b, d))
                    m, slots = flags(left)
                    options.append((((shape,) + mark, right), (m, left), slots + ids, links))
    r, l, order, links = min(options)
    return l, r, order, links


@cache
def split(edges):
    graph = nx.Graph(edges)
    if graph.number_of_edges() != 15:
        return False
    for cut in combinations(graph.edges, 2):
        rest = graph.copy()
        rest.remove_edges_from(cut)
        if sorted(map(len, nx.connected_components(rest))) == [4, 6]:
            return True
    return False


def census():
    four_six = tuple(
        i for i, g in enumerate(reduce.graphs) if split(tuple((c[0], c[-1]) for c in g["chains"]))
    )
    extras = tuple(i for i in four_six if i not in cuts.CASES and reduce.graphs[i]["core"] != 63)
    assert len(four_six) == 112 and len(extras) == 32
    for i in extras:
        (m, left), (tags, right), order, links = geom(i)
        assert sorted(order) == list(range(4))
        assert len(m) == 2 and len(tags) == 3
        assert m[0] == m[1] or tags[1] == tags[2]
        assert all(len(c) <= 4 for c in reduce.graphs[i]["chains"])
    assert set(four_six) == set(extras) | set(cuts.CASES) | set(range(4313, 4324))
    return extras


def calculate(path, emit):
    cases = census()
    right = sorted({geom(i)[1][0] for i in cases if geom(i)[1][0][1] == geom(i)[1][0][2]})
    assert len(right) == 3
    extra = {}
    for tag in right:
        key = side3.tag(tag)
        b, f, v, w, l, q = side3.forms(tag)
        assert b.gcd(f) == 1 and l % b and q % b
        assert side3.lpower(tag) == 3
        extra[key] = dict(sides.integral(tag), terms=[len(g) for g in (b, f, v, w, l, q)])
        print(
            key,
            extra[key]["base_powers"],
            extra[key]["twice_min_margin"],
            sides.period.cache_info().currsize,
            flush=True,
        )
    data = cuts.assemble(path, emit, cases, geom, extra, "cuts.json", (447, 2254))
    data.update(
        profiles=extra,
        new_right_settings=sides.period.cache_info().currsize,
        zero_colour=[447, 2254],
        total_simple_four_six=112,
    )
    return data


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("stream", type=Path)
    ap.add_argument("--emit", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if args.emit:
        assert args.emit.resolve() != args.stream.resolve()
        with args.emit.open("wb") as out:
            data = calculate(args.stream, out)
    else:
        data = calculate(args.stream, None)
    dest = HERE / "repeated.json"
    text = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.write:
        dest.write_text(text)
    else:
        assert dest.read_text() == text
    print(
        json.dumps(
            {k: v for k, v in data.items() if k not in ("details", "original_geometric", "profiles")},
            indent=2,
        )
    )
