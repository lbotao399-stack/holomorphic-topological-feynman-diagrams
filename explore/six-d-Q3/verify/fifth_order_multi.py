"""fifth_order.py controls at K independent random time vectors and K independent source vectors per graph."""
import json, sys, time
from argparse import ArgumentParser
from fractions import Fraction
from math import comb
from pathlib import Path
from random import Random

from marked_volume import marked
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "code"))
from htk import Graph, SPReduction, brute
from rooted_trees import graphs
from fifth_order import wick_weight


def run(K, seed, tmax, lmax):
    rng = Random(seed)
    historical = [json.loads(r) for r in (HERE.parent / "five_loop_periods.jsonl").read_text().splitlines()]
    out = {}
    for order in range(1, 6):
        nmarks = nsts = ngraph = 0
        for number, edges in enumerate(graphs(order), 1):
            graph = Graph(2 * order + 2, edges)
            outputs = [v for v in range(graph.root) if graph.degree(v) == 2]
            spokes = [i for i, (_, head) in enumerate(edges) if head == graph.root]
            weight = wick_weight(graph)
            if order == 5:
                entry = historical[number - 1]
                assert Fraction(entry["wick_weight"]) == weight
            densities = set()
            for k in range(K):
                if order == 5 and k == 0:
                    lam = {int(v): p for v, p in entry["momenta"].items()}
                else:
                    lam = {v: [rng.randrange(-lmax, lmax + 1) for _ in range(3)] for v in outputs}
                times = [rng.randrange(1, tmax + 1) for _ in edges]
                sources = [lam.get(v, [0, 0, 0]) for v in range(graph.root)]
                _, facets = marked(edges, graph.root, times, sources)
                density = facets[0] / times[0]
                assert density, (order, number, k)
                assert all(f == density * t for f, t in zip(facets, times, strict=True)), (order, number, k)
                assert density == (-1) ** comb(order + 1, 2) * brute.density(graph, times, lam).rational(), (order, number, k)
                densities.add(density)
                basis = {v: [int(v == w) for w in outputs] for v in outputs}
                red = SPReduction(graph)
                reduced = red.currents_at(basis, red.ratios_of_t(times))
                direct = brute.currents(graph, times, basis)
                assert all(reduced[e] == direct[e] for e in spokes), (order, number, k)
                assert all(sum(direct[e][i] for e in spokes) == 1 for i in range(len(outputs)))
                nmarks += len(edges)
                nsts += len(outputs) * len(spokes)
            assert len(densities) == K, (order, number)
            ngraph += 1
        out[order] = (ngraph, nmarks, nsts)
        print(order, ngraph, "graphs", nmarks, "heat-mark comparisons", nsts, "source-to-spoke comparisons", flush=True)
    return out


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--K", type=int, default=6)
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--tmax", type=int, default=10**4)
    ap.add_argument("--lmax", type=int, default=50)
    a = ap.parse_args()
    t0 = time.time()
    res = run(a.K, a.seed, a.tmax, a.lmax)
    print("K =", a.K, "seed =", a.seed, "tmax =", a.tmax, "lmax =", a.lmax)
    print("totals:", [sum(r[i] for r in res.values()) for i in range(3)], "time %.0fs" % (time.time() - t0))
