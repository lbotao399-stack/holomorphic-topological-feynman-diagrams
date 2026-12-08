"""Order n >= 6 replay of the n-independent identification: marked heat form = sigma_T (-1)^j cotree minor,
Gaussian sign (-1)^{3n+n} = +1, density = (-1)^{C(n+1,2)} * brute Kirchhoff density, source-to-spoke currents.
Same tests as verify/fifth_order.py, at loop orders given on the command line, random rational points.
usage: python3 marked_order6.py SEED n1 [n2 ...]"""
import sys, time
from math import comb
from pathlib import Path
from random import Random
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'verify'))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / 'code'))
from marked_volume import marked
from htk import Graph, SPReduction, brute
from rooted_trees import graphs

seed, orders = int(sys.argv[1]), [int(a) for a in sys.argv[2:]]
rng = Random(seed)
t0 = time.time()
for order in orders:
    marks = spokes_checked = ng = 0
    for number, edges in enumerate(graphs(order), 1):
        graph = Graph(2 * order + 2, edges)
        outputs = [v for v in range(graph.root) if graph.degree(v) == 2]
        spokes = [i for i, (_, head) in enumerate(edges) if head == graph.root]
        lam = {v: [rng.randrange(-7, 8) for _ in range(3)] for v in outputs}
        times = [rng.randrange(1, 18) for _ in edges]
        sources = [lam.get(v, [0, 0, 0]) for v in range(graph.root)]
        _, facets = marked(edges, graph.root, times, sources)   # asserts (-1)^n exterior/U^3 == sigma_T (-1)^j minor
        density = facets[0] / times[0]
        assert density and all(f == density * t for f, t in zip(facets, times, strict=True))
        assert density == (-1) ** comb(order + 1, 2) * brute.density(graph, times, lam).rational()
        basis = {v: [int(v == w) for w in outputs] for v in outputs}
        red = SPReduction(graph)
        reduced = red.currents_at(basis, red.ratios_of_t(times))
        direct = brute.currents(graph, times, basis)
        assert all(reduced[e] == direct[e] for e in spokes)
        assert all(sum(direct[e][i] for e in spokes) == 1 for i in range(len(outputs)))
        marks += len(edges); spokes_checked += len(outputs) * len(spokes); ng += 1
    print('order', order, 'graphs', ng, 'heat marks', marks, 'source-to-spoke', spokes_checked,
          '[%.0fs]' % (time.time() - t0), flush=True)
