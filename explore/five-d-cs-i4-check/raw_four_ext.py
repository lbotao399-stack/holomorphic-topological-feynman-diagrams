"""raw_four.py extended: position-space heat wedge vs cycle Pfaffian on all 13 facets (pivots)
and several independent (time, source) points per graph, for all 50 four-loop graphs.
direct() and reorder() are copied verbatim from deepen/o3/higher_orders/four_loop_reduction/raw_four.py."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
import json
import random
import sys
import time
from flint import fmpz_mat, fmpq_mat, fmpq

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'explore/ht-families/verify'))
import vcore


def reorder(groups):
    seen = inversions = 0
    for e in range(13):
        for j, mask in enumerate(groups):
            key = e if (mask >> e) & 1 else 13 * (j + 1) + e
            inversions += (seen >> (key + 1)).bit_count()
            seen |= 1 << key
    return (-1) ** inversions


def direct(net, t, source, pivot):
    incidence = fmpq_mat(net.Bmat())
    scaled = fmpq_mat([[x / fmpq(t[i]) for x in row] for i, row in enumerate(net.Bmat())])
    laplace = incidence.transpose() * scaled
    project = scaled * laplace.inv()
    covariance = project * scaled.transpose() / 2
    currents = project * fmpq_mat(source)
    U = laplace.det() * prod(t)
    full = (1 << 13) - 1
    wedge = {}
    for block in combinations([i for i in range(13) if i != pivot], 4):
        mask = sum(1 << i for i in block)
        det = int(fmpz_mat([row for i, row in enumerate(net.Bmat()) if not mask >> i & 1]).det())
        if not det:
            continue
        i, j, k, l = block
        top = (covariance[i, j] * covariance[k, l] + covariance[i, k] * covariance[j, l]
               + covariance[i, l] * covariance[j, k])
        wedge[mask] = (det * top, det * prod(currents[e, 0] for e in block),
                       det * prod(currents[e, 1] for e in block))
    value = fmpq(0)
    for mask, (top, _, _) in wedge.items():
        rest = full ^ mask ^ (1 << pivot)
        for first, (_, y, _) in wedge.items():
            if mask & first:
                continue
            second = rest ^ first
            if second in wedge:
                value += reorder((mask, first, second)) * top * y * wedge[second][2]
    return F(str(value / ((-1) ** pivot * t[pivot] * U ** 2))), F(str(U))


def check(points, seed):
    records = json.loads((REPO / 'deepen/o3/higher_orders/four-loop-graphs.json').read_text())
    rng = random.Random(seed)
    summary = []
    t0 = time.time()
    for i, rec in enumerate(records):
        edges = [edge for chain in rec['chains'] for edge in zip(chain, chain[1:])]
        net = vcore.Net(10, edges)
        C = net.cycle_basis()
        nonzero = checks = 0
        for p in range(points):
            t = [rng.randint(1, 40) for _ in range(13)]
            if p == 0:      # the referee's original point
                t = [3, 2, 7, 5, 11, 2, 3, 13, 7, 5, 3, 2, 11]
                source = [[0, 0]] * 6 + [[2, 1], [1, 4], [-2, 3]]
            elif p % 2:     # physical: sources only on the bivalent vertices 6,7,8 (9 = root)
                source = [[0, 0]] * 6 + [[rng.randint(-9, 9), rng.randint(-9, 9)] for _ in range(3)]
            else:           # arbitrary sources on all non-root vertices
                source = [[rng.randint(-9, 9), rng.randint(-9, 9)] for _ in range(9)]
            vals = set()
            for pivot in range(13):
                raw, U = direct(net, t, source, pivot)
                expected, U2, _ = vcore.density_slice(net, C, t, source, e0=pivot)
                assert (raw, U) == (expected, U2), (i, p, pivot, raw, expected)
                vals.add(raw)
                checks += 1
                nonzero += bool(raw)
            # the density is facet independent: one value per point
            assert len(vals) == 1, (i, p, vals)
        summary.append(dict(graph=i, checks=checks, nonzero=nonzero))
        print('graph', i, 'facet checks', checks, 'nonzero', nonzero, 'elapsed %.1fs' % (time.time() - t0), flush=True)
    tot = sum(s['checks'] for s in summary)
    nz = sum(s['nonzero'] for s in summary)
    print('ALL: graphs 50, facets 13, points', points, 'checks', tot, 'nonzero', nz)
    return summary


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--points', type=int, default=5)
    p.add_argument('--seed', type=int, default=20261207)
    p.add_argument('--json', type=str, default=None)
    a = p.parse_args()
    s = check(a.points, a.seed)
    if a.json:
        Path(a.json).write_text(json.dumps(s))
