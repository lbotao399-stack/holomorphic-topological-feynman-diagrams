"""Independent exact re-evaluation of the bare four-loop geometric kernels K_g (graphs 0..49).

Numerator: htk BulkPolynomial (complete Pfaffian x holomorphic product as a polynomial in the 13
Schwinger times, source fibres integrated exactly) -- not the 3^8-grid reconstruction of
four_loop_reduction.  Scalar periods at pole q=11/2:
  mode 'threepoint': every prism/K33 period by the direct three-point position integral
                     (odd_three_point.integrate), K4-with-half-edge by odd_three_point.tetrahedron,
                     series/parallel by Gamma functions -- no IBP table, no FORCER;
  mode 'engine'    : htk.bulk_kernels.evaluate_bulk as shipped (archived circuit-general IBP
                     tables at q=11/2, or the series-parallel route for graphs 0-2).
Target: deepen/o3/higher_orders/four_loop_reduction/kernels/core*.json (inherited, FORCER-based),
compared as complete quartics in the brackets [01],[02],[12] (15-point interpolation).
"""
import argparse
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / 'code'))
sys.path.insert(0, str(REPO / 'deepen/o3/higher_orders/four_loop_reduction'))
sys.path.insert(0, str(HERE))
import htk
from htk.topological_polynomial import BulkPolynomial
from htk.bulk_kernels import _scalar_components, evaluate_bulk
import period_worker_local as PW
import four_point

BUDGET = dict(max_terms=6_000_000, max_total_terms=20_000_000)
TIMES = {'polynomial': 0.0, 'periods': 0.0}
GRAPHS = json.loads((REPO / 'deepen/o3/higher_orders/four-loop-graphs.json').read_text())


def momenta(y, z):           # same grid as source_kernels.py
    return [(1, 0), (0, 1), (-z, y), (z - 1, -y - 1)]


GRID = [(y, z) for y in range(5) for z in range(5 - y)]
POWERS = [(4 - y - z, y, z) for y, z in GRID]
INVERSE = sp.Matrix([[y ** j * z ** k for _, j, k in POWERS] for y, z in GRID]).inv()


def labels_to_pi(coefficients):
    out = [F(0), F(0)]       # multipliers of pi^2, pi^4
    for label, v in coefficients.items():
        v = F(v)
        if label in ('sqrtpi^4', 'pi^2'):
            out[0] += v
        elif label in ('sqrtpi^8', 'pi^4'):
            out[1] += v
        else:
            raise ValueError('unexpected label %s' % label)
    return tuple(out)


def graph(index):
    edges = [e for chain in GRAPHS[index]['chains'] for e in zip(chain, chain[1:])]
    return htk.Graph(10, edges)


def kernel_threepoint(G, moms):
    lam = [[0, 0]] * 6 + [list(p) for p in moms[:3]]
    t0 = time.time()
    dens = BulkPolynomial(G, lam, H=2, T=1, **BUDGET)
    TIMES['polynomial'] += time.time() - t0
    t0 = time.time()
    if not dens.numerator:
        return (F(0), F(0)), 0
    dens.check_at(tuple(F(e + 2, e + 1) for e in range(G.ne)))
    edges, coefficients, power, chains = _scalar_components(dens, ())
    assert F(power).denominator == 2, power
    req = {'edges': [list(e) for e in edges], 'q': str(power),
           'coefficients': [[list(a), str(c)] for a, c in coefficients.items()]}
    ans = PW.evaluate(req)
    TIMES['periods'] += time.time() - t0
    if 'missing' in ans:
        raise RuntimeError(ans['missing'])
    return labels_to_pi(ans['coefficients']), ans['stats']


def kernel_engine(G, moms):
    lam = [[0, 0]] * 6 + [list(p) for p in moms[:3]]
    v = evaluate_bulk(G, lam, H=2, T=1, polynomial_options=BUDGET)
    return labels_to_pi(v.coefficients), v.route


def quartic(values):
    """values: list over GRID of (pi2, pi4) -> {powers: (pi2, pi4)} in source_kernels' basis."""
    out = {}
    for j in range(2):
        col = INVERSE * sp.Matrix([sp.Rational(v[j].numerator, v[j].denominator) for v in values])
        for p, c in zip(POWERS, col):
            if c:
                out.setdefault(p, [F(0), F(0)])[j] = F(int(c.p), int(c.q))
    return {p: tuple(c) for p, c in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--graphs', default='0,3,11,39')
    ap.add_argument('--mode', choices=['threepoint', 'engine', 'both'], default='threepoint')
    ap.add_argument('--full', action='store_true', help='complete 15-point quartic instead of 2 points')
    ap.add_argument('--json', default=None)
    ap.add_argument('--pts', default=None, help='grid points y,z;y,z (default (2,1);(0,3))')
    ap.add_argument('--method', default='auto')
    a = ap.parse_args()
    BUDGET['method'] = a.method
    PW.FORCE_THREE_POINT = True
    PW.read_core_table.cache_clear()
    if a.graphs == 'all':
        idx = list(range(50))
    elif '-' in a.graphs:
        lo, hi = map(int, a.graphs.split('-'))
        idx = list(range(lo, hi + 1))
    else:
        idx = [int(x) for x in a.graphs.split(',') if x.strip()]
    results = []
    for i in idx:
        G = graph(i)
        t0 = time.time()
        pts = GRID if a.full else [(2, 1), (0, 3)]
        if a.pts:
            pts = [tuple(map(int, x.split(','))) for x in a.pts.split(';')]
        rec = {'graph': i, 'points': len(pts)}
        vals_tp, vals_en = [], []
        for (y, z) in pts:
            moms = momenta(y, z)
            ref = four_point.kernel(i, moms)
            if a.mode in ('threepoint', 'both'):
                v, stats = kernel_threepoint(G, moms)
                vals_tp.append(v)
                assert v == tuple(ref), ('threepoint', i, (y, z), v, ref)
                rec.setdefault('threepoint_stats', stats)
            if a.mode in ('engine', 'both'):
                v, route = kernel_engine(G, moms)
                vals_en.append(v)
                assert v == tuple(ref), ('engine', i, (y, z), v, ref)
                rec['engine_route'] = route
        if a.full:
            cols = four_point.columns(i)
            for vals in (vals_tp, vals_en):
                if vals:
                    q = quartic(vals)
                    assert q == {p: c for p, c in cols.items()}, (i, q, cols)
            rec['quartic_columns_equal'] = len(cols)
            src = vals_tp or vals_en
            rec['quartic'] = {','.join(map(str, p)): [str(c[0]), str(c[1])] for p, c in quartic(src).items()}
        ex = momenta(2, 1)
        rec['value_at_(1,0),(0,1),(-1,2),(0,-3)'] = [str(x) for x in four_point.kernel(i, ex)]
        rec['seconds'] = round(time.time() - t0, 1)
        rec['cumulative_stage_seconds'] = {k: round(v, 1) for k, v in TIMES.items()}
        print(json.dumps(rec, default=str), flush=True)
        results.append(rec)
    if a.json:
        Path(a.json).write_text(json.dumps(results, indent=1, default=str))


if __name__ == '__main__':
    main()
