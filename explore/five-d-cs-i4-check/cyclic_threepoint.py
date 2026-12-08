"""Tab bare4 from the inherited cyclic-probe numerators, integrated WITHOUT FORCER.

Input: four_loop_reduction/reconstruct_cyclic/graphXX.json (exact numerators P(R), chain counts h,
denominator; automorphism factor included), integrand prod_e R_e^{h_e} P(R) / U^{11/2}.
Each monomial prod R_e^{d_e} is the period I_{11/2}(core; alpha=d+1).
Periods: period_worker_local with FORCE_THREE_POINT=True: prism/K33 by the direct three-point
position integral (odd_three_point), K4 with one half-integer edge by odd_three_point.tetrahedron,
series/parallel by Gamma functions.  No archived IBP table, no FORCER master.
"""
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import period_worker_local as PW

CYC = REPO / 'deepen/o3/higher_orders/four_loop_reduction/reconstruct_cyclic'
pi, R = sp.pi, sp.Rational
TAB = {
    (0, 2): [0, 0, R(1, 10500)],
    (3, 10): [R(101, 945) - 1241 * pi ** 2 / 45360, R(73903, 1020600) - 37 * pi ** 2 / 3402,
              R(34259, 20412000) - 11 * pi ** 2 / 829440],
    (11, 38): [(9796575 * pi ** 2 - 96791482) / R(12247200), (88921725 * pi ** 2 - 884922356) / R(734832000),
               (144949856 - 14698125 * pi ** 2) / R(653184000)],
    (39, 49): [(93253402 - 9461505 * pi ** 2) / R(12247200), (734213669 - 74453325 * pi ** 2) / R(183708000), 0],
}


def to_sympy(coefficients):
    out = 0
    for label, v in coefficients.items():
        v = F(v)
        k = 0 if label == '1' else int(label.split('^')[1])
        if label != '1':
            assert label.startswith('sqrtpi^'), label
        out += sp.Rational(v.numerator, v.denominator) * sp.pi ** sp.Rational(k, 2)
    return out


def main():
    PW.FORCE_THREE_POINT = True
    PW.read_core_table.cache_clear()
    per_graph = {}
    t0 = time.time()
    for g in range(50):
        for entry in json.loads((CYC / ('graph%02d.json' % g)).read_text()):
            assert entry['graph'] == g
            h = entry['h']
            coeffs = {}
            for power, c in entry['terms']:
                alpha = tuple(p + x + 1 for p, x in zip(power, h))
                assert sum(alpha) == 22
                coeffs[alpha] = coeffs.get(alpha, 0) + c
            req = {'edges': entry['edges'], 'q': '11/2',
                   'coefficients': [[list(a), str(c)] for a, c in coeffs.items() if c]}
            ans = PW.evaluate(req)
            if 'missing' in ans or 'error' in ans:
                raise RuntimeError((g, ans))
            val = sp.expand(to_sympy(ans['coefficients']) / entry['denominator'])
            per_graph[(g, entry['N_power'])] = val
            print(json.dumps({'graph': g, 'N_power': entry['N_power'], 'value': str(val),
                              'stats': ans['stats'], 'elapsed': round(time.time() - t0, 1)}), flush=True)
    # per-graph comparison with the inherited FORCER-based individual values (prism, K33)
    red = REPO / 'deepen/o3/higher_orders/four_loop_reduction'
    prism = json.loads((red / 'reconstruct_prism/graph_values.json').read_text())
    bip = json.loads((red / 'bipartite_cyclic.json').read_text())
    inherited = {}
    for j, rows in enumerate(prism['graphs']):
        for k, (c2, c4) in zip(prism['powers_N'], rows):
            inherited[(prism['start'] + j, k)] = sp.Rational(c2) * pi ** 2 + sp.Rational(c4) * pi ** 4
    for g, rows in bip['graphs'].items():
        for k, (c2, c4) in rows.items():
            inherited[(int(g), int(k))] = sp.Rational(c2) * pi ** 2 + sp.Rational(c4) * pi ** 4
    agree, differ = 0, []
    for key, v in sorted(inherited.items()):
        got = per_graph.get(key, 0)
        if sp.simplify(got - v) == 0:
            agree += 1
        else:
            differ.append((key, str(got), str(v)))
    print('individual prism/K33 graph values equal to inherited:', agree, 'of', len(inherited),
          'graph-rank cells; differing:', differ, flush=True)
    N = sp.Symbol('N')
    total = 0
    for (a, b), cells in TAB.items():
        for k, expect in zip((0, 2, 4), cells):
            got = sp.expand(sum(v for (g, p), v in per_graph.items() if a <= g <= b and p == k) / pi ** 2)
            assert sp.simplify(got - expect) == 0, ((a, b), k, got, expect)
            total += got * N ** k
        print('Tab bare4 row %d-%d reproduced by three-point periods' % (a, b), flush=True)
    print('bare sum:', sp.collect(sp.expand(total), N))
    print('period cache entries', len(PW.PERIOD_CACHE))
    (HERE / 'cyclic_threepoint.json').write_text(json.dumps(
        {'%d,%d' % k: str(v) for k, v in sorted(per_graph.items())}, indent=1))


if __name__ == '__main__':
    main()
