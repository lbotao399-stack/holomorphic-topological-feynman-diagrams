"""Re-assemble Tab bare4, eq. four-bare-sum and Thm i4 from per-graph kernels.

kernels: 'inherited' = four_loop_reduction/kernels/core*.json ;
         'independent' = bare_independent_full.json (three-point position integrals, this folder).
Cyclic probe per graph = order_four.oriented_sum(ribbon colour weight, kernel quartic)/|Aut|
(the definition used in deepen/o3/higher_orders); Tab bare4 cell = sum over a core range, /pi^2.
Then i_4/(eps pi nu)^2 = project() + bare/(16 pi^2) with heat factor (8 pi^{5/2})^{-4}=(eps pi nu)^2/pi^2.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / 'deepen/o3/higher_orders'))
sys.path.insert(0, str(REPO / 'deepen/o3/higher_orders/four_loop_reduction'))
import order_four
from order_four import N, oriented_sum, ribbon
import four_point

GRAPHS = json.loads((REPO / 'deepen/o3/higher_orders/four-loop-graphs.json').read_text())
pi = sp.pi
R = sp.Rational
TAB = {  # Tab bare4 as printed (coefficients of 1, N^2, N^4), divided by pi^2
    (0, 2): [0, 0, R(1, 10500)],
    (3, 10): [R(101, 945) - 1241 * pi ** 2 / 45360, R(73903, 1020600) - 37 * pi ** 2 / 3402,
              R(34259, 20412000) - 11 * pi ** 2 / 829440],
    (11, 38): [(9796575 * pi ** 2 - 96791482) / R(12247200), (88921725 * pi ** 2 - 884922356) / R(734832000),
               (144949856 - 14698125 * pi ** 2) / R(653184000)],
    (39, 49): [(93253402 - 9461505 * pi ** 2) / R(12247200), (734213669 - 74453325 * pi ** 2) / R(183708000), 0],
}
BARE_SUM = (-R(172, 945) + N ** 2 * (R(139229, 48600) - 35701 * pi ** 2 / 120960)
            + N ** 4 * (R(760981, 3402000) - 130727 * pi ** 2 / 5806080))
I4 = (R(1, 24) + N ** 2 * (R(1102559, 5443200) - 35701 * pi ** 2 / 1935360)
      + N ** 4 * (R(4216, 212625) - 130727 * pi ** 2 / 92897280))


def probe(index, cols):
    edges = [e for chain in GRAPHS[index]['chains'] for e in zip(chain, chain[1:])]
    colour = ribbon.colour_weight(10, edges, list(range(6, 10)))
    total = 0
    for j, power in enumerate((2, 4)):
        mon = {m: c[j] for m, c in cols.items() if c[j]}
        for rank, v in oriented_sum(colour, mon).items():
            total += sp.Rational(v.numerator, v.denominator) * N ** rank * pi ** power
    return sp.expand(total / GRAPHS[index]['aut'])


def load_independent():
    path = HERE / 'bare_independent_full.json'
    if not path.exists():
        return None
    out = {}
    for rec in json.loads(path.read_text()):
        out[rec['graph']] = {tuple(map(int, k.split(','))): tuple(F(x) for x in v)
                             for k, v in rec['quartic'].items()}
    return out


def main():
    sources = {'inherited': {i: four_point.columns(i) for i in range(50)}}
    ind = load_independent()
    if ind is not None:
        assert sorted(ind) == list(range(50)), sorted(ind)
        sources['independent'] = ind
    tree_theta = order_four.project()      # (eps pi nu)^2 units, already divided by 16
    assert sp.expand(tree_theta - (21221 * N ** 4 + 85304 * N ** 2 + 192480) / R(3628800)) == 0
    for name, cols in sources.items():
        per = {i: probe(i, cols[i]) for i in range(50)}
        bare = 0
        for (a, b), cells in TAB.items():
            cell = sp.expand(sum(per[i] for i in range(a, b + 1)) / pi ** 2)
            for k, expect in zip((0, 2, 4), cells):
                got = sp.expand(cell).coeff(N, k)
                assert sp.simplify(got - expect) == 0, (name, (a, b), k, got, expect)
            print(name, 'Tab bare4 row %d-%d equal:' % (a, b), sp.collect(cell, N))
            bare += cell
        bare = sp.expand(bare)
        assert sp.simplify(bare - BARE_SUM) == 0
        print(name, 'eq four-bare-sum equal:', sp.collect(bare, N))
        i4 = sp.expand(tree_theta + bare / 16)
        assert sp.simplify(i4 - I4) == 0
        print(name, 'i4/(eps pi nu)^2 equal to Thm i4 bracket:', sp.collect(i4, N))
    # heat factor at n=4 and the 1/24
    assert sp.simplify(1 / (8 * pi ** R(5, 2)) ** 4 - (R(1, 4096) / pi ** 8) / pi ** 2) == 0
    assert R(192480, 3628800) - R(172, 16 * 945) == R(1, 24)
    print('heat factor (8 pi^{5/2})^{-4} = (eps pi nu)^2/pi^2 ; 192480/3628800 - 172/(16*945) = 1/24')


if __name__ == '__main__':
    main()
