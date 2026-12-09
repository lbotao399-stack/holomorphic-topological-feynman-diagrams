"""Assemble the exact original fifth-order primitive and known sixth-order terms."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
N,pi2=sp.symbols('N pi2')


def expression(value):
    return sp.sympify(value,locals={'N':N,'pi2':pi2})


def exact_pair(rows):
    return {str(rank):[str(q) for q in pair] for rank,pair in sorted(rows.items())}


def calculate():
    families={name:defaultdict(lambda:[F(0),F(0)]) for name in ('series_parallel','doubled_tetrahedron','prism','bipartite')}
    total=defaultdict(lambda:[F(0),F(0)])
    hashes={}
    modes=coefficients=0
    for index in range(50):
        path=HERE/'values'/f'graph{index:02}.json'
        data=json.loads(path.read_text())
        assert data['graph']==index
        numerator=HERE/'numerators'/f'graph{index:02}.json.gz'
        assert data['original_numerator_sha256']==hashlib.sha256(numerator.read_bytes()).hexdigest()
        original=json.loads(gzip.decompress(numerator.read_bytes()))
        modes+=len(original['mode_receipts'])
        coefficients+=sum(len(row['terms']) for row in original['coefficients'])
        family=('series_parallel' if index<3 else 'doubled_tetrahedron' if index<11 else 'prism' if index<39 else 'bipartite')
        for rank,pair in data['color_rank_values'].items():
            for j,value in enumerate(pair):
                total[int(rank)][j]+=F(value)
                families[family][int(rank)][j]+=F(value)
        hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    assert modes==532 and coefficients==418530
    expected={2:[F(-461057,133650),F(464839,1330560)],4:[F(760981,3402000),F(-130727,5806080)]}
    assert dict(total)==expected
    four_loop=sp.expand(sum(N**rank*(sp.Rational(pair[0].numerator,pair[0].denominator)+pi2*sp.Rational(pair[1].numerator,pair[1].denominator)) for rank,pair in total.items()))
    known=json.loads((HERE/'known_terms.json').read_text())
    tree=expression(known['normalized_tree_detector'])
    theta=expression(known['normalized_theta_detector'])
    assert sp.expand((tree+theta)/30-expression(known['known_detector_divided_by_30']))==0
    coefficient=sp.expand((tree+theta+four_loop)/30)
    expected_coefficient=sp.Rational(1,120)+N**2*(-sp.Rational(98477,3991680)+sp.Rational(64649,21288960)*pi2)+N**4*(sp.Rational(53281,3402000)-sp.Rational(130727,92897280)*pi2)
    assert sp.expand(coefficient-expected_coefficient)==0
    sixth=json.loads((HERE.parent/'order-six/degree_4.json').read_text())
    # a^2/(epsilon*pi*nu)=-N^2/4. This is the actual {i1,i5}
    # contribution, with the established detector value34 and divisor64.
    new_sixth_tree=sp.expand(expression(sixth['normalized_known_tree_detector'])-sp.Rational(17,2)*N**2*coefficient)
    new_sixth_known=sp.expand((new_sixth_tree+expression(sixth['normalized_known_theta_detector']))/64)
    assert sp.expand(new_sixth_known-expression(sixth['known_detector_divided_by_64'])+sp.Rational(17,128)*N**2*coefficient)==0
    for path in (Path(__file__),HERE/'known_terms.json',HERE.parent/'order-six/degree_4.json',ROOT/'notes/5d-cs-all-orders/sections/all_orders.tex'):
        hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    return {
        'pass':True,
        'scope':'The complete original fifth-order physical detector fixes the unique invariant cubic by the existing local Bianchi, contact and cohomology theorem. No independent fifth-order arbitrary-source Ward expansion is claimed.',
        'order_five_census':{'trees':[[1,4],[2,3]],'two_loop_shapes':[[1,3,3],[2,2,3]],'two_loop_decorations_per_shape':56,'four_loop_graphs':50,'one_D_positions_per_graph':10,'source_color_modes':modes,'detector_resistance_coefficients':coefficients},
        'four_loop_family_values_divided_by_pi_squared':{name:exact_pair(rows) for name,rows in families.items()},
        'four_loop_total_divided_by_pi_squared':exact_pair(total),
        'normalization':'epsilon*pi*nu=-1/(64*pi^4); a^2/(epsilon*pi*nu)=-N^2/4; four_loop_heat_factor=(epsilon*pi*nu)^2/pi^2',
        'order_five_detector_divisor':'30',
        'i5_divided_by_a_epsilon_pi_nu_squared':str(coefficient),
        'i5_cubic':'[p0 p1]^5 tr(X0 {X1,X2})',
        'order_six_complete_tree_detector_divided_by_epsilon_pi_nu_cubed':str(new_sixth_tree),
        'order_six_tree_plus_theta_detector_divided_by_64_epsilon_pi_nu_cubed':str(new_sixth_known),
        'order_six_remainder':{'four_loop_graphs':50,'one_i2_positions':500,'two_i1_positions':2250,'total_four_loop_decoration_assignments':2750,'bare_six_loop_vertices':14,'bare_six_loop_edges':19,'bare_six_loop_core_vertices':10,'bare_six_loop_core_edges':15,'bare_six_loop_census_computed':False,'full_i6_computed':False},
        'input_hashes':hashes}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=calculate();path=HERE/'assembly.json'
    if args.write:path.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    else:assert json.loads(path.read_text())==result
    for key in ('four_loop_total_divided_by_pi_squared','i5_divided_by_a_epsilon_pi_nu_squared','order_six_complete_tree_detector_divided_by_epsilon_pi_nu_cubed','order_six_tree_plus_theta_detector_divided_by_64_epsilon_pi_nu_cubed','order_six_remainder'):
        print(key,result[key])
    print('PASS exact original fifth-order assembly; full sixth order remains open')


if __name__=='__main__':main()
