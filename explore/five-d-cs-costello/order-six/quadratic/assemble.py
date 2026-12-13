"""Assemble the complete four-loop contribution without duplicate series-parallel terms."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(1,str(HERE.parent))
from current_checkpoint import calculate as lower, N, pi2, expression
from bare_detector import calculate as detector
from calculate import graphs, color_modes, COLOR


def polynomial(row):
    return sp.expand(sum(sp.Rational(x)*N**int(power)*pi2**j
                         for power,values in row.items() for j,x in enumerate(values)))


def coefficients(expr):
    result = {str(r):[str(expr.coeff(N,r).coeff(pi2,j)) for j in (0,1)]
              for r in (0,2,4,6)}
    assert polynomial(result) == expr
    return result


def calculate():
    previous = lower()
    target = HERE.parent/'current_checkpoint.json'
    assert previous == json.loads(target.read_text())
    bare = detector()
    assert json.loads(json.dumps(bare)) == json.loads((HERE/'bare_detector.json').read_text())
    ladder_path = HERE.parent/'ladders/values.json'
    ladders = json.loads(ladder_path.read_text())
    indices = [row['graph'] for row in ladders['graphs']]
    assert indices == [0,1,2] and not set(indices).intersection(bare['zero_on_original_detector'])
    ladder_sum = polynomial({k:[v] for k,v in ladders['detector_divided_by_epsilon_pi_nu_cubed'].items()})
    assert ladder_sum == sum(polynomial({k:[v] for k,v in row['normalized_detector'].items()})
                             for row in ladders['graphs'])
    sp_path = HERE.parent/'series-parallel/values.json'
    controls = json.loads(sp_path.read_text())
    source = ROOT/'deepen/o3/higher_orders/four-loop-graphs.json'
    files = [Path(__file__),target,sp_path,ladder_path,source,COLOR,HERE/'bare_detector.json',
             HERE/'quadratic.cpp', HERE/'calculate.py', HERE/'primitive.py',
             HERE.parents[1]/'order-five/marked_inputs.py',
             HERE.parents[1]/'order-five/reconstruct_marked.py',
             source.parent/'four_loop_reduction/reconstruct.py',
             source.parent/'four_loop_reduction/chain_moments.py',
             source.parent/'four_loop_reduction/reconstruct_cores.py',
             ROOT/'code/htk/_bulk_period_worker.py',
             ROOT/'explore/circuit-general/cores/odd_three_point.py']
    assert len(graphs) == 50
    sectors = {'square':0,'pair':0}
    totals = Counter()
    by_core = Counter()
    for i,graph in enumerate(graphs):
        path = HERE/f'graph{i:02}.json'
        files.append(path)
        record = json.loads(path.read_text())
        assert record['graph']==i and record['chains']==graph['chains']
        assert record['placements']==55 and record['aut']==graph['aut']
        totals['graphs'] += 1
        totals['placements'] += record['placements']
        checks = record['mode_checks']
        expected = [[list(map(list,s)),list(k)] for s,modes in color_modes(i) for k,v in modes]
        assert [r[:2] for r in checks] == expected
        keys = {tuple(row[1]) for row in expected}
        assert [(s['kind'],s['rank']) for s in record['sectors']] == sorted(keys)
        totals['off_grid_comparisons'] += len(checks)
        parts = {'square':0,'pair':0}
        for row in record['sectors']:
            assert row['stats']['weighted_scalar_orbits'] == row['terms']
            parts[row['kind']] += polynomial({row['rank']:row['normalized']})
            totals['weighted_scalar_orbits'] += row['terms']
            totals['labelled_nonzero_terms'] += row['labelled']
            totals['primitive_worker_controls'] += len(row['stats'].get('worker_controls',[]))
            totals['primitive_cyclic_inequalities'] += row['stats'].get('cyclic_inequalities',0)
        value = sp.expand(-((3*N**2+10)*parts['square']+5*N**2*parts['pair'])/20)
        assert value == polynomial(record['combined'])
        for kind,v in parts.items():
            sectors[kind] += v
        if i<3:
            old = controls['graphs'][i]
            for kind,name in [('square','one_order_two'),('pair','two_order_one')]:
                assert parts[kind] == polynomial({k:[v] for k,v in old[name]['total'].items()})
            assert value == polynomial({k:[v] for k,v in old['complete_contribution_divided_by_epsilon_pi_nu_cubed'].items()})
        by_core[max(k for k in (0,3,11,39) if k<=i)] += value
    assert totals['placements']==2750
    all_four = sum(by_core.values())
    assert all_four == sp.expand(-(3*N**2+10)*sectors['square']/20-N**2*sectors['pair']/4)
    old_value = expression(previous['known_detector_divided_by_64_epsilon_pi_nu_cubed'])
    new_value = sp.expand(old_value+(all_four-by_core[0]+ladder_sum)/64)
    fifth = HERE.parents[1]/'order-five/assembly.json'
    tree_theta = expression(json.loads(fifth.read_text())['order_six_tree_plus_theta_detector_divided_by_64_epsilon_pi_nu_cubed'])
    assert new_value == sp.expand(tree_theta+(all_four+ladder_sum)/64)
    return dict(scope='Original determining input. Every four-loop decoration, all trees, both theta shapes and three bare six-loop ladders. Other bare six-loop graphs remain.',
                counts=dict(totals),normalized_channels=['1','pi^2'],
                before_vertex_couplings={k:coefficients(v) for k,v in sectors.items()},
                four_loop_by_first_graph={str(k):coefficients(v) for k,v in by_core.items()},
                four_loop_divided_by_epsilon_pi_nu_cubed=coefficients(all_four),
                ladders_divided_by_epsilon_pi_nu_cubed=coefficients(ladder_sum),
                known_detector_divided_by_64_epsilon_pi_nu_cubed=coefficients(new_value),
                remaining_four_loop_graphs=0,remaining_four_loop_vertex_placements=0,
                six_loop_nonzero_colors=bare['nonzero_full_colors'],
                six_loop_remaining_determining_graphs=bare['remaining_bare_graphs']-len(indices),
                full_i6_computed=False,
                input_sha256={str(path.relative_to(ROOT)):sha256(path.read_bytes()).hexdigest()
                              for path in files})


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    content = json.dumps(calculate(),sort_keys=True,indent=2)+'\n'
    target = HERE/'assembly.json'
    if args.write:
        target.write_text(content)
    else:
        assert target.read_text()==content
    print(content,end='')
