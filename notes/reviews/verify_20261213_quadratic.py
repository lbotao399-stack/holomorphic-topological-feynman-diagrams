"""Check every original order-six four-loop color weight, controls and assembly."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
SIX = ROOT / 'explore/five-d-cs-costello/order-six'
BASE = SIX / 'quadratic'
sys.path.insert(0, str(BASE))
import calculate

P = ((1, 0), (0, 1), (1, 1), (-2, -2))
ALL = tuple(permutations(range(4)))
PAIRS = tuple(combinations_with_replacement(range(10), 2))
HASH = {}


def read(path):
    raw = path.read_bytes()
    HASH[str(path.relative_to(ROOT))] = sha256(raw).hexdigest()
    return json.loads(raw)


def check(condition, label):
    if not condition:
        raise ArithmeticError(str(label))


def signature(sources):
    # All six minors, with no division. The only allowed ambiguity is sign.
    m = tuple(x*v-y*u for (x, y), (u, v) in combinations(sources, 2))
    check(1 in m or -1 in m, 'source minor')
    return min(m, tuple(-x for x in m))


def colors(tensor, perm):
    # tr(E_i E_j ... E_k) is a product of Kronecker deltas.
    # The matrix indexed by a is E_{a, a+1 mod 4}.
    sign = 1
    for i, j in combinations(range(4), 2):
        if perm[i] > perm[j]:
            sign *= -1
    row = Counter()
    for data in tensor:
        if all((perm[i] + 1) % 4 == perm[j] for word in data['trace']
               for i, j in zip(word, word[1:] + word[:1])):
            for rank, coefficient in data['rank_coefficients']:
                row[rank] += sign * coefficient
    return {k: v for k, v in row.items() if v}


def mode_check(index, data, archive):
    placements = {(x['vertex'],)*2: x['tensor'] for x in data['one_order_two']}
    placements.update({tuple(x['vertices']): x['tensor'] for x in data['two_order_one']})
    check(len(data['one_order_two']) == 10 and len(data['two_order_one']) == 45
          and set(placements) == set(PAIRS), (index, 'original placements'))
    check(all(placements[(i,i)] == data['bare'] for i in range(10)), 'order-two color')
    groups = defaultdict(Counter)
    direct = {}
    for perm in ALL:
        sig = signature([P[j] for j in perm])
        for position, tensor in placements.items():
            kind = 'square' if position[0] == position[1] else 'pair'
            direct[perm, position] = weights = colors(tensor, perm)
            for rank, value in weights.items():
                groups[sig, kind, rank][position] += value
    expected = {k: [v[p] for p in PAIRS] for k, v in groups.items() if any(v.values())}
    actual = {(signature(s), kind, rank): list(weights)
              for s, channels in calculate.color_modes(index)
              for (kind, rank), weights in channels}
    check(expected == actual, (index, 'all marked color vectors'))
    receipts = [(signature(s), kind, rank) for s, (kind, rank), *_ in archive['mode_checks']]
    check(len(receipts) == len(expected) and set(receipts) == set(expected), 'mode coverage')
    return direct


def sp_check(old, direct, record, sectors):
    index = old['graph']
    reference = old['one_order_two']['by_vertex']
    order = [(i,i) for i in range(10)] + list(combinations(range(10), 2))
    pairs = old['two_order_one']['by_vertex_pair']
    check([tuple(row['vertices']) for row in pairs] == order[10:], 'old pair order')
    reference = reference + [row['coefficients'] for row in pairs]
    raw = old['source_permutations']
    check({tuple(row['permutation']) for row in raw} == set(ALL) and len(raw) == 24, 'SP inputs')
    values = defaultdict(Counter)
    for row in raw:
        perm = tuple(row['permutation'])
        for pair, integral in zip(order, row['all_55_geometric_integrals_divided_by_pi_squared'], strict=True):
            for rank, count in direct[perm, pair].items():
                values[pair][rank] += F(integral)*count / old['automorphism_order']
    totals = Counter()
    for pair, expected in zip(order, reference, strict=True):
        result = {str(k): str(v) for k, v in values[pair].items() if v}
        check(result == expected, (index, pair, 'direct SP integral'))
        kind = 'square' if pair[0] == pair[1] else 'pair'
        for rank, value in values[pair].items():
            totals[kind,rank] += value
    for k in set(totals) | set(sectors):
        check((totals[k], 0) == sectors.get(k, (0,0)), (index, k, 'SP sectors'))
    for rank, channels in record['combined'].items():
        old_value = old['complete_contribution_divided_by_epsilon_pi_nu_cubed'].get(rank, '0')
        check(channels == [old_value, '0'], (index, rank, 'SP Wick sum'))


def audit(count=50):
    HASH.clear()
    graphs = read(ROOT / 'deepen/o3/higher_orders/four-loop-graphs.json')
    inputs = read(SIX / 'census/four_loop_quadratic_colors.json')
    sp = read(SIX / 'series-parallel/values.json')['graphs']
    check(len(graphs) == len(inputs) == 50 and 3 <= count <= 50, 'graph count')
    full, totals, modes, planar_nonzero, requests = Counter(), Counter(), 0, [], 0
    for i in range(count):
        result = read(BASE / f'graph{i:02}.json')
        check(result['graph'] == inputs[i]['graph'] == i and result['placements'] == 55
              and graphs[i]['aut'] == result['aut'] and graphs[i]['chains'] == result['chains'],
              (i, 'original graph'))
        direct = mode_check(i, inputs[i], result)
        modes += len(result['mode_checks'])
        sectors = {(s['kind'], s['rank']): tuple(map(F, s['normalized'])) for s in result['sectors']}
        check(len(sectors) == len(result['sectors']) and
              set(sectors) == {tuple(entry[1]) for entry in result['mode_checks']}, 'sectors')
        requests += sum(s['terms'] for s in result['sectors'])
        if i < 3:
            sp_check(sp[i], direct, result, sectors)

        # Compare the second planar phase derivative to the separately
        # integrated first derivative. The cyclic phase on this input equals 1.
        prior = read(SIX.parent / f'order-five/values/graph{i:02}.json')
        first = tuple(map(F, prior['color_rank_values'].get('4', ['0','0'])))
        second = tuple(a+2*b for a, b in zip(sectors.get(('square',4), (0,0)),
                                             sectors.get(('pair',4), (0,0)), strict=True))
        check(first == second, (i, 'rank-four disk phase'))
        if any(first):
            planar_nonzero.append(i)

        # Evaluate the original unexpanded coupling factors at four
        # distinct ranks. Degree at most three in N^2 makes this conclusive.
        check(set(result['combined']) == {'0','2','4','6'} and
              all(k in ('square', 'pair') and n in (0,2,4) for k,n in sectors), 'rank bounds')
        for n in (4, 5, 6, 7):
            for channel in (0, 1):
                evaluation = sum(v[channel] * n**r * (F(-3*n*n-10,20) if k == 'square'
                                                       else F(-n*n,4))
                                 for (k,r),v in sectors.items())
                stored = sum(F(v[channel])*n**int(k) for k,v in result['combined'].items())
                check(evaluation == stored, (i, n, channel, 'Wick sum'))
        for k, entry in result['combined'].items():
            for channel, v in enumerate(entry):
                full[int(k),channel] += F(v)
        for (kind, rank), entry in sectors.items():
            for channel, v in enumerate(entry):
                totals[kind,rank,channel] += v

    combined = {str(r): [str(full[r,j]) for j in range(2)] for r in (0,2,4,6)}
    sectors = {k: {str(r): [str(totals[k,r,j]) for j in range(2)] for r in (0,2,4,6)}
               for k in ('square','pair')}
    if count == 50:
        current = read(SIX / 'current_checkpoint.json')
        old = current['known_rank_coefficients']
        already_counted = read(SIX / 'series-parallel/values.json')['total_divided_by_epsilon_pi_nu_cubed']
        ladders = read(SIX / 'ladders/values.json')['detector_divided_by_epsilon_pi_nu_cubed']
        known = {}
        for rank, entry in old.items():
            terms = entry.replace(' ', '').replace('-', '+-').split('+')
            coeffs = [F(0), F(0)]
            for term in filter(None, terms):
                coeffs[int('*pi2' in term)] += F(term.replace('*pi2', ''))
            coeffs[0] += (F(ladders[rank]) - F(already_counted.get(rank,'0'))) / 64
            known[rank] = [str(c + F(d) / 64) for c,d in zip(coeffs,combined[rank],strict=True)]
        assembly = read(BASE / 'assembly.json')
        check(assembly['known_detector_divided_by_64_epsilon_pi_nu_cubed'] == known, 'detector')
        check(assembly['four_loop_divided_by_epsilon_pi_nu_cubed'] == combined, 'graph sum')
        check(assembly['before_vertex_couplings'] == sectors, 'channel sums')
        check(assembly['ladders_divided_by_epsilon_pi_nu_cubed'] ==
              {k:[v,'0'] for k,v in ladders.items()}, 'ladders')
        check(assembly['six_loop_remaining_determining_graphs'] == 4368
              and not assembly['full_i6_computed'], 'six-loop scope')
    return {'graph_count': count, 'placements': count*55, 'permuted_placements': count*55*24,
            'source_color_modes': modes, 'weighted_scalar_orbits_in_receipts': requests,
            'independent_series_parallel_inputs': 3*55*24, 'separate_series_parallel_placements': 3*55,
            'planar_phase_checks': count*2, 'nonzero_planar_graphs': planar_nonzero,
            'coupling_substitution_tests': count*4*2,
            'normalized_channels': ['1', 'pi^2'],
            'four_loop_detector': combined, 'sectors': sectors, 'full_sixth_order': False,
            'tree_theta_four_loops_and_ladders_over_64': known if count == 50 else None,
            'input_sha256': HASH}


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2, sort_keys=True))
