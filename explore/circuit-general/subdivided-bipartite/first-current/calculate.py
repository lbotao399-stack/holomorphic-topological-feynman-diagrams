"""All-source first currents on both original subdivided K3,4 segments."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
import json
from math import comb, factorial, prod
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from flint import fmpq
from kernel import (CORE, CONTEXT, Graph, as_fraction, derivative_groups, differentiate,
                    integrate_moments, local_terms, perm_sign, polynomial,
                    reduced_moments, star_bank, terminal_wick, tree_pairs)
from verify import subdivision
from htk import brute


@lru_cache(maxsize=None)
def exact_terminal_wick(counts):
    return {key:fmpq(value.numerator,value.denominator)
            for key,value in terminal_wick(counts).items()}


def exact_derivative_groups(integrand,shift):
    result = {}
    for ex,coefficient in integrand.terms():
        powers = tuple(int(power)-offset for power,offset in zip(ex,shift))
        for marks,weight in exact_terminal_wick(powers[4:]).items():
            key = tuple(sorted(zip(powers[:3],marks))),powers[3]
            result[key] = result.get(key,0)+weight*coefficient
    return {key:as_fraction(value) for key,value in result.items() if value}


@lru_cache(maxsize=None)
def exact_derivative(power,perimeter,count):
    return {key:fmpq(value.numerator,value.denominator)
            for key,value in differentiate(power,perimeter,count).items()}


def exact_reduced_moments(groups,raise_dimension=False):
    """The original finite derivative sum, with FLINT exact rational arithmetic."""
    moments = {}
    for (pairs,c),weight in groups.items():
        weight = fmpq(weight.numerator,weight.denominator)
        degree = sum(mark for _,mark in pairs)
        shifts = ((1,1,0),(1,0,1),(0,1,1)) if raise_dimension else ((0,0,0),)
        for increments in shifts:
            (a,i),(b,j),(w,k) = [(power,mark+step) for (power,mark),step in zip(pairs,increments)]
            for (p,s),x in exact_derivative(a,c,i).items():
                first = weight*x
                for (q,t),y in exact_derivative(b,s,j).items():
                    second = first*y
                    for (r,v),z in exact_derivative(w,t,k).items():
                        key = degree+int(raise_dimension),tuple(sorted((p,q,r))),v
                        moments[key] = moments.get(key,0)+second*z
    return {key:as_fraction(value) for key,value in moments.items() if value}


def independent_degrees():
    return [d for d in product(range(7), repeat=6)
            if sum(d) == 6 and d[0] >= d[1] and d[3] < d[4] < d[5]]


@lru_cache(maxsize=None)
def tree_pair_factorization():
    """Exact rank-six contraction of the original 108 oriented tree pairs."""
    import sympy as sp
    rows = []
    for top,sign in tree_pairs(CORE):
        patterns = tuple(tuple(int(i*4+j not in top) for i in range(3)) for j in range(4))
        rows.append((patterns,sign))
    left = sorted({patterns[:2] for patterns,_ in rows})
    right = sorted({patterns[2:] for patterns,_ in rows})
    matrix = sp.zeros(len(left),len(right))
    for patterns,sign in rows:
        matrix[left.index(patterns[:2]),right.index(patterns[2:])] += sign
    first,second = matrix.rank_decomposition()
    assert first*second == matrix
    assert matrix.shape == (15,30) and first.cols == 6
    return left,right,[[F(value) for value in row] for row in first.tolist()],[[F(value) for value in row] for row in second.tolist()]


def inserted_integrand(degrees):
    """The virtual leg 03 is restored by the inserted original core current."""
    left, right, *at_stars = degrees
    banks = [star_bank(False, degree) for degree in at_stars]
    shift = tuple(map(sum, zip(*(s for _, s in banks))))
    terminal = CONTEXT.gen(8)**left * CONTEXT.gen(9)**right / (factorial(left)*factorial(right))
    left,right,first,second = tree_pair_factorization()
    left_polys = [banks[0][0][p]*banks[1][0][q] for p,q in left]
    right_polys = [banks[2][0][p]*banks[3][0][q] for p,q in right]
    total = CONTEXT.constant(0)
    for column in range(6):
        a = sum((fmpq(row[column].numerator,row[column].denominator)*value
                 for row,value in zip(first,left_polys) if row[column]),CONTEXT.constant(0))
        b = sum((fmpq(coefficient.numerator,coefficient.denominator)*value
                 for coefficient,value in zip(second[column],right_polys) if coefficient),CONTEXT.constant(0))
        total += a*b
    return terminal*total, shift


def literal_inserted_integrand(degrees):
    left,right,*at_stars = degrees
    banks = [star_bank(False,degree) for degree in at_stars]
    shift = tuple(map(sum,zip(*(offset for _,offset in banks))))
    terminal = CONTEXT.gen(8)**left*CONTEXT.gen(9)**right/(factorial(left)*factorial(right))
    total = CONTEXT.constant(0)
    for top,sign in tree_pairs(CORE):
        term = terminal
        for j,(bank,_) in enumerate(banks):
            term *= bank[tuple(int(i*4+j not in top) for i in range(3))]
        total += sign*term
    return total,shift


def replay_literal_controls():
    for reference in json.loads((HERE/'fraction_controls.json').read_text())['coefficients']:
        degrees = tuple(reference['degrees'])
        integrand,shift = literal_inserted_integrand(degrees)
        fast,fast_shift = inserted_integrand(degrees)
        assert fast == integrand and fast_shift == shift
        groups = derivative_groups(integrand,shift)
        ordinary = reduced_moments(groups)
        raised = reduced_moments(groups,True)
        value = integrate_moments(ordinary)
        assert value == integrate_moments(raised)
        row = dict(degrees=list(degrees),channels=list(map(str,value)),
                   terminal_monomials=len(integrand),wick_groups=len(groups),
                   side_moments=[len(ordinary),len(raised)])
        assert row == reference
        print('literal Fraction control',degrees,'passed',flush=True)


def source_polynomial(rows):
    terms = Counter()
    for ex, values in rows.items():
        for t1, t2 in sorted({ex[:2], ex[1::-1]}):
            for permutation in permutations(range(3)):
                stars = tuple(ex[3+i] for i in permutation)
                for k in range(ex[2]+1):
                    full = (t1, t2, ex[2]-k, *stars, k+1)
                    for channel, value in enumerate(values):
                        terms[full, channel] += perm_sign(permutation)*F(comb(ex[2],k),k+1)*value
    return terms


def shifted_bare_polynomial():
    """Integrate the segment-current subtraction (1-x) lambda_7 exactly."""
    bare = json.loads((HERE.parent/'bare.json').read_text())['bare_polynomial']
    # The original bare archive has already integrated x^k. Multiplication
    # by (1-x) changes 1/(k+1) to 1/((k+1)(k+2)). Its lambda_7 exponent is k+1.
    terms = Counter()
    for ex, label, value in bare:
        channel = ('sqrtpi^6', 'sqrtpi^10').index(label)
        new_ex = tuple(ex[:-1]) + (ex[-1]+1,)
        terms[new_ex, channel] += F(value)/F(ex[-1]+1)
    return terms


def serialize(terms):
    return [[list(ex), ('sqrtpi^6', 'sqrtpi^10')[channel], str(value)]
            for (ex, channel), value in sorted(terms.items()) if value]


def at_source(terms, sources):
    assert len(sources) == 8 and sum(sources) == 0
    return tuple(sum(value*prod(source**power for source, power in zip(sources[1:],ex))
                     for (ex, i), value in terms.items() if i == channel)
                 for channel in range(2))


def point_checks(degrees):
    graph = Graph(7, CORE)
    split = subdivision(CORE)
    original = (1, 2, -1, 2, 1, -1, 1, -5)
    points = []
    for seed in (1,3):
        times = tuple(F(i*seed+2, (i+seed)%4+1) for i in range(1,13))
        g = tuple(1/t for t in times)
        response = [row+[F(0)] for row in brute.response(graph,times)]
        flow = [[row[k]-row[0] for k in range(1,7)] for row in response]
        covariance = [[(row[a]-row[b])*h/2 for (a,b),h in zip(CORE,g)] for row in response]
        @lru_cache(maxsize=None)
        def wick(edges):
            if not edges:
                return F(1)
            first,*tail = edges
            return sum(covariance[first][e]*wick(tuple(tail[:i]+tail[i+1:]))
                       for i,e in enumerate(tail))
        variables = CONTEXT.gens()[4:]
        def linear(row):
            return sum((fmpq(c.numerator,c.denominator)*v for c,v in zip(row,variables)),
                       CONTEXT.constant(0))
        currents = list(map(linear,flow))
        full = CONTEXT.constant(0)
        for top,sign in tree_pairs(CORE):
            hol = (currents[i] for i in range(12) if i not in top)
            weight = sign*wick(top)
            full += fmpq(weight.numerator,weight.denominator)*prod(hol)
        coefs = {tuple(map(int,ex[4:])):as_fraction(value) for ex,value in full.terms()}
        totals = [sum(g[i*4+j] for i in range(3)) for j in range(4)]
        sides = [sum(g[((i+1)%3)*4+j]*g[((i+2)%3)*4+j]/totals[j] for j in range(4))
                 for i in range(3)]
        determinant = sides[0]*sides[1]+sides[0]*sides[2]+sides[1]*sides[2]
        @lru_cache(maxsize=None)
        def satellite(j,pattern,k):
            local = Counter()
            conductances = g[j::4]
            for (powers,ell,proj),value in local_terms(pattern,k).items():
                local[(0,)*4+proj] += value*prod(h**p for h,p in zip(conductances,powers))/totals[j]**ell
            return polynomial(local,(0,)*10)
        for degrees_at_vertices in degrees:
            combined = CONTEXT.constant(0)
            for top,sign in tree_pairs(CORE):
                term = CONTEXT.gen(8)**degrees_at_vertices[0]*CONTEXT.gen(9)**degrees_at_vertices[1]
                term /= factorial(degrees_at_vertices[0])*factorial(degrees_at_vertices[1])
                for j in range(4):
                    pattern = tuple(int(i*4+j not in top) for i in range(3))
                    term *= satellite(j,pattern,degrees_at_vertices[2+j])
                combined += sign*term
            value = F(0)
            for ex,coefficient in combined.terms():
                for marks,weight in terminal_wick(tuple(map(int,ex[4:]))).items():
                    value += as_fraction(coefficient)*weight*prod(h**p for h,p in zip(sides,marks))/determinant**sum(marks)
            assert prod(g)*value == coefs.get(degrees_at_vertices,0)
        fraction = F(seed,seed+2)
        effective = list(original[1:7])
        effective[2] += fraction*original[7]
        cofactor = sum(value*prod(source**power for source,power in zip(effective,ex))
                       for ex,value in coefs.items())
        core_current = sum(value*source for value,source in zip(flow[0],effective))
        segments = (fraction*times[0], (1-fraction)*times[0], *times[1:])
        density = brute.density(split,segments,[[source] for source in original],T=1,check_basic=True)
        original_response = [row+[F(0)] for row in brute.response(split,segments)]
        original_source_rows = [[row[k]-row[0] for k in range(1,8)] for row in original_response]
        reduced_source_rows = [flow[0]+[fraction*flow[0][2]-(1-fraction)],
                               flow[0]+[fraction*flow[0][2]+fraction]]
        reduced_source_rows.extend(row+[fraction*row[2]] for row in flow[1:])
        assert original_source_rows == reduced_source_rows
        segment_currents = [sum(value*source for value,source in zip(row,original)) for row in original_response[:2]]
        assert segment_currents == [core_current-(1-fraction)*original[7],
                                    core_current+fraction*original[7]]
        assert times[0]*density.coeff*density.radicand*core_current == original[7]*cofactor != 0
        points.append(dict(times=list(map(str,times)),fraction=str(fraction),
                           scaled_inserted_cofactor=str(cofactor),
                           original_segment_currents=list(map(str,segment_currents)),
                           core_current=str(core_current),source_coefficients=len(degrees),
                           original_current_source_columns=13*7))
        print('original-current and full source-coefficient control',seed,'passed',flush=True)
    return points


def replay(write=False):
    degrees = independent_degrees()
    assert len(degrees) == 17
    checks = dict(original_grounded=point_checks(degrees),coefficients=[])
    rows = {}
    for degrees_at_vertices in degrees:
        start = perf_counter()
        integrand,shift = inserted_integrand(degrees_at_vertices)
        groups = exact_derivative_groups(integrand,shift)
        ordinary = exact_reduced_moments(groups)
        raised = exact_reduced_moments(groups,raise_dimension=True)
        value = integrate_moments(ordinary)
        assert value == integrate_moments(raised)
        rows[degrees_at_vertices] = value
        row = dict(degrees=list(degrees_at_vertices),channels=list(map(str,value)),
                   terminal_monomials=len(integrand),wick_groups=len(groups),
                   side_moments=[len(ordinary),len(raised)])
        checks['coefficients'].append(row)
        print(degrees_at_vertices,value,row['side_moments'],f'{perf_counter()-start:.3f}s',flush=True)
        if write:
            (HERE/'coefficients.partial.json').write_text(json.dumps(checks,indent=2)+'\n')
    restored = source_polynomial(rows)
    subtraction = shifted_bare_polynomial()
    first = restored.copy()
    for key,value in subtraction.items():
        first[key] -= value
    second = first.copy()
    for ex,label,value in json.loads((HERE.parent/'bare.json').read_text())['bare_polynomial']:
        key = (tuple(ex[:-1])+(ex[-1]+1,),('sqrtpi^6','sqrtpi^10').index(label))
        second[key] += F(value)
    sources = ((1,2,-1,2,1,-1,1,-5),(-4,1,0,2,-1,0,1,1),(-3,1,-1,1,0,1,2,-1))
    checks['source_values'] = [dict(sources=list(source),first=list(map(str,at_source(first,source))),
                                   second=list(map(str,at_source(second,source)))) for source in sources]
    checks['original_segment_conservation'] = True
    reference = json.loads((HERE/'fraction_controls.json').read_text())
    final_rows = {tuple(row['degrees']):row for row in checks['coefficients']}
    for row in reference['coefficients']:
        assert final_rows[tuple(row['degrees'])] == row
    checks['literal_tree_pair_fraction_controls'] = len(reference['coefficients'])
    checks['tree_pair_matrix_shape'] = [15,30]
    checks['tree_pair_matrix_rank'] = 6
    data = dict(scope='All balanced original sources, original segment currents y_07 and y_73, every degree-seven coefficient.',
                edges=subdivision(CORE).edges,source_vertices=list(range(1,8)),
                first_current_07=serialize(first),first_current_73=serialize(second))
    for filename,value in (('values.json',data),('checks.json',checks)):
        content = json.dumps(value,indent=2)+'\n'
        if write:
            (HERE/filename).write_text(content)
        elif (HERE/filename).read_text() != content:
            raise ArithmeticError(filename+' differs from the regenerated exact result')
    if write:
        (HERE/'coefficients.partial.json').unlink()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--literal-controls',action='store_true')
    args = parser.parse_args()
    if args.literal_controls:
        replay_literal_controls()
    else:
        replay(args.write)
