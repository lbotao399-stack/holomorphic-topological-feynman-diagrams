"""Complete original thirteen-edge first-current tensor on subdivided K3,4."""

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
sys.path[:0] = [str(HERE.parent/'first-current'),str(HERE.parent)]

import importlib.util
spec = importlib.util.spec_from_file_location('segment_currents',HERE.parent/'first-current/calculate.py')
segments = importlib.util.module_from_spec(spec)
spec.loader.exec_module(segments)

from flint import fmpq
from kernel import (CORE,CONTEXT,Graph,add_at,as_fraction,local_terms,polynomial,
                    star,star_bank,terminal_wick,tree_pairs)
from verify import subdivision
from htk import brute


@lru_cache(maxsize=None)
def inserted_local_terms(pattern,degree,extra):
    slots = tuple((kind,i) for i,kind in enumerate(pattern) if kind>=0)
    slots += ((1,extra),)+((2,None),)*degree
    terms = Counter()
    def expand(remaining,powers,ell,coordinates,weight):
        if not remaining:
            terms[powers,ell,coordinates] += weight
            return
        (kind,i),tail = remaining[0],remaining[1:]
        for j in range(3):
            if j==i:
                continue
            power = add_at(powers,j)
            if i:
                expand(tail,power,ell+1,add_at(coordinates,2*kind+i-1),weight)
            if j:
                sign = 1 if kind==2 else -1
                expand(tail,power,ell+1,add_at(coordinates,2*kind+j-1),sign*weight)
        for position,(other,_) in enumerate(tail):
            if kind==other==0:
                factor = F(1,2)
            elif {kind,other}=={1,2}:
                factor = -1
            else:
                continue
            expand(tail[:position]+tail[position+1:],powers,ell+1,coordinates,factor*weight)
    expand(slots,(0,0,0),0,(0,)*6,F(1,factorial(degree)))
    return {key:value for key,value in terms.items() if value}


@lru_cache(maxsize=None)
def inserted_star_terms(pattern,degree,extra):
    terms = Counter()
    for (powers,ell,coordinates),weight in inserted_local_terms(pattern,degree,extra).items():
        beta = tuple(F(1,2)+int(kind>=0)+int(i==extra)+power
                     for i,(kind,power) in enumerate(zip(pattern,powers)))
        for sides,value in star(beta,F(3,2)+ell).items():
            terms[sides+coordinates] += weight*value
    return {key:value for key,value in terms.items() if value}


@lru_cache(maxsize=None)
def inserted_star_bank(degree,extra):
    patterns = [pattern for pattern in product((0,1),repeat=3) if 0 in pattern and 1 in pattern]
    rows = {pattern:inserted_star_terms(pattern,degree,extra) for pattern in patterns}
    shift = tuple(-min(key[i] for row in rows.values() for key in row) for i in range(4))+(0,)*6
    return {pattern:polynomial(row,shift) for pattern,row in rows.items()},shift


def independent_degrees():
    # The current on14 preserves only the interchange of satellites5 and6.
    return [degrees for degrees in product(range(7),repeat=6)
            if sum(degrees)==6 and degrees[4]<degrees[5]]


def inserted_integrand(degrees):
    left,right,*at_stars = degrees
    banks = [star_bank(True,at_stars[0]),inserted_star_bank(at_stars[1],1),
             star_bank(False,at_stars[2]),star_bank(False,at_stars[3])]
    shift = tuple(map(sum,zip(*(offset for _,offset in banks))))
    first_patterns,last_patterns,first_matrix,last_matrix = segments.tree_pair_factorization()
    first_polys = [banks[0][0][(-1,p[1],p[2])]*banks[1][0][q] for p,q in first_patterns]
    last_polys = [banks[2][0][p]*banks[3][0][q] for p,q in last_patterns]
    total = CONTEXT.constant(0)
    for column in range(6):
        first = sum((fmpq(row[column].numerator,row[column].denominator)*value
                     for row,value in zip(first_matrix,first_polys) if row[column]),CONTEXT.constant(0))
        last = sum((fmpq(coefficient.numerator,coefficient.denominator)*value
                    for coefficient,value in zip(last_matrix[column],last_polys) if coefficient),CONTEXT.constant(0))
        total += first*last
    total *= CONTEXT.gen(8)**left*CONTEXT.gen(9)**right/(factorial(left)*factorial(right))
    return total,shift


def point_checks(degrees):
    graph = Graph(7,CORE)
    checks = []
    for seed in (1,3):
        times = tuple(F(i*seed+2,(i+seed)%4+1) for i in range(1,13))
        conductances = tuple(1/time for time in times)
        response = [row+[F(0)] for row in brute.response(graph,times)]
        flow = [[row[k]-row[0] for k in range(1,7)] for row in response]
        covariance = [[(row[a]-row[b])*conductance/2
                       for (a,b),conductance in zip(CORE,conductances)] for row in response]
        @lru_cache(maxsize=None)
        def wick(edges):
            if not edges:
                return F(1)
            first,*tail = edges
            return sum(covariance[first][edge]*wick(tuple(tail[:i]+tail[i+1:]))
                       for i,edge in enumerate(tail))
        variables = CONTEXT.gens()[4:]
        currents = [sum((fmpq(value.numerator,value.denominator)*variable
                         for value,variable in zip(row,variables)),CONTEXT.constant(0)) for row in flow]
        original = CONTEXT.constant(0)
        for top,sign in tree_pairs(CORE):
            holomorphic = (currents[edge] for edge in range(1,12) if edge not in top)
            weight = sign*wick(top)
            original += fmpq(weight.numerator,weight.denominator)*currents[5]*prod(holomorphic)
        coefficients = {tuple(map(int,ex[4:])):as_fraction(value) for ex,value in original.terms()}
        totals = [sum(conductances[4*i+j] for i in range(3)) for j in range(4)]
        sides = [sum(conductances[4*((i+1)%3)+j]*conductances[4*((i+2)%3)+j]/totals[j]
                     for j in range(4)) for i in range(3)]
        determinant = sides[0]*sides[1]+sides[0]*sides[2]+sides[1]*sides[2]
        @lru_cache(maxsize=None)
        def satellite(j,pattern,degree):
            terms = inserted_local_terms(pattern,degree,1) if j==1 else local_terms(pattern,degree)
            local = Counter()
            for (powers,ell,coordinates),value in terms.items():
                local[(0,)*4+coordinates] += value*prod(g**power for g,power in zip(conductances[j::4],powers))/totals[j]**ell
            return polynomial(local,(0,)*10)
        for count,degrees_at_vertices in enumerate(degrees,1):
            combined = CONTEXT.constant(0)
            for top,sign in tree_pairs(CORE):
                term = CONTEXT.gen(8)**degrees_at_vertices[0]*CONTEXT.gen(9)**degrees_at_vertices[1]
                term /= factorial(degrees_at_vertices[0])*factorial(degrees_at_vertices[1])
                for j in range(4):
                    pattern = tuple(-1 if i*4+j==0 else int(i*4+j not in top) for i in range(3))
                    term *= satellite(j,pattern,degrees_at_vertices[2+j])
                combined += sign*term
            value = fmpq(0)
            for ex,coefficient in combined.terms():
                for marks,weight in terminal_wick(tuple(map(int,ex[4:]))).items():
                    scalar = weight*prod(side**power for side,power in zip(sides,marks))/determinant**sum(marks)
                    value += coefficient*fmpq(scalar.numerator,scalar.denominator)
            assert prod(conductances[1:])*conductances[5]*as_fraction(value) == coefficients.get(degrees_at_vertices,0)
            if count%25==0:
                print('original grounded coefficient control',seed,count,len(degrees),flush=True)
        checks.append(dict(seed=seed,times=list(map(str,times)),source_coefficients=len(degrees)))
        print('all original grounded coefficients passed',seed,flush=True)
    return checks


def transpose_sources(polynomial,permutation,sign=1):
    return Counter({(tuple(ex[permutation[i]] for i in range(6)),channel):sign*value
                    for (ex,channel),value in polynomial.items()})


def source_times(polynomial,vertex):
    return Counter({(add_at(ex,vertex-1),channel):value for (ex,channel),value in polynomial.items()})


def add_polynomials(*terms):
    out = Counter()
    for coefficient,polynomial in terms:
        for key,value in polynomial.items():
            out[key] += coefficient*value
    return Counter({key:value for key,value in out.items() if value})


def assemble(rows):
    core_bare = Counter({(tuple(ex[:6]),('sqrtpi^6','sqrtpi^10').index(label)):F(value)
                         for ex,label,value in json.loads((HERE.parent/'bare.json').read_text())['bare_polynomial'] if ex[-1]==1})
    current14 = Counter()
    for ex,values in rows.items():
        for channel,value in enumerate(values):
            current14[ex,channel] += value
            current14[ex[:4]+(ex[5],ex[4]),channel] -= value
    current14 = Counter({key:value for key,value in current14.items() if value})
    terminal_swap = (1,0,2,3,4,5)
    swap45 = (0,1,2,4,3,5)
    swap46 = (0,1,2,5,4,3)
    flows = [None]*12
    flows[5] = current14
    flows[6] = transpose_sources(current14,swap45,-1)
    flows[7] = transpose_sources(current14,swap46,-1)
    for edge in (5,6,7):
        flows[edge+4] = transpose_sources(flows[edge],terminal_swap)
    flows[4] = add_polynomials((1,source_times(core_bare,1)),*((-1,flows[edge]) for edge in (5,6,7)))
    flows[8] = add_polynomials((1,source_times(core_bare,2)),*((-1,flows[edge]) for edge in (9,10,11)))
    for satellite in (4,5,6):
        flows[satellite-3] = add_polynomials((-1,source_times(core_bare,satellite)),
                                           (-1,flows[satellite+1]),(-1,flows[satellite+5]))
    flows[0] = add_polynomials((-1,source_times(core_bare,3)),(-1,flows[4]),(-1,flows[8]))
    assert flows[8] == transpose_sources(flows[4],terminal_swap)
    assert flows[2] == transpose_sources(flows[1],swap45,-1)
    assert flows[3] == transpose_sources(flows[1],swap46,-1)
    independent03 = Counter()
    for row in json.loads((HERE.parent/'first-current/checks.json').read_text())['coefficients']:
        ex = tuple(row['degrees'])
        values = tuple(map(F,row['channels']))
        for first,second in sorted({ex[:2],ex[1::-1]}):
            for permutation in permutations(range(3)):
                sign = (-1)**sum(permutation[i]>permutation[j] for i in range(3) for j in range(i+1,3))
                full = (first,second,ex[2],*(ex[3+i] for i in permutation))
                for channel,value in enumerate(values):
                    independent03[full,channel] += sign*value
    assert flows[0] == Counter({key:value for key,value in independent03.items() if value})
    core_identity_count = 0
    for vertex in range(1,7):
        difference = add_polynomials(*((int(vertex==a)-int(vertex==b),flow)
                                      for (a,b),flow in zip(CORE,flows)),(-1,source_times(core_bare,vertex)))
        assert not difference
        core_identity_count += 2*462
    def integrate_split(poly):
        out = Counter()
        for (ex,channel),value in poly.items():
            for k in range(ex[2]+1):
                full = ex[:2]+(ex[2]-k,)+ex[3:]+(k+1,)
                out[full,channel] += F(comb(ex[2],k),k+1)*value
        return Counter({key:value for key,value in out.items() if value})
    integrated = list(map(integrate_split,flows))
    first = add_polynomials((1,integrated[0]),(-1,segments.shifted_bare_polynomial()))
    bare = Counter({(tuple(ex),('sqrtpi^6','sqrtpi^10').index(label)):F(value)
                    for ex,label,value in json.loads((HERE.parent/'bare.json').read_text())['bare_polynomial']})
    second = add_polynomials((1,first),(1,Counter({(add_at(ex,6),channel):value for (ex,channel),value in bare.items()})))
    original_flows = [first,second,*integrated[1:]]
    original_edges = subdivision(CORE).edges
    for vertex in range(1,8):
        rhs = Counter({(add_at(ex,vertex-1),channel):value for (ex,channel),value in bare.items()})
        difference = add_polynomials(*((int(vertex==a)-int(vertex==b),flow)
                                      for (a,b),flow in zip(original_edges,original_flows)),(-1,rhs))
        assert not difference
    existing = json.loads((HERE.parent/'first-current/values.json').read_text())
    assert segments.serialize(first)==existing['first_current_07']
    assert segments.serialize(second)==existing['first_current_73']
    return original_flows,core_identity_count


def replay(write=False,start=0,stop=None):
    degrees = independent_degrees()
    assert len(degrees)==166
    selected = degrees[start:stop]
    checkpoint = HERE/'coefficients.partial.json'
    if start:
        state = json.loads(checkpoint.read_text())
        assert len(state['coefficients'])==start
    else:
        state = dict(original_grounded=point_checks(degrees),coefficients=[])
    rows = {tuple(row['degrees']):tuple(map(F,row['channels'])) for row in state['coefficients']}
    for ordinal,degrees_at_vertices in enumerate(selected,start):
        clock = perf_counter()
        integrand,shift = inserted_integrand(degrees_at_vertices)
        groups = segments.exact_derivative_groups(integrand,shift)
        ordinary = segments.exact_reduced_moments(groups)
        raised = segments.exact_reduced_moments(groups,True)
        value = segments.integrate_moments(ordinary)
        assert value==segments.integrate_moments(raised)
        rows[degrees_at_vertices] = value
        state['coefficients'].append(dict(degrees=list(degrees_at_vertices),channels=list(map(str,value)),
                                          terminal_monomials=len(integrand),wick_groups=len(groups),
                                          side_moments=[len(ordinary),len(raised)]))
        print(ordinal+1,166,degrees_at_vertices,value,f'{perf_counter()-clock:.3f}s',flush=True)
        if write:
            checkpoint.write_text(json.dumps(state,indent=2)+'\n')
    if len(rows)<166:
        return
    flows,core_count = assemble(rows)
    state['core_conservation_coefficient_positions']=core_count
    state['original_conservation_coefficient_positions']=7*2*1716
    state['independent_original03_coefficients']=17
    state['original_edges']=13
    data = dict(scope='Every original first current on all thirteen edges, arbitrary balanced original sources; no selected source direction.',
                source_vertices=list(range(1,8)),edges=subdivision(CORE).edges,
                currents=[dict(edge=list(edge),polynomial=segments.serialize(flow))
                          for edge,flow in zip(subdivision(CORE).edges,flows)])
    for name,contents in (('values.json',data),('checks.json',state)):
        content = json.dumps(contents,indent=2)+'\n'
        if write:
            (HERE/name).write_text(content)
        elif (HERE/name).read_text()!=content:
            raise ArithmeticError(name+' differs from the regenerated complete current tensor')
    if write:
        checkpoint.unlink()


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int)
    options=parser.parse_args()
    replay(options.write,options.start,options.stop)
