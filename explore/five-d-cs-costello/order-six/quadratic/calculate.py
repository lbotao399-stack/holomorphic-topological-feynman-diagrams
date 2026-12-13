"""Exact order-six decorated four-loop coefficients on the original detector."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
from math import factorial, gcd, prod
from operator import itemgetter
from pathlib import Path
import json
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
FIFTH = HERE.parents[1]/'order-five'
sys.path[:0] = [str(FIFTH), str(ROOT/'code')]
from marked_inputs import (Reduction, graphs, probe, ribbon, parity, bare_pack, source_data,
                           mark_polynomials, variables)
from reconstruct_marked import unintegrated_density
from reconstruct_cores import symmetries
from htk.bulk_kernels import _BulkPeriodWorker

COLOR = HERE.parent/'census/four_loop_quadratic_colors.json'
colors = json.loads(COLOR.read_text())
PAIRS = list(combinations_with_replacement(range(10), 2))
QUADRATIC = list(combinations_with_replacement(range(5), 2))
QUARTIC = list(combinations_with_replacement(range(5), 4))
SCALE = 4*factorial(12)
POINT = (2,3,5,7,11,13,17,19,23)


def color_modes(index):
    # At a given source direction sum all 24 original assignments with
    # the same signed determinant scale to the sixth power.
    row = colors[index]
    assert row['graph'] == index
    placements = {(x['vertex'],)*2:x['tensor'] for x in row['one_order_two']}
    placements.update({tuple(x['vertices']):x['tensor'] for x in row['two_order_one']})
    assert set(placements) == set(PAIRS)
    modes = {}
    for perm in permutations(range(4)):
        sources = [probe[i] for i in perm]
        minors = [sources[i][0]*sources[j][1]-sources[j][0]*sources[i][1]
                  for i,j in ((0,1),(0,2),(1,2))]
        scale = gcd(*minors)
        assert scale == 1
        if next(n for n in minors if n) < 0:
            scale = -scale
        key = tuple(n//scale for n in minors)
        if key not in modes:
            modes[key] = sources, defaultdict(lambda:[0]*55)
        _, weights = modes[key]
        for i,pair in enumerate(PAIRS):
            for tensor in placements[pair]:
                if ribbon.canon_tau([tuple(perm[j] for j in cycle)
                                     for cycle in tensor['trace']]) != ((0,1,2,3),):
                    continue
                for rank,c in tensor['rank_coefficients']:
                    weights[('square' if pair[0]==pair[1] else 'pair',rank)][i] += parity(perm)*c
    return [(s,sorted((k,v) for k,v in w.items() if any(v)))
            for s,w in modes.values() if any(any(v) for v in w.values())]


def moment_data(red):
    fields = [str(QUARTIC.index(tuple(sorted(p+q)))) for p in QUADRATIC for q in QUADRATIC]
    for p in QUARTIC:
        for q in QUARTIC:
            value = factorial(12)*red.moment(tuple((p+q).count(i) for i in range(1,5)))
            assert value.denominator == 1
            fields.append(str(value.numerator))
    return fields


def pack(red, sources, channels, moments):
    original = bare_pack(red, sources).split()
    fields = original[:127]+moments+original[127+225:]
    _,incoming = source_data(red, sources)
    for vertex in incoming:
        for edge, sign, correction in vertex:
            fields.extend(map(str,[edge,sign]+sum(correction,[])))
    fields.append(str(len(channels)))
    for _,weights in channels:
        fields.extend(map(str,weights))
    return ' '.join(fields)


def reference(red, sources, channels):
    density, factor, U = unintegrated_density(red, POINT, sources)
    marks, U2 = mark_polynomials(red, sources, POINT)
    assert U == U2
    products = [marks[v]*marks[w] for v,w in PAIRS]
    for _,weights in channels:
        polynomial = sum((c*p for c,p in zip(weights,products) if c),variables.constant(0))
        integrated = red.integrate_polynomial(density*polynomial)
        v = integrated*factor*F(U)**7*SCALE/prod(POINT[e] for e,_,_ in red.interior)
        assert v.denominator == 1
        yield v.numerator


@cache
def powers(index):
    v = []
    for _ in range(8):
        index, k = divmod(index,5)
        v.append(k)
    last = 17-sum(v)
    assert index == 0 and 0 <= last <= 4
    return tuple(reversed(v))+(last,)


@cache
def sample(index):
    return prod(r**a for r,a in zip(POINT,powers(index)))


def numerators(index, binary):
    red = Reduction(graphs[index])
    moments = moment_data(red)
    total = defaultdict(lambda:defaultdict(int))
    receipts = []
    for sources,channels in color_modes(index):
        data = pack(red,sources,channels,moments)
        lines = subprocess.run([binary], input=data, stdout=subprocess.PIPE,
                               text=True, check=True).stdout.splitlines()
        assert len(lines)==len(channels)
        for (key,weights),line,expected in zip(channels,lines,reference(red,sources,channels),strict=True):
            numbers = list(map(int,line.split()))
            assert len(numbers)%2 == 0
            polynomial = dict(zip(numbers[::2],numbers[1::2]))
            assert len(polynomial)*2 == len(numbers)
            actual = sum(c*sample(i) for i,c in polynomial.items())
            assert actual == expected, (index,sources,key,actual,expected)
            receipts.append([sources,key,len(polynomial),str(actual),sha256(line.encode()).hexdigest()])
            for i,c in polynomial.items():
                total[key][i] += c
    return red,total,receipts


@cache
def permutations_for(group):
    return tuple(itemgetter(*p) for p in group)


@cache
def canonical(group, alpha):
    return min(perm(alpha) for perm in permutations_for(group))


def calculate(index,binary,worker):
    red, total, receipts = numerators(index,binary)
    group = tuple(symmetries(red))
    degrees = tuple(1+len(g) for g in red.groups)
    normalization = SCALE*graphs[index]['aut']
    assembled = defaultdict(F)
    sectors = []
    for (kind,rank),poly in sorted(total.items()):
        grouped = defaultdict(int)
        for i,c in poly.items():
            if c:
                alpha = tuple(a+b for a,b in zip(degrees,powers(i)))
                assert sum(alpha) == 30
                grouped[canonical(group,alpha)] += c
        grouped = {k:F(v,normalization) for k,v in sorted(grouped.items()) if v}
        archive = json.dumps([[k,str(v)] for k,v in grouped.items()],separators=(',',':'))
        if grouped and index >= 11:
            import primitive
            result,stats = primitive.integrate(red.core,grouped,worker)
        elif grouped:
            result,stats = worker.integrate(red.core,'15/2',grouped)
        else:
            result,stats = {}, {'weighted_scalar_orbits':0}
        assert set(result) <= {'sqrtpi^4','sqrtpi^8'}
        values = [F(result.get(key,'0')) for key in ('sqrtpi^4','sqrtpi^8')]
        sectors.append(dict(kind=kind,rank=rank,normalized=[str(v) for v in values],
                            labelled=sum(bool(c) for c in poly.values()),terms=len(grouped),
                            sha256=sha256(archive.encode()).hexdigest(),stats=stats))
        for j,coefficient in enumerate(values):
            if kind == 'square':
                assembled[rank,j] -= coefficient/2
                assembled[rank+2,j] -= 3*coefficient/20
            else:
                assembled[rank+2,j] -= coefficient/4
    combined = {str(k):[str(assembled[k,0]),str(assembled[k,1])] for k in range(0,7,2)}
    assert all(k in (0,2,4,6) for k,j in assembled)
    return dict(graph=index,aut=graphs[index]['aut'],placements=len(PAIRS),chains=red.chains,
                mode_checks=receipts,sectors=sectors,combined=combined)


def replay(first,last,write):
    with tempfile.TemporaryDirectory(prefix='quadratic-six-') as directory:
        binary = str(Path(directory)/'quadratic')
        subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow',
                        '-fno-sanitize-recover=all',str(HERE/'quadratic.cpp'),'-o',binary],check=True)
        worker = _BulkPeriodWorker(timeout=1800)
        try:
            for index in range(first,last+1):
                record = calculate(index,binary,worker)
                path = HERE/f'graph{index:02}.json'
                content = json.dumps(record,sort_keys=True,separators=(',',':'))+'\n'
                if write:
                    path.write_text(content)
                else:
                    assert path.read_text() == content
                print('graph',index,'checked modes',len(record['mode_checks']),
                      'weighted scalar orbits',sum(s['terms'] for s in record['sectors']),
                      'normalized',record['combined'],flush=True)
        finally:
            worker.close()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--first',type=int,default=3)
    parser.add_argument('--last',type=int,default=10)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    replay(args.first,args.last,args.write)
