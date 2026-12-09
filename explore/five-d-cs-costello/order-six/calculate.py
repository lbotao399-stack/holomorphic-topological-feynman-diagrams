"""Exact tree and decorated-theta sectors of the sixth-order 5d equation.

All propagators use the actual inverse defining-trace pairing on sl_N.
No value is assigned to the still unintegrated fourth- or sixth-loop sectors.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

from flint import fmpz_mpoly_ctx
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT/'deepen/moyal'))
from theta_moyal import Theta, alternating, serialize, ribbon, to_ce
from check_laurent import cubic, ce

SHAPES = ((1,3,3),(2,2,3))
P = ((1,0),(0,1),(1,1),(-2,-2))
WORD = ((0,1,2,3),)
N = sp.Symbol('N')
CTX = fmpz_mpoly_ctx.get(('u','v','w','A','B','x1','x2','x3','x4'))


def canonical_words(words):
    """Cyclic normal form, valid for uncontracted original half-edge labels."""
    return tuple(sorted(tuple(w[w.index(min(w)):]+w[:w.index(min(w))]) for w in words))


@lru_cache(maxsize=None)
def original_colour(shape, odd_vertices):
    """Original matrix traces and every internal sl_N completeness relation.

    On each edge, sum the two actual pairings delta_il delta_jk and
    -delta_ij delta_kl/N. Vertex traces use the original three slot order.
    """
    theta = Theta(shape)
    local = ribbon.local_orders(6,theta.edges,theta.ext)
    signs = ribbon.orientation_sign(6,theta.edges,theta.ext)
    terms = {(0,()): signs}
    for v in range(6):
        newer = defaultdict(int)
        for (rank,words),coef in terms.items():
            for reverse in (False,True):
                indices = (0,2,1) if reverse else (0,1,2)
                word = [local[v][i] for i in indices]
                sign = -1 if reverse and v not in odd_vertices else 1
                newer[rank,canonical_words([list(w) for w in words]+[word])] += sign*coef
        terms = {k:c for k,c in newer.items() if c}
    for e in range(len(theta.edges)):
        h,hp = ('e',e,0),('e',e,1)
        newer = defaultdict(int)
        for (rank,ws),coef in terms.items():
            ws = [list(w) for w in ws]
            i = next(k for k,w in enumerate(ws) if h in w)
            j = next(k for k,w in enumerate(ws) if hp in w)
            if i != j:
                a,b = ws[i].index(h),ws[j].index(hp)
                merged = ws[i][a+1:]+ws[i][:a]+ws[j][b+1:]+ws[j][:b]
                rest = [w for k,w in enumerate(ws) if k not in (i,j)]
                if merged:
                    rest.append(merged)
                newer[rank+int(not merged),canonical_words(rest)] += coef
            else:
                a = ws[i].index(h)
                w = ws[i][a:]+ws[i][:a]
                b = w.index(hp)
                rest = [w for k,w in enumerate(ws) if k!=i]
                empty = 0
                for part in (w[1:b],w[b+1:]):
                    if part:
                        rest.append(part)
                    else:
                        empty += 1
                newer[rank+empty,canonical_words(rest)] += coef
            # The scalar contraction leaves both traces separated. Empty
            # traces contribute their original exact value tr(1)=N.
            removed = [[x for x in w if x not in (h,hp)] for w in ws]
            empty = sum(not w for w in removed)
            newer[rank-1+empty,canonical_words([w for w in removed if w])] -= coef
        terms = {k:c for k,c in newer.items() if c}
    out = defaultdict(lambda:defaultdict(F))
    for (rank,ws),coef in terms.items():
        if any(len(w)==1 for w in ws):
            continue  # Every original external input is traceless.
        tau = ribbon.canon_tau([tuple(theta.ext.index(h[1]) for h in w) for w in ws])
        out[tau][rank] += F(coef)
    return {t:{k:c for k,c in rank.items() if c} for t,rank in out.items() if any(rank.values())}


@lru_cache(maxsize=None)
def independent_moment(shape, powers):
    """Recursive beta integrals after resolving the original simplex domains.

    This expression is deliberately separate from Theta.moment. Ratios are
    integrated sequentially with exact rising-factorial beta recurrences.
    """
    def beta_ratio(a,b,alpha,beta):
        numerator = F(1)
        denominator = F(1)
        for j in range(a):
            numerator *= alpha+j
        for j in range(b):
            numerator *= beta+j
        for j in range(a+b):
            denominator *= alpha+beta+j
        return numerator/denominator
    alpha = [F(7,2)-n for n in shape]
    a,b = powers[:2]
    # A=s, B=(1-s)t, followed by the independent one-dimensional betas.
    value = beta_ratio(a,b,alpha[0],alpha[1]+alpha[2])
    value *= beta_ratio(b,0,alpha[1],alpha[2])
    position = 2
    for length in shape:
        block = list(powers[position:position+length-1])
        position += length-1
        # Uniform simplex: x_j=t_j product_{i<j}(1-t_i).
        for j,degree in enumerate(block):
            value *= beta_ratio(degree,sum(block[j+1:]),F(1),F(length-j-1))
    assert position == len(powers)
    return value


def integrate_decorations(shape, degree):
    theta = Theta(shape)
    vertices = [CTX.from_dict({tuple(m):int(c) for m,c in p.items()}) for p in theta.vertices]
    u,v,w,*_ = CTX.gens()
    base = u*(v+w)
    raw = defaultdict(lambda:defaultdict(F))
    records = []
    moments = set()
    for entries in combinations_with_replacement(range(6),degree):
        counts = tuple(entries.count(v) for v in range(6))
        partition = tuple(sorted((n for n in counts if n),reverse=True))
        colour = original_colour(shape,tuple(v for v,n in enumerate(counts) if n%2))
        polynomial = base
        for v,power in enumerate(counts):
            if power:
                polynomial *= vertices[v]**power
        integrated = defaultdict(F)
        for powers,integer in polynomial.to_dict().items():
            powers = tuple(map(int,powers))
            moments.add(powers[3:])
            integrated[powers[:3]] += int(integer)*theta.moment(powers[3:])*theta.prefactor/4
        integrated = {m:c for m,c in integrated.items() if c}
        for trace,ranks in colour.items():
            for rank,c in ranks.items():
                for monomial,value in integrated.items():
                    raw[partition][trace,rank,monomial] += c*value
        records.append({'orders':counts,'moment_terms':len(polynomial),'nonzero_integrated_terms':len(integrated)})
    for powers in moments:
        assert theta.moment(powers)==independent_moment(shape,powers)
    result = {partition:alternating({key:c for key,c in entries.items() if c}) for partition,entries in raw.items()}
    return result, {'assignments':records,'distinct_moments':len(moments)}


def detector(cochain):
    brackets = (1,1,-1)
    result = defaultdict(F)
    for (trace,rank,monomial),coefficient in cochain.items():
        if trace==WORD:
            result[rank] += coefficient*prod(b**a for b,a in zip(brackets,monomial))
    return sp.expand(sum(sp.Rational(c.numerator,c.denominator)*N**rank for rank,c in result.items()))


def ce_detector(cochain):
    coordinates = sum((list(p) for p in P[:-1]),[])
    return sp.expand(sum(prod(x**a for x,a in zip(coordinates,m))*sum(sp.Rational(v.numerator,v.denominator)*N**i for i,v in powers.items()) for (trace,m),powers in cochain.items() if trace==WORD))


def tree_data():
    # The factor 1/2 in the full tree bracket counts equal pairs once.
    result = {}
    for first,second in ((1,5),(2,4),(3,3)):
        value = ce_detector(ce.bracket(cubic(first,'d' if first%2 else 'f'),3,cubic(second,'d' if second%2 else 'f'),3,sl=True))
        if first==second:
            value /= 2
        result[f'{first}+{second}'] = str(sp.expand(value))
    return result


def rational_rank(poly):
    return {str(power[0]):str(coefficient) for power,coefficient in sp.Poly(poly,N).terms()}


def calculate(degree=4):
    started = time.monotonic()
    results = {}
    combined = defaultdict(lambda:defaultdict(F))
    all_partitions = None
    for shape in SHAPES:
        entries,receipt = integrate_decorations(shape,degree)
        results[str(shape)] = {'decorations':receipt,'partitions':{'+'.join(map(str,p)): {'detector':str(detector(c)), 'coefficients':serialize(c)} for p,c in sorted(entries.items())}}
        for partition,cochain in entries.items():
            for key,c in cochain.items():
                combined[partition][key] += c
        print('integrated',shape,'degree',degree,'assignments',len(receipt['assignments']),'moments',receipt['distinct_moments'],flush=True)
    totals = {p:{k:c for k,c in entries.items() if c} for p,entries in combined.items()}
    out = {'degree':degree,'convention':'all theta entries divide out the common epsilon*pi*nu and the displayed vertex couplings; original sl_N inverse trace pairing; alternating original external inputs','shapes':results,'total':{'+'.join(map(str,p)):{'detector':str(detector(c)), 'coefficients':serialize(c)} for p,c in sorted(totals.items())}}
    if degree==4:
        out['tree_detector'] = tree_data()
        # All constants use the established epsilon*pi*nu normalization.
        a2 = -N**2/4
        k2 = -(3*N**2+10)/20
        k3 = -(2*N**2+5)/30
        pi2 = sp.Symbol('pi2')
        k4 = (sp.Rational(1,24)+N**2*(sp.Rational(1102559,5443200)-sp.Rational(35701,1935360)*pi2)+N**4*(sp.Rational(4216,212625)-sp.Rational(130727,92897280)*pi2))
        weights = {(4,):k4,(3,1):a2*k3,(2,2):k2**2,(2,1,1):k2*a2,(1,1,1,1):a2**2}
        theta = sp.expand(sum(weights[p]*detector(c) for p,c in totals.items()))
        known_tree = sp.expand(k2*k4*sp.sympify(out['tree_detector']['2+4'])+a2*k3**2*sp.sympify(out['tree_detector']['3+3']))
        out['normalized_known_theta_detector'] = str(theta)
        out['normalized_known_tree_detector'] = str(known_tree)
        out['known_detector_divided_by_64'] = str(sp.expand((theta+known_tree)/64))
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--degree',type=int,default=4)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=calculate(args.degree)
    path=HERE/f'degree_{args.degree}.json'
    content=json.dumps(result,sort_keys=True,separators=(',',':'))+'\n'
    if args.write:
        path.write_text(content)
    else:
        assert path.read_text()==content
    print('PASS',path.name,'sha256',hashlib.sha256(content.encode()).hexdigest(),flush=True)
    for part,value in result['total'].items():
        print(part,value['detector'],flush=True)
    if args.degree==4:
        for name in ('tree_detector','normalized_known_theta_detector','normalized_known_tree_detector','known_detector_divided_by_64'):
            print(name,result[name],flush=True)

if __name__=='__main__':
    main()
