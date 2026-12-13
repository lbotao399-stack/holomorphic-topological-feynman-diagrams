"""Exact original-edge moments on the unique historical integral zero with nonzero density."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import factorial, lcm
from pathlib import Path
from types import SimpleNamespace
import json
import sys

from flint import fmpq_mpoly_ctx, fmpq, fmpq_mat
from historical import input_cases, require, bounds, enclose, DEN, FIVE

BASE = FIVE.parent
sys.path[:0] = [str(BASE/path) for path in ('twistor-wheel-periods', 'five-loop-completion', 'bulk3-star')]
from check import brute, tree_flow
from tree_formula import TreeFormula, WheelReduction
from minor import SparseEngine
import current_minor

FIXED = (0,1,2,3,4,7,8)
PAIR = (5,6,9,10)
SWAP = (1,0,2,7,8,5,6,3,4,9,10)
TREE = (0,1,2,5,8,9)
RING = fmpq_mpoly_ctx.get(tuple(f'r{i}' for i in range(8)))
KEYS = ('1','z3','z5')


def prepare():
    (_,_,g,s), = [r for r in input_cases() if r[:2]==('D2',29)]
    trees = TreeFormula(g,s)
    flow = [[int(v) for v in row] for row in tree_flow(g,s,TREE)]
    proxy = SimpleNamespace(C=g.cycle_matrix(TREE),n=g.loops,N=g.ne)
    engine = SparseEngine.__new__(SparseEngine)
    engine.max_terms = 1500000
    raw = current_minor.numerator(proxy,s,flow,determinant=engine._determinant)
    for t in (list(range(1,12)), [5,3,17,11,13,21,19,7,5,2,8]):
        require(int(raw(*t))==trees.check_point(t)*brute.symanzik_U(g,t)**7, 'Density')
    ring = raw.context()
    permuted = [ring.gens()[j] for j in SWAP]
    require(raw.compose(*permuted)==-raw, 'Transposition sign')
    current = [[ring.from_dict({p:int(f[e][j]) for p,f in zip(trees.omitted,trees.flows)})
                for j in range(2)] for e in range(g.ne)]
    for e in range(g.ne):
        for j in range(2):
            require(current[e][j].compose(*permuted)==current[SWAP[e]][j], 'Current exchange')
    U = ring.from_dict({p:1 for p in trees.omitted})
    for vertex,source in enumerate(trees.sources):
        for j in range(2):
            require(sum((int(u==vertex)-int(v==vertex))*current[e][j]
                        for e,(u,v) in enumerate(g.edges))==int(source[j])*U,'Current law')
    wheel = WheelReduction(tuple(g.edges[e] for e in FIXED)+((5,6),))
    require(wheel.core=='W4' and not wheel.moves, 'Terminal wheel')
    return g, trees, raw, current, wheel


def blocks(polynomial):
    data = defaultdict(dict)
    for powers, c in polynomial.terms():
        p = tuple(map(int,powers))
        data[tuple(p[e] for e in PAIR)][tuple(p[e] for e in FIXED)+(0,)] = int(c)
    return {group:RING.from_dict(coeffs) for group,coeffs in data.items()}


def beta(a,b):
    return fmpq(factorial(a-1)*factorial(b-1),factorial(a+b-1))


def reduce_word(grouped, current, wheel, word):
    q = 7+len(word)
    product = current[0][0].context().constant(1)
    for e,j in word:
        product *= current[e][j]
    terms = RING.constant(0)
    var = RING.gens()[-1]
    pairs = 0
    for v,coeff in blocks(product).items():
        inner = defaultdict(lambda:RING.constant(0))
        for u,p in grouped.items():
            a,b,c,d = [x+y+1 for x,y in zip(u,v)]
            require(a+b<q and c+d<q and a+b+c+d>q, 'Dirichlet powers')
            inner[a+b+c+d-q-1] += beta(a,b)*beta(c,d)*beta(q-a-b,q-c-d)*p
            pairs += 1
        terms += coeff*sum(h*var**i for i,h in inner.items())
    digest = sha256()
    def original():
        for powers, h in terms.terms():
            alpha = tuple(int(k)+1 for k in powers)
            digest.update(bytes(alpha)+str(h).encode()+b'\n')
            yield alpha,Fraction(str(h))
    value = wheel.integrate(original(), q)
    result = {f'z{k}' if k else '1':str(c) for k,c in value.items()}
    require(set(result)<=set(KEYS), 'Channels')
    return dict(word=word, level=q, branch_pairs=pairs, wheel_terms=len(terms),
                terms_sha256=digest.hexdigest(), channels=result)


def analyze(entries):
    first = [row['channels'] for row in entries[1:5]]
    second = [row['channels'] for row in entries[5:]]
    def vector(c):
        return [c.get(k,'0') for k in KEYS]
    quartic = [Fraction() for _ in range(5)]
    for i in range(2):
        for j in range(2):
            for k in range(3):
                m = fmpq_mat([vector(first[i]),vector(first[2+j]),vector(second[k])])
                quartic[i+j+k] += (2 if k==1 else 1)*Fraction(str(m.det()))
    scale = lcm(*(x.denominator for x in quartic))
    coefficients = [int(scale*c) for c in quartic]
    residues = [sum(c*t**i for i,c in enumerate(coefficients))%7 for t in range(7)]
    residues.append(coefficients[-1]%7)
    require(all(residues), 'Direction determinant')
    limits = bounds()
    rows = [[{} for _ in range(2)] for _ in SWAP]
    rows[3][:],rows[4][:] = first[:2],first[2:]
    for j in range(2):
        rows[0][j] = {k:str(Fraction(first[j][k])+Fraction(first[j+2][k])) for k in KEYS}
        for e in (0,3,4):
            rows[SWAP[e]][j] = {k:str(-Fraction(v)) for k,v in rows[e][j].items()}
    intervals = [[enclose(r,limits) for r in pair] for pair in rows]
    require(all(a*b>0 or a==b==0 for pair in intervals for a,b in pair), 'Signs')
    products = [[a*b for a in intervals[3][j] for b in intervals[4][1-j]] for j in range(2)]
    det = [min(products[0])-max(products[1]),max(products[0])-min(products[1])]
    require(det[0]>0, 'Real rank')
    return dict(first_currents=rows, interval_denominator=DEN, intervals=intervals,
                determinant_numerators=det, determinant_denominator=DEN**2,
                quartic_denominator=scale, quartic_coefficients=coefficients, residues=residues)


def run():
    g, trees, raw, current, wheel = prepare()
    data = blocks(raw)
    words = [()] + [((e,j),) for e in (3,4) for j in range(2)]
    words.extend(((3,i),(3,j)) for i,j in ((0,0),(0,1),(1,1)))
    entries = [reduce_word(data,current,wheel,word) for word in words]
    require(not entries[0]['channels'], 'Bare value')
    result = analyze(entries)
    for v in range(g.nv):
        for j in range(2):
            for key in KEYS:
                require(not sum((int(a==v)-int(b==v))*Fraction(result['first_currents'][e][j].get(key,0))
                                for e,(a,b) in enumerate(g.edges)), 'Integrated current')
    return dict(index=29, edges=g.edges, sources=[[int(v) for v in s] for s in trees.sources],
                spanning_trees=len(trees.flows), numerator_terms=len(raw), blocks=len(data),
                integrations=entries, **result)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
