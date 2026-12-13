"""Physical rank-polynomial tests for the two depth-one insertions."""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from math import gcd,lcm
from argparse import ArgumentParser
from flint import fmpz_mpoly_ctx, fmpq_mat
import json

from single_base import setup
from two import BASES,HERE,geometry,automorphisms,require

WEIGHTS = (57,-576,64512,-266240)
RESIDUES = {59: (1,Q(131,192),Q(1,192),0), 286: (1,Q(19,192),0,0),
            383: (1,Q(35,192),Q(-3,128),Q(-3,512))}
R = fmpz_mpoly_ctx.get(tuple('abcdefghi'))
A,B = R.gens()[:2]


def check(base,data):
    edges = list(map(tuple,data['edges']))
    require(tuple(edges)==geometry(base)[0],'Edge order')
    tree,transfer = [R.from_dict(p.to_dict()) for p in
                     (setup(base,geometry)[1],setup(base,geometry)[2][0][1])]
    group = automorphisms(base)
    channels = [Counter() for _ in WEIGHTS]
    combined = Counter()
    for row in data['rows']:
        coefficient = sum(c*Q(w) for c,w in zip(WEIGHTS,row[-1],strict=True))
        for perm in group:
            key = tuple(row[0][k]//2-1 for k in perm)
            combined[key] -= coefficient/len(group)
            for c,w in zip(channels,row[-1],strict=True):
                c[key] += Q(w)
    mult = lcm(*(v.denominator for row in channels for v in row.values()))
    remainders = [R.from_dict({k:int(mult*v) for k,v in row.items() if v})%(transfer**2)
                  for row in channels]
    require(remainders[0] and all(value*ratio.denominator==remainders[0]*ratio.numerator
                                  for value,ratio in zip(remainders,RESIDUES[base],strict=True)),
            'Residual polynomials')
    scale = lcm(*(v.denominator for v in combined.values()))
    poly = R.from_dict({k:int(scale*v) for k,v in combined.items() if v})
    positive,rem = divmod(poly,(A*B*transfer)**2)
    require(not rem and positive and min(positive.coeffs())>0,'Transfer square')
    content = reduce(gcd,map(int,positive.coeffs()))
    factor = Q(content,scale)
    positive = positive//content
    require(set(map(int,positive.coeffs()))=={263,315,630},'Coefficient alphabet')
    require(all(sum(e)==3 for e in transfer.monoms()) and len(tree)<=81
            and set(map(int,tree.coeffs()))=={1},'Tree degrees')
    # On t0=1, 1<=t_i<=4/3, the tree is <=256 and both marked factors >=1.
    s = sum(max(int(x),0) for x in transfer.coeffs())
    z = -sum(min(int(x),0) for x in transfer.coeffs())
    floor = s-z*Q(4,3)**3
    require(floor>0,'Definite transfer on the box')
    weights = Counter(map(int,positive.coeffs()))
    bound = factor*floor**2*sum(map(int,positive.coeffs()))/(3**8*16**13)
    return dict(base=base,monomials=len(poly),average_over=len(group),transfer=str(transfer),
                positive=str(positive),histogram=dict(sorted(weights.items())),factor=str(factor),
                min_transfer=str(floor),lower_bound=str(bound))


def run():
    require(fmpq_mat([list(map(str,r)) for r in RESIDUES.values()]).rank()==3
            and all(sum(c*t for c,t in zip(WEIGHTS,r))==0 for r in RESIDUES.values()),
            'Linear relation')
    data = json.loads((HERE/'two.json').read_text())
    rows = [check(i,data[str(i)]) for i in BASES]
    lower = sum(Q(r['lower_bound']) for r in rows)
    require(lower>0,'Nine-graph detector')
    return dict(weights=list(WEIGHTS),cases=rows,lower_bound=str(lower))


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    path = HERE/'two_sign.json'
    data = run()
    text = json.dumps(data,indent=2)+'\n'
    if parser.parse_args().write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Sign receipt')
    print(data['lower_bound'])
