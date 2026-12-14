"""Order six paired-source double traces by direct inverse-pair labels."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import json
import sys
import tempfile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'paired'))
import quadratic_all as original
from quadratic_all import quad, P


def channels(index):
    # Edges on the four matrix units are 1->2,3->4,2->1,4->3.
    row=quad.colors[index]
    placements={(r['vertex'],)*2:r['tensor'] for r in row['one_order_two']}
    placements.update({tuple(r['vertices']):r['tensor'] for r in row['two_order_one']})
    modes={}
    for p in permutations(range(4)):
        s=[P[i] for i in p]
        mode=p.index(p[0]^1)
        if mode not in modes:
            modes[mode]=s,defaultdict(lambda:[0]*55)
        weights=modes[mode][1]
        for i,pair in enumerate(quad.PAIRS):
            for r in placements[pair]:
                if len(r['trace'])==1:
                    continue
                assert list(map(len,r['trace']))==[2,2]
                if all(p[u]^p[v]==2 for u,v in r['trace']):
                    for d,c in r['rank_coefficients']:
                        assert d in (-1,1,3)
                        # Shift rank by one for the inherited even-index result table.
                        weights['square' if pair[0]==pair[1] else 'pair',d+1][i]+=quad.parity(p)*c
    return [(s,sorted((k,w) for k,w in table.items() if any(w)))
            for s,table in modes.values() if any(any(w) for w in table.values())]


def run(tmp):
    routine=quad.color_modes
    quad.color_modes=channels
    try:
        data=original.generate(tmp)
    finally:
        quad.color_modes=routine
    singles=list(map(json.loads,(HERE.parent/'paired/quadratic_all.jsonl').read_text().splitlines()))
    for i,(row,old) in enumerate(zip(data,singles,strict=True)):
        assert i==row['graph']==old['graph'] and row['placements']==55
        assert list(map(Q,row['combined']['0']))==[0,0]
        assert list(map(Q,row['combined']['2']))==[-Q(t) for t in old['combined']['0']]
        row['combined']={str(j):row['combined'][str(j+1)] for j in (1,3,5)}
        for entry in row['sectors']:
            entry['rank']-=1
        for check in row['mode_checks']:
            check[1][1]-=1
        print(json.dumps(row,sort_keys=True,separators=(',',':')))


if __name__=='__main__':
    options=ArgumentParser()
    options.add_argument('--scratch',type=Path)
    args=options.parse_args()
    if args.scratch:
        args.scratch.mkdir(exist_ok=True)
        run(args.scratch)
    else:
        with tempfile.TemporaryDirectory() as scratch:
            run(Path(scratch))
