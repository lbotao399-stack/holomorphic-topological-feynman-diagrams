"""Compare original nineteen-edge densities before and after redistributing a pair."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import sys
import json
from reduce import HERE, graphs, moves

sys.path.insert(0,str(HERE.parent/'ladders'))
from calculate import original


def direct(i,p,t):
    edges = [(a,b) for ch in graphs[i]['chains'] for a,b in zip(ch,ch[1:])]
    return original(edges,t,p)


def check(i):
    target,pairs = moves(i)
    before = graphs[i]['chains']
    after = graphs[target]['chains']
    assert len(pairs) in (1,2)
    src = [(2,1),(1,-1),(-1,3),(-2,-3)]
    changed = [i for i,(a,b) in enumerate(zip(before,after)) if a!=b]
    assert len(changed)==2*len(pairs)
    for exchange in range(1<<len(pairs)):
        charges = src[:]
        left = [F((k*k+11*k+7)%19+1) for k in range(19)]
        right = left[:]
        sign = 1
        for j,(a,b) in enumerate(pairs):
            k = sum(len(ch)-1 for ch in before[:changed[2*j]])
            R,S = F(3+2*j),F(7+3*j)
            m,n = F(7,9),F(2,5)
            right[k:k+4] = [R,(1-m)*S,(m-n)*S,n*S]
            if exchange>>j&1:
                m,n = n,m
                charges[a],charges[b] = charges[b],charges[a]
            else:
                sign = -sign
            left[k:k+4] = [(1-m)*R,m*R,(1-n)*S,n*S]
        d,U = direct(i,src,left)
        e,V = direct(target,charges,right)
        assert d and U==V and d==sign*e, (i,target,exchange,d,e)
    return [i,target,1<<len(pairs)]


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    chosen = {}
    for i,g in enumerate(graphs):
        _,pairs = moves(i)
        if pairs:
            chosen.setdefault((g['core'],len(pairs)),i)
    rows = [check(i) for i in chosen.values()]
    data = json.dumps(dict(passed=True,comparisons=sum(r[2] for r in rows),rows=rows),
                      sort_keys=True,indent=2)+'\n'
    path = HERE/'test_local.json'
    if args.write:
        path.write_text(data)
    else:
        assert path.read_text()==data
    print('PASS',len(rows),'core and multiplicity cases',sum(r[2] for r in rows),'original integrand pairs')
