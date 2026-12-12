"""Complete trees and two-loop part of the fifth-order coefficient equation."""
from collections import defaultdict
from pathlib import Path
import argparse
import hashlib
import json
import sys
import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'order-six'))
import calculate as original


def calculate():
    total=defaultdict(lambda:defaultdict(original.F))
    shapes={}
    for shape in original.SHAPES:
        rows,receipts=original.integrate_decorations(shape,3)
        shapes[str(shape)]={'receipts':receipts,'channels':{'+'.join(map(str,p)):{'detector':str(original.detector(c)),'coefficients':original.serialize(c)} for p,c in sorted(rows.items())}}
        for part,cochain in rows.items():
            for key,c in cochain.items():total[part][key]+=c
    trees={}
    for first,second in ((1,4),(2,3)):
        trees[f'{first}+{second}']=original.ce_detector(original.ce.bracket(original.cubic(first,'d' if first%2 else 'f'),3,original.cubic(second,'d' if second%2 else 'f'),3,sl=True))
    N=original.N
    pi2=sp.Symbol('pi2')
    k2=-(3*N**2+10)/20
    k3=-(2*N**2+5)/30
    k4=sp.Rational(1,24)+N**2*(sp.Rational(1102559,5443200)-sp.Rational(35701,1935360)*pi2)+N**4*(sp.Rational(4216,212625)-sp.Rational(130727,92897280)*pi2)
    weights={(3,):k3,(2,1):k2,(1,1,1):-N**2/4}
    theta=sp.expand(sum(weights[p]*original.detector(c) for p,c in total.items()))
    tree=sp.expand(trees['1+4']*k4+trees['2+3']*k2*k3)
    return {'shapes':shapes,'total':{'+'.join(map(str,p)):{'detector':str(original.detector(c)),'coefficients':original.serialize(c)} for p,c in sorted(total.items())},'tree_detector':{k:str(v) for k,v in trees.items()},'normalized_theta_detector':str(theta),'normalized_tree_detector':str(tree),'known_detector_divided_by_30':str(sp.expand((tree+theta)/30)),'input_hashes':{str(p.relative_to(original.ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(original.__file__),Path(__file__),original.ROOT/'deepen/moyal/theta_moyal.py',original.ROOT/'deepen/deform/code/ce.py')}}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=calculate();content=json.dumps(result,sort_keys=True,separators=(',',':'))+'\n';path=HERE/'known_terms.json'
    if args.write:path.write_text(content)
    else:assert path.read_text()==content
    print('PASS exact fifth-order trees and theta graphs')
    print('tree',result['tree_detector'])
    for p,r in result['total'].items():print(p,r['detector'])
    print('known part /30',result['known_detector_divided_by_30'])

if __name__=='__main__':main()
