"""Exact two-diamond scalar periods and the 418/422 signed sum."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
ORDER = HERE.parent
sys.path[:0] = [str(ORDER/'k4'),str(ORDER/'bubbles')]
import original
from period import period
import reduce

RANKS = (0,2,4,6)
PERMS = tuple(permutations(range(4)))

@cache
def gamma(x):
    """Rational part of Gamma at a positive integer or half integer."""
    assert x>0 and x.denominator in (1,2)
    n = int(x)
    return Q(factorial(n-1)) if x==n else Q(factorial(2*n),4**n*factorial(n))

def ratio(above,below):
    assert sum(x.denominator==2 for x in above)==sum(x.denominator==2 for x in below)
    return prod(map(gamma,above))/prod(map(gamma,below))

@cache
def completed(side,q):
    f = 3*q-sum(side)
    assert 0<f<q
    return f,period((*side,f),q)

def scalar(A,B,links,q):
    """Powers pi^2, pi^4, pi^6 on the 12-edge two-diamond graph."""
    assert sum(A)+sum(B)+sum(links)==5*q and min(links)>0 and len(links)==2
    fa,(u,v) = completed(A,q)
    fb,(w,z) = completed(B,q)
    c = ratio((*links,q),(fa,fb))
    return (c*u*w,c*(u*z+v*w),c*v*z)

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]

def invariant(p):
    a,b,c,d = [original.P[j] for j in p]
    return (cross(a,b)*cross(c,d))**3

def assembly(geometric):
    assert reduce.moves(418)==(418,[]) and reduce.moves(422)==(418,[(0,1)])
    assert [i for i in range(len(reduce.graphs)) if reduce.moves(i)[0]==418]==[418,422]
    totals = Counter()
    values = {}
    for i in (418,422):
        source = {}
        for p,weights in original.color_weights(i).items():
            g = sum(c*invariant(t) for t,c in reduce.expand(p,reduce.moves(i)[1]))
            assert g==invariant(p)*(1 if i==418 else Q(-2,3))
            key = ''.join(map(str,p))
            source[key] = [str(x*g) for x in geometric]
            for k,c in weights.items():
                totals[k] += g*c
        values[i] = source
    assert totals==Counter({0:-1024,2:Q(-832,3)})
    direct = {k:[str(totals[k]*x) for x in geometric] for k in RANKS}
    return dict(original_geometric=values,before_64=direct,
                after_64={k:[str(Q(x)/64) for x in v] for k,v in direct.items()})

def calculate():
    level = Q(11,2)
    # Each marked 3-chain has the squared central length.
    chain = ratio((1,3,1),(5,))
    # Parallel reduction, stripped of one factor of pi.
    bubble = gamma(Q(1,2))*gamma(Q(5,2))/gamma(3)
    leads = ratio((1,1,Q(5,2)),(Q(9,2),))
    factor = Q(15,8)*chain**2*bubble*leads
    left = Q(9,2)
    right = 5
    square = {(3,1,1,3):1,(1,3,3,1):1,(2,2,2,2):-2}
    values = [Q(0)]*3
    for u,a in square.items():
        for v,b in square.items():
            coeffs = scalar((left,*u),(right,*v),(1,1),level)
            for slot,x in enumerate(coeffs):
                values[slot] += factor*a*b*x
    sides = {}
    for m in (left,right):
        sides[str(m)] = [[list(row),*map(str,completed((m,*row),level)[1])] for row in square]
    data = dict(completed_sides=sides,geometric_pi_3_5_7=list(map(str,values)))
    data.update(assembly(values))
    return data

def check_stream(stream,data):
    expected = json.loads((ORDER/'color-spans/flags.json').read_text())['output_sha256']
    assert sha256(stream.read_bytes()).hexdigest()==expected
    rows = [row for row in map(json.loads,stream.read_text().splitlines()) if row[0]==418]
    assert len(rows)==1
    i,p,terms = rows[0]
    weights = {k:Q(c) for k,c in terms}
    samples = data['original_geometric'][i][''.join(map(str,p))]
    assert all(data['before_64'][k]==[str(weights.get(k,0)*Q(t)) for t in samples] for k in RANKS)

if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--stream',type=Path)
    args = parser.parse_args()
    result = calculate()
    if args.stream:
        check_stream(args.stream,result)
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    path = HERE/'scalar.json'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(json.dumps({k:v for k,v in result.items() if k!='original_geometric'},indent=2))
